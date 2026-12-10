#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

"""
Chiller plant staging with AcadosMixedIntegerOcpSolver

Nonlinear parallel-chiller model and mixed-integer OCP of

    J. Boldocky, C. Faulkner, E. Michael, M. Gulan, A. Tuor, J. Drgona,
    Data Center Chiller Plant Optimization via Mixed-Integer Nonlinear
    Differentiable Predictive Control, 2026. https://arxiv.org/pdf/2603.28323v1
    (model and parameters: https://github.com/pnnl/MI-DPC)

    min   sum_{k=0}^{N-1} [ sum_i ( P_chiller,i + P_pump,i )
                            + w_track * (sum_i q_i - d_raw,k)^2
                            + w_switch * |v_k - v_{k-1}|^2 ]
    s.t.  x_0 = measured state,   x_{k+1} = F_RK4(x_k, u_k, d_k)
          sum_i v_{k,i} >= 1,     flow_min * v <= a <= flow_max * v
          0 <= q_i / capacity <= 1  (cooling capacity),  state and setpoint bounds
          v_{k,i} in {0, 1}                              (chiller i on/off)

with M = 3 chillers in parallel, N = 15 intervals of dt = 180 s (45 min horizon).

States   x = [T_return, T_supply_1..M, (q_prev_1..M), v_prev_1..M]
Controls u = [a_1..M (active flow = v*m), T_set_1..M, v_1..M]   (v is binary)
Params   p = [raw demand, filtered load] of each stage (forecast)

The previously applied switches v_prev are part of the state, so that the switching penalty is a stage cost.
The switches are declared binary via constraints.idxbinu, and the MIQPs of the SQP method are solved with DAQP.

Differences to the original CasADi/IPOPT implementation:
 - the recorded demand is read from demand.csv next to this script (a synthetic profile is used if it is missing),
 - the controls are always the active flow a = v*m (as in the paper's default configuration of the code),
 - the optional dwell times of AcadosMixedIntegerOcpSolver (minimum up/down times) are available through the
   MIN_UPTIME / MIN_DOWNTIME constants, they are not part of the original problem (default: off).

Closed loop: at every sampling instant the MIQP is solved, the first control is applied to the (clipped) plant
model and the previous solution is shifted to warm start the next solve.
"""

from dataclasses import dataclass
from pathlib import Path

import casadi as ca
import numpy as np
import matplotlib.pyplot as plt
from acados_template import (AcadosOcp, AcadosModel, AcadosMixedIntegerOcpSolver, AcadosSim, AcadosSimSolver,
                             DwellTime, ACADOS_INFTY, latexify_plot)

latexify_plot()

# ------------------------------------------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------------------------------------------
N = 15                      # prediction horizon (intervals)
N_SIM = 480                 # closed-loop steps (24 h)
WITH_RAMP_LIMITS = False    # Sec. 4.3 of the paper: limit cooling change per interval (experimental: the
                            # SQP does not converge reliably with it, tuning needed)
MIN_UPTIME = 2              # optional dwell times of the non-permanent units, multiples of dt (0: none)
MIN_DOWNTIME = 2
N_HORIZON_BINARY = N // 2       # binary constraints are enforced at stages 0..N_HORIZON_BINARY-1 (rest relaxed)

# Recorded demand: CSV with header and columns time_seconds,raw_load_kW.
DEMAND_CSV = Path(__file__).with_name("demand.csv")

FILTER = np.array([0.45, 0.20, 0.15, 0.10, 0.05, 0.05])  # Eq. (2): FIR filter of the load
COP_COEFFICIENTS = (1.0, 19.33, -18.33)                  # Eq. (3b)
INITIAL_TEMPERATURE = 8.0
NOMINAL_FLOW = 10.0
NOMINAL_LOAD = 150.0        # only used to roll out the initial guess


@dataclass(frozen=True)
class ChillerConfig:
    M: int = 3
    dt: float = 180.0
    permanent_on_unit: int | None = 0   # unit that is always on (None: any unit may be off)
    with_ramp_limits: bool = WITH_RAMP_LIMITS
    tracking_weight: float = 0.01
    switching_weight: float = 200.0
    cp: float = 4.184
    eta_r: float = 0.75
    eta_s: float = 0.7
    C_r: float = 29288.0
    C_i: float = 14644.0
    rho: float = 10.0           # fixed power of a running chiller
    capacity: float = 500.0
    gamma: float = 9.62e-4      # pump power coefficient
    temperature_min: float = 8.0
    temperature_max: float = 12.0
    return_max: float = 40.0
    flow_min: float = 5.0
    flow_max: float = 20.0
    ramp_fraction: float = 0.08
    N_int: int = 1              # RK4 substeps per interval

    @property
    def n_thermal(self):
        return self.M + 1

    @property
    def n_phys(self):           # thermal states (+ previous-cooling memory with ramp limits)
        return self.n_thermal + (self.M if self.with_ramp_limits else 0)

    def initial_state(self):
        return np.r_[np.full(self.n_thermal, INITIAL_TEMPERATURE), np.zeros(self.n_phys - self.n_thermal)]

    def initial_switches(self):
        v = np.zeros(self.M)
        v[self.permanent_on_unit or 0] = 1.0
        return v


# ------------------------------------------------------------------------------------------------------------------
# Model: Eqs. (1), (3), (4b) as CasADi expressions
# ------------------------------------------------------------------------------------------------------------------
def cooling(c: ChillerConfig, x, a, clip=False):
    """Eq. (1a): cooling of each unit. With ramp limits, the plant saturates capacity and ramp (clip=True)."""
    q = c.eta_r * c.cp * a * (x[0] - x[1:c.n_thermal])
    if c.with_ramp_limits and clip:
        q = ca.fmin(ca.fmax(q, 0), c.capacity)
        prev, step = x[c.n_thermal:c.n_phys], c.ramp_fraction * c.capacity
        q = ca.fmax(ca.fmin(q, prev + step), prev - step)
    return q


def power(c: ChillerConfig, q, a, v):
    """Eq. (3): chiller power q/COP(PLR) + rho*v and pump power gamma*a^3, per unit."""
    plr = q / c.capacity
    a0, a1, a2 = COP_COEFFICIENTS
    cop = a0 + a1 * plr + a2 * plr**2
    chiller = q / ca.fmax(cop, 0.5) + c.rho * v  # COP floor only matters outside the feasible interval
    pump = c.gamma * a**3
    return chiller, pump


def rk4_step(c: ChillerConfig, x, u, load, clip=False):
    """Eq. (4b): one RK4 interval of the thermal dynamics Eqs. (1b)-(1c). x is the physical state."""
    a, T_set = u[:c.M], u[c.M:2*c.M]
    q0 = cooling(c, x, a, clip)

    def rhs(T):
        # with ramp limits the cooling is held at its interval-start value, otherwise re-evaluated at each stage
        q = q0 if c.with_ramp_limits else cooling(c, ca.vertcat(T, x[c.n_thermal:]), a)
        return ca.vertcat((load - ca.sum1(q)) / c.C_r,                                        # Eq. (1b)
                          -c.eta_s * c.cp * a * (T[1:] - T_set) / c.C_i)                      # Eq. (1c)

    T, h = x[:c.n_thermal], c.dt / c.N_int
    for _ in range(c.N_int):
        k1 = rhs(T)
        k2 = rhs(T + h * k1 / 2)
        k3 = rhs(T + h * k2 / 2)
        k4 = rhs(T + h * k3)
        T = T + h * (k1 + 2*k2 + 2*k3 + k4) / 6
    return ca.vertcat(T, q0) if c.with_ramp_limits else T, q0


def create_plant(c: ChillerConfig) -> AcadosSimSolver:
    """Create the plant integrator, retaining interval-start cooling when ramp limits are enabled."""
    n = c.n_phys
    x = ca.SX.sym("x", 2*n)
    x_phys, x_start = x[:n], x[n:]
    u = ca.SX.sym("u", 2*c.M)
    load = ca.SX.sym("load")
    a, T_set = u[:c.M], u[c.M:]
    q_start = cooling(c, x_start, a, clip=True)
    q = q_start if c.with_ramp_limits else cooling(c, x_phys, a)
    T = x_phys[:c.n_thermal]
    T_dot = ca.vertcat((load - ca.sum1(q)) / c.C_r,
                       -c.eta_s * c.cp * a * (T[1:] - T_set) / c.C_i)

    x_phys_dot = T_dot
    if c.with_ramp_limits:
        q_memory_dot = (q_start - x_start[c.n_thermal:c.n_phys]) / c.dt
        x_phys_dot = ca.vertcat(T_dot, q_memory_dot)
    f_expl = ca.vertcat(x_phys_dot, ca.SX.zeros(n))

    model = AcadosModel()
    model.name = "chiller_plant"
    model.x = x
    model.xdot = ca.SX.sym("xdot", 2*n)
    model.u = u
    model.p = load
    model.f_expl_expr = f_expl

    sim = AcadosSim()
    sim.model = model
    sim.parameter_values = np.zeros(1)
    sim.solver_options.T = c.dt
    sim.solver_options.integrator_type = "ERK"
    sim.solver_options.num_stages = 4
    sim.solver_options.num_steps = c.N_int
    return AcadosSimSolver(sim, verbose=False)


def simulate_plant(c: ChillerConfig, plant: AcadosSimSolver, x, u, load):
    """Advance the plant one interval, initializing its held state from the interval-start state."""
    x_sim = plant.simulate(x=np.r_[x, x], u=u, p=np.array([load]))
    return x_sim[:c.n_phys]


def create_model(c: ChillerConfig, name="chiller") -> AcadosModel:
    M, n = c.M, c.n_phys
    x = ca.SX.sym("x", n)
    v_prev = ca.SX.sym("v_prev", M)
    u = ca.SX.sym("u", 2*M)                  # [a, T_set]
    v = ca.SX.sym("v", M)                    # binary switches
    p = ca.SX.sym("p", 2)                    # [raw demand, filtered load]
    raw, load = p[0], p[1]

    x_next, q = rk4_step(c, x, u, load)
    chiller, pump = power(c, q, u[:M], v)

    # Eq. (4a): power + demand tracking + switching penalty (on the applied switch change v - v_prev)
    cost = (ca.sum1(chiller + pump) + c.tracking_weight * (ca.sum1(q) - raw)**2
            + c.switching_weight * ca.sumsqr(v - v_prev))

    h = [q / c.capacity]                                           # Eqs. (1a), (4g)
    if c.with_ramp_limits:
        h.append((q - x[c.n_thermal:]) / c.capacity)               # ramp bound

    model = AcadosModel()
    model.name = name
    model.x = ca.vertcat(x, v_prev)
    model.u = ca.vertcat(u, v)
    model.p = p
    model.disc_dyn_expr = ca.vertcat(x_next, v)                    # v_prev+ = v
    model.cost_expr_ext_cost = cost
    model.cost_expr_ext_cost_0 = cost
    model.cost_expr_ext_cost_e = ca.SX(0)                          # no terminal cost
    model.con_h_expr = ca.vertcat(*h)
    model.con_h_expr_0 = model.con_h_expr
    model.x_labels = (["T_return"] + [f"T_supply_{i}" for i in range(M)]
                      + [f"q_prev_{i}" for i in range(n - c.n_thermal)] + [f"v_prev_{i}" for i in range(M)])
    model.u_labels = [f"a_{i}" for i in range(M)] + [f"T_set_{i}" for i in range(M)] + [f"v_{i}" for i in range(M)]
    return model


# ------------------------------------------------------------------------------------------------------------------
# OCP and solver
# ------------------------------------------------------------------------------------------------------------------
def create_solver(c: ChillerConfig) -> AcadosMixedIntegerOcpSolver:
    M, n, nx, nu = c.M, c.n_phys, c.n_phys + c.M, 3 * c.M
    ocp = AcadosOcp()
    ocp.model = create_model(c)
    ocp.parameter_values = np.zeros(2)

    ocp.cost.cost_type = ocp.cost.cost_type_0 = ocp.cost.cost_type_e = "EXTERNAL"

    # box constraints on controls: a in [0, flow_max], T_set in [Tmin, Tmax], v in [v_min, 1] and binary
    v_min = np.zeros(M)
    if c.permanent_on_unit is not None:
        v_min[c.permanent_on_unit] = 1.0
    ocp.constraints.idxbu = np.arange(nu)
    ocp.constraints.lbu = np.r_[np.zeros(M), np.full(M, c.temperature_min), v_min]
    ocp.constraints.ubu = np.r_[np.full(M, c.flow_max), np.full(M, c.temperature_max), np.ones(M)]
    ocp.constraints.idxbinu = np.arange(2*M, 3*M)

    # box constraints on the physical states (stages 1..N); v_prev is unconstrained
    xmin = np.r_[np.full(c.n_thermal, c.temperature_min), np.zeros(n - c.n_thermal)]
    xmax = np.r_[c.return_max, np.full(M, c.temperature_max), np.full(n - c.n_thermal, c.capacity)]
    ocp.constraints.idxbx, ocp.constraints.lbx, ocp.constraints.ubx = np.arange(n), xmin, xmax
    ocp.constraints.idxbx_e, ocp.constraints.lbx_e, ocp.constraints.ubx_e = np.arange(n), xmin, xmax
    ocp.constraints.x0 = np.r_[c.initial_state(), c.initial_switches()]

    # linear path constraints: sum(v) >= 1 and flow_min*v <= a <= flow_max*v
    C, D = np.zeros((1 + 2*M, nx)), np.zeros((1 + 2*M, nu))
    lg, ug = np.zeros(1 + 2*M), np.zeros(1 + 2*M)
    D[0, 2*M:] = 1.0
    lg[0], ug[0] = 1.0, ACADOS_INFTY
    for i in range(M):
        D[1 + i, [i, 2*M + i]] = [1.0, -c.flow_min]
        lg[1 + i], ug[1 + i] = 0.0, ACADOS_INFTY
        D[1 + M + i, [i, 2*M + i]] = [1.0, -c.flow_max]
        lg[1 + M + i], ug[1 + M + i] = -ACADOS_INFTY, 0.0
    ocp.constraints.C, ocp.constraints.D, ocp.constraints.lg, ocp.constraints.ug = C, D, lg, ug

    # nonlinear path constraints: 0 <= q/capacity <= 1 (and the ramp bound)
    lh, uh = np.zeros(M), np.ones(M)
    if c.with_ramp_limits:
        lh, uh = np.r_[lh, np.full(M, -c.ramp_fraction)], np.r_[uh, np.full(M, c.ramp_fraction)]
    ocp.constraints.lh, ocp.constraints.uh = lh, uh
    # stage 0: the state is fixed, so q_0 >= 0 is enforced through bounds on the controls, see first_stage_bounds()
    lh_0 = lh.copy()
    lh_0[:M] = -ACADOS_INFTY
    ocp.constraints.lh_0, ocp.constraints.uh_0 = lh_0, uh.copy()

    # solver options
    opts = ocp.solver_options
    opts.N_horizon = N
    opts.tf = N * c.dt
    opts.integrator_type = "DISCRETE"
    opts.nlp_solver_type = "SQP"
    opts.hessian_approx = "EXACT"
    opts.qp_solver = "PARTIAL_CONDENSING_DAQP"     # required for binary inputs
    opts.qp_solver_cond_N = N
    opts.qp_solver_iter_max = 2000
    opts.regularize_method = "PROJECT"
    opts.reg_adaptive_eps = True
    opts.cost_scaling = np.ones(N + 1)
    opts.nlp_solver_max_iter = 50
    # The stationarity residual contains the multipliers of the binary bounds, which do not vanish for a MIQP.
    # SQP is therefore stopped on feasibility (eq/ineq/comp) only.
    opts.nlp_solver_tol_stat = 1e6
    opts.nlp_solver_tol_eq = 1e-4
    opts.nlp_solver_tol_ineq = 1e-4

    # optional dwell times (units that are always on cannot have them: their v is fixed to 1)
    dwell_times = {}
    if MIN_UPTIME > 1 or MIN_DOWNTIME > 1:
        dwell_times = {2*M + i: DwellTime(min_uptime=MIN_UPTIME, min_downtime=MIN_DOWNTIME)
                       for i in range(M) if i != c.permanent_on_unit}
    return AcadosMixedIntegerOcpSolver(ocp, dwell_times=dwell_times)


# ------------------------------------------------------------------------------------------------------------------
# Demand forecast
# ------------------------------------------------------------------------------------------------------------------
def filtered_demand(raw):
    """Eq. (2): causal FIR filter of the raw demand with zero prehistory."""
    return np.convolve(np.asarray(raw, dtype=float), FILTER, mode="full")[:len(raw)]


def recorded_demand(c: ChillerConfig, count: int, path: Path):
    """
    Raw demand [kW] and filtered load at the sampling time dt from the CSV (time_seconds, raw_load_kW).

    The record is repeated if needed, scaled by M/3 (it is recorded for three chillers), filtered on its own
    time grid (so the FIR delays stay physical for any dt) and sampled with zero-order hold.
    """
    data = np.loadtxt(path, delimiter=",", skiprows=1)
    source_dt = data[1, 0] - data[0, 0]
    time = np.arange(count) * c.dt
    source_count = int(np.ceil(time[-1] / source_dt)) + 1
    source_time = np.arange(source_count) * source_dt
    raw = np.tile(data[:, 1], int(np.ceil(source_count / len(data))))[:source_count] * c.M / 3.0
    filtered = filtered_demand(raw)
    idx = np.searchsorted(source_time, time, side="right") - 1

    return raw[idx], filtered[idx]


def demand_profile(c: ChillerConfig, count: int):
    if DEMAND_CSV.exists():
        return recorded_demand(c, count, DEMAND_CSV)
    else:
        raise FileNotFoundError(f"File {DEMAND_CSV} not found.")


# ------------------------------------------------------------------------------------------------------------------
# Closed-loop helpers
# ------------------------------------------------------------------------------------------------------------------
def first_stage_bounds(c: ChillerConfig, x_phys):
    """
    Bounds of stage 0 (and the memory at stage 1) that keep the first-interval cooling nonnegative.

    The initial state is fixed, hence q_0 = eta_r*cp*a_0*(T_return - T_supply) is linear in a_0:
    a unit with a negative temperature difference cannot cool, so it is switched off (a = 0).
    The permanently-on unit cannot be switched off; it is allowed to run at its minimum flow instead
    (slightly negative cooling for one interval).
    """
    M = c.M
    lbu = np.r_[np.zeros(M), np.full(M, c.temperature_min), np.zeros(M)]
    ubu = np.r_[np.full(M, c.flow_max), np.full(M, c.temperature_max), np.ones(M)]
    if c.permanent_on_unit is not None:
        lbu[2*M + c.permanent_on_unit] = 1.0
    lbx1 = np.r_[np.full(c.n_thermal, c.temperature_min), np.zeros(c.n_phys - c.n_thermal)]
    for i, diff in enumerate(x_phys[0] - x_phys[1:c.n_thermal]):
        if diff < 0 and i != c.permanent_on_unit:
            ubu[i] = 0.0
            ubu[2*M + i] = 0.0
        elif diff < 0 and c.with_ramp_limits:
            lbx1[c.n_thermal + i] = c.eta_r * c.cp * c.flow_max * diff   # cooling memory may be negative
    return lbu, ubu, lbx1


def nominal_guess(c: ChillerConfig, plant: AcadosSimSolver):
    """Roll out a constant nominal input (first unit running at NOMINAL_FLOW) as initial guess."""
    x = c.initial_state()
    v = c.initial_switches()
    u = np.r_[NOMINAL_FLOW * v, np.full(c.M, INITIAL_TEMPERATURE), v]
    xs, us = [np.r_[x, v]], []
    for _ in range(N):
        x = simulate_plant(c, plant, x, u[:2*c.M], NOMINAL_LOAD)
        xs.append(np.r_[x, v])
        us.append(u)
    return np.array(xs), np.array(us)


def run_closed_loop(solver, c: ChillerConfig):
    plant = create_plant(c)
    raw, filtered = demand_profile(c, N_SIM + N)
    q_fun, power_f = cooling_fun(c), power_fun(c)

    x_phys = c.initial_state()
    v_prev = c.initial_switches()
    X, U, V = [x_phys], [], []
    Q, P, status_list = [], [], []

    xs, us = nominal_guess(c, plant)
    solver.set_flat("x", np.asarray(xs).flatten())
    solver.set_flat("u", np.asarray(us).flatten())

    # history of the binary inputs with dwell times (newest first); empty without dwell times.
    # Units that are not permanently on start switched off.
    u_history = np.zeros((solver.N_u_history, len(solver.history_inputs)))

    for k in range(N_SIM):
        # update parameters
        for j in range(N + 1):
            jj = min(j, N - 1)
            solver.set(j, "p", np.array([raw[k + jj], filtered[k + jj]]))

        lbu, ubu, lbx1 = first_stage_bounds(c, x_phys)
        solver.set(0, "lbu", lbu)
        solver.set(0, "ubu", ubu)
        solver.set(1, "lbx", lbx1)

        x0 = np.r_[x_phys, v_prev]

        u0 = solver.solve_for_x0(x0, fail_on_nonzero_status=False, print_stats_on_failure=False,
                                 N_horizon_binary=N_HORIZON_BINARY, u_history=u_history)
        status = solver.status
        status_list.append(status)

        a, T_set, v = u0[:c.M], u0[c.M:2*c.M], np.rint(u0[2*c.M:])
        a = np.where(v == 0, 0.0, a) # off units carry no flow
        u_applied = np.r_[a, T_set]
        q_now = np.asarray(q_fun(x_phys, a)).reshape(-1)
        chiller, pump = (np.asarray(f).reshape(-1) for f in power_f(x_phys, a, v))
        Q.append(q_now)
        P.append(np.r_[chiller.sum(), pump.sum()])

        x_phys = simulate_plant(c, plant, x_phys, u_applied, filtered[k])
        v_prev = v
        u_history = solver.update_u_history(u_history, np.r_[u_applied, v])

        X.append(x_phys)
        U.append(u_applied)
        V.append(v)

        solver.shift_solution()

        print(f"k={k:3d}  status={status}  v={v.astype(int)}  a={np.round(a, 1)}  "
              f"Q={q_now.sum():7.1f} kW (raw demand {raw[k]:7.1f})  T_ret={x_phys[0]:5.2f}")

    return dict(X=np.array(X), U=np.array(U), V=np.array(V), Q=np.array(Q), P=np.array(P),
                raw=raw[:N_SIM], filtered=filtered[:N_SIM], status=np.array(status_list))


def cooling_fun(c):
    x, a = ca.SX.sym("x", c.n_phys), ca.SX.sym("a", c.M)
    return ca.Function("cooling", [x, a], [cooling(c, x, a, clip=True)])


def power_fun(c):
    x, a, v = ca.SX.sym("x", c.n_phys), ca.SX.sym("a", c.M), ca.SX.sym("v", c.M)
    return ca.Function("power", [x, a, v], list(power(c, cooling(c, x, a, clip=True), a, v)))


def plot(c, res):

    t = np.arange(N_SIM) * c.dt / 60

    fig, ax = plt.subplots(5, 1, sharex=True, figsize=(9, 11))

    ax[0].set_xlim(t[0], t[-1])
    ax[0].plot(t, res["raw"], "k--", label="raw demand")
    ax[0].plot(t, res["Q"].sum(axis=1), label="total cooling")
    ax[0].set_ylabel("kW")
    ax[0].legend()
    ax[1].step(t, res["V"].sum(axis=1), where="post")
    for i in range(c.M):
        ax[2].plot(t, res["Q"][:, i], label=f"unit {i}")
        ax[3].plot(t, res["U"][:, i], label=f"unit {i}")
    ax[1].set_ylabel("active chillers")
    ax[2].set_ylabel("cooling [kW]")
    ax[3].set_ylabel("active flow a")
    ax[4].plot(t, res["X"][:N_SIM, 0], label="return")
    for i in range(c.M):
        ax[4].plot(t, res["X"][:N_SIM, 1 + i], label=f"supply {i}")
    ax[4].set_ylabel("T [°C]")
    ax[4].set_xlabel("time [min]")
    ax[4].legend(ncol=4)
    for a in ax:
        a.grid(alpha=0.3)
    fig.tight_layout()


def main():
    c = ChillerConfig()
    solver = create_solver(c)
    res = run_closed_loop(solver, c)
    total = res["P"].sum() * c.dt / 3600
    switches = np.abs(np.diff(np.vstack([c.initial_switches(), res["V"]]), axis=0)).sum()

    print(f"\nenergy {total:.1f} kWh, switching events {int(switches)}, "
          f"QP/NLP failures {int(np.sum(res['status'] != 0))}/{N_SIM}")

    plot(c, res)
    plt.show()


if __name__ == "__main__":
    main()