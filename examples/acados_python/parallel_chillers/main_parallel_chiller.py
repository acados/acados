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

with M = 3 chillers in parallel.

States   x = [T_return, T_supply_1..M]
Controls u = [a_1..M (active flow = v*m), T_set_1..M, v_1..M]   (v is binary)
Params   p = [raw demand, filtered load] of each stage (forecast)
"""

from dataclasses import dataclass
from pathlib import Path
from time import perf_counter

import casadi as ca
import numpy as np
import matplotlib.pyplot as plt
from acados_template import (AcadosOcp, AcadosModel, AcadosMixedIntegerOcpSolver, AcadosSim, AcadosSimSolver,
                             DwellTime, SwitchingPenalty, ACADOS_INFTY, latexify_plot)

latexify_plot()

# ------------------------------------------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------------------------------------------
N = 20                      # prediction horizon (intervals)
N_SIM = 480                 # closed-loop steps (24 h)
MIN_UPTIME = 0              # optional dwell times of the non-permanent units, multiples of dt (0: none)
MIN_DOWNTIME = 0
N_HORIZON_BINARY = 5       # binary constraints are enforced at stages 0..N_HORIZON_BINARY-1 (rest relaxed)

# Soft constraints: violations are penalized with SLACK_PENALTY_L1 * s + 0.5 * SLACK_PENALTY_L2 * s^2 per slack s
SOFT_NONLINEAR_CONSTRAINTS = False  # cooling capacity 0 <= q/capacity <= 1, stages 0..N-1
SOFT_STATE_BOUNDS = True           # temperature bounds, stages 1..N
SOFT_LINEAR_CONSTRAINTS = False     # sum(v) >= 1 and flow_min*v <= a <= flow_max*v, stages 0..N-1
SLACK_PENALTY_L1 = 1e3
SLACK_PENALTY_L2 = 1e2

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
    N_int: int = 1              # RK4 substeps per interval

    @property
    def n_thermal(self):
        return self.M + 1

    @property
    def n_phys(self):
        return self.n_thermal

    def initial_state(self):
        return np.full(self.n_phys, INITIAL_TEMPERATURE)

    def initial_switches(self):
        v = np.zeros(self.M)
        v[self.permanent_on_unit or 0] = 1.0
        return v


# ------------------------------------------------------------------------------------------------------------------
# Model
# ------------------------------------------------------------------------------------------------------------------
def cooling(c: ChillerConfig, x, a):
    """Eq. (1a): cooling of each unit."""
    return c.eta_r * c.cp * a * (x[0] - x[1:c.n_thermal])


def power(c: ChillerConfig, q, a, v):
    """Eq. (3): chiller power q/COP(PLR) + rho*v and pump power gamma*a^3, per unit."""
    plr = q / c.capacity
    a0, a1, a2 = COP_COEFFICIENTS
    cop = a0 + a1 * plr + a2 * plr**2
    chiller = q / ca.fmax(cop, 0.5) + c.rho * v  # COP floor only matters outside the feasible interval
    pump = c.gamma * a**3
    return chiller, pump


def create_plant(c: ChillerConfig) -> AcadosSimSolver:
    """Create the plant integrator."""
    n = c.n_phys
    x = ca.SX.sym("x", n)
    u = ca.SX.sym("u", 2*c.M)
    load = ca.SX.sym("load")
    a, T_set = u[:c.M], u[c.M:]
    q = cooling(c, x, a)
    T = x[:c.n_thermal]
    T_dot = ca.vertcat((load - ca.sum1(q)) / c.C_r,
                       -c.eta_s * c.cp * a * (T[1:] - T_set) / c.C_i)

    model = AcadosModel()
    model.name = "chiller_plant"
    model.x = x
    model.xdot = ca.SX.sym("xdot", n)
    model.u = u
    model.p = load
    model.f_expl_expr = T_dot

    sim = AcadosSim()
    sim.model = model
    sim.parameter_values = np.zeros(1)
    sim.solver_options.T = c.dt
    sim.solver_options.integrator_type = "ERK"
    sim.solver_options.num_stages = 4
    sim.solver_options.num_steps = c.N_int
    return AcadosSimSolver(sim, verbose=False)


def create_model(c: ChillerConfig, name="chiller") -> AcadosModel:
    M, n = c.M, c.n_phys
    x = ca.SX.sym("x", n)
    u = ca.SX.sym("u", 2*M)                  # [a, T_set]
    v = ca.SX.sym("v", M)                    # binary switches
    p = ca.SX.sym("p", 2)                    # [raw demand, filtered load]
    raw, load = p[0], p[1]

    a, T_set = u[:M], u[M:2*M]
    q = cooling(c, x, a)
    T_dot = ca.vertcat((load - ca.sum1(q)) / c.C_r,
                       -c.eta_s * c.cp * a * (x[1:c.n_thermal] - T_set) / c.C_i)
    chiller, pump = power(c, q, u[:M], v)

    # power + demand tracking. Switching penalties are added by the MI solver.
    cost = ca.sum1(chiller + pump) + c.tracking_weight * (ca.sum1(q) - raw)**2

    model = AcadosModel()
    model.name = name
    model.x = x
    model.u = ca.vertcat(u, v)
    model.p = p
    model.f_expl_expr = T_dot
    model.reformulate_with_discrete_dynamics(c.dt, num_steps=c.N_int, num_stages=4)
    model.f_expl_expr = []
    model.cost_expr_ext_cost = cost
    model.cost_expr_ext_cost_0 = cost
    model.cost_expr_ext_cost_e = ca.SX(0)                          # no terminal cost
    model.con_h_expr = q / c.capacity
    model.con_h_expr_0 = model.con_h_expr
    model.x_labels = ["T_return"] + [f"T_supply_{i}" for i in range(M)]
    model.u_labels = [f"a_{i}" for i in range(M)] + [f"T_set_{i}" for i in range(M)] + [f"v_{i}" for i in range(M)]

    return model


# ------------------------------------------------------------------------------------------------------------------
# OCP and solver
# ------------------------------------------------------------------------------------------------------------------
def create_solver(c: ChillerConfig) -> AcadosMixedIntegerOcpSolver:
    M, n, nu = c.M, c.n_phys, 3 * c.M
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

    # box constraints on the physical states (stages 1..N)
    xmin = np.r_[np.full(c.n_thermal, c.temperature_min), np.zeros(n - c.n_thermal)]
    xmax = np.r_[c.return_max, np.full(M, c.temperature_max), np.full(n - c.n_thermal, c.capacity)]
    ocp.constraints.idxbx, ocp.constraints.lbx, ocp.constraints.ubx = np.arange(n), xmin, xmax
    ocp.constraints.idxbx_e, ocp.constraints.lbx_e, ocp.constraints.ubx_e = np.arange(n), xmin, xmax
    ocp.constraints.x0 = c.initial_state()

    # linear path constraints: sum(v) >= 1 and flow_min*v <= a <= flow_max*v
    C, D = np.zeros((1 + 2*M, n)), np.zeros((1 + 2*M, nu))
    lg, ug = np.zeros(1 + 2*M), np.zeros(1 + 2*M)
    D[0, 2*M:] = 1.0
    lg[0], ug[0] = 1.0, ACADOS_INFTY
    for i in range(M):
        D[1 + i, [i, 2*M + i]] = [1.0, -c.flow_min]
        lg[1 + i], ug[1 + i] = 0.0, ACADOS_INFTY
        D[1 + M + i, [i, 2*M + i]] = [1.0, -c.flow_max]
        lg[1 + M + i], ug[1 + M + i] = -ACADOS_INFTY, 0.0
    ocp.constraints.C, ocp.constraints.D, ocp.constraints.lg, ocp.constraints.ug = C, D, lg, ug

    # nonlinear path constraints: 0 <= q/capacity <= 1
    lh, uh = np.zeros(M), np.ones(M)
    ocp.constraints.lh, ocp.constraints.uh = lh, uh
    # stage 0: the state is fixed, so q_0 >= 0 is enforced through bounds on the controls, see first_stage_bounds()
    lh_0 = lh.copy()
    lh_0[:M] = -ACADOS_INFTY
    ocp.constraints.lh_0, ocp.constraints.uh_0 = lh_0, uh.copy()

    set_soft_constraints(ocp)

    # solver options
    opts = ocp.solver_options
    opts.N_horizon = N
    opts.tf = N * c.dt
    opts.integrator_type = "DISCRETE"
    opts.nlp_solver_type = "SQP"
    opts.hessian_approx = "EXACT"
    opts.qp_solver = "PARTIAL_CONDENSING_DAQP"     # required for binary inputs
    opts.regularize_method = "PROJECT"
    opts.reg_adaptive_eps = True
    opts.cost_scaling = np.ones(N + 1)
    # opts.nlp_solver_max_iter = 100
    opts.nlp_solver_tol_comp = 1e-5
    opts.nlp_solver_tol_eq = 1e-5
    opts.nlp_solver_tol_ineq = 1e-5
    opts.nlp_solver_tol_stat = 1e-4

    opts.qp_solver_abs_subopt = 1e-3
    opts.qp_solver_rel_subopt = 1e-6
    opts.qp_solver_iter_max = 500

    ocp.code_gen_options.code_export_directory = "codegen_parallel_chillers"


    # optional dwell times (units that are always on cannot have them: their v is fixed to 1)
    dwell_times = {}
    if MIN_UPTIME > 1 or MIN_DOWNTIME > 1:
        dwell_times = {2*M + i: DwellTime(min_uptime=MIN_UPTIME, min_downtime=MIN_DOWNTIME)
                       for i in range(M) if i != c.permanent_on_unit}
    switching_penalties = {
        2*M + i: SwitchingPenalty(w_quad=2.0 * c.switching_weight)
        for i in range(M) if i != c.permanent_on_unit
    }
    # binary and dwell-time constraints at the first N_HORIZON_BINARY stages only: with dwell times, the solver
    # formulates a multiphase OCP whose later stages carry no dwell-time history
    return AcadosMixedIntegerOcpSolver(ocp, dwell_times=dwell_times,
                                       switching_penalties=switching_penalties,
                                       N_horizon_binary=N_HORIZON_BINARY)


def set_soft_constraints(ocp: AcadosOcp) -> None:
    """Soften the constraint groups selected by the SOFT_* flags, with the same penalty for every slack."""
    con = ocp.constraints
    if SOFT_STATE_BOUNDS:      # stage 0 has no state bounds besides x0, which is not softened
        con.idxsbx = np.arange(con.idxbx.size)
        con.idxsbx_e = np.arange(con.idxbx_e.size)
    if SOFT_LINEAR_CONSTRAINTS:
        con.idxsg = np.arange(con.lg.size)
    if SOFT_NONLINEAR_CONSTRAINTS:
        con.idxsh = np.arange(con.lh.size)
        con.idxsh_0 = np.arange(con.lh_0.size)

    # number of slacks per stage: the path g and h rows also act at stage 0, the state bounds do not
    ns_0 = con.idxsg.size + con.idxsh_0.size
    ns = con.idxsbx.size + con.idxsg.size + con.idxsh.size
    ns_e = con.idxsbx_e.size
    for suffix, n_slack in (("_0", ns_0), ("", ns), ("_e", ns_e)):
        if n_slack == 0:
            continue
        for field, weight in (("zl", SLACK_PENALTY_L1), ("zu", SLACK_PENALTY_L1),
                              ("Zl", SLACK_PENALTY_L2), ("Zu", SLACK_PENALTY_L2)):
            setattr(ocp.cost, f"{field}{suffix}", np.full(n_slack, weight))


def max_slack(solver: AcadosMixedIntegerOcpSolver) -> float:
    """Largest slack, i.e. constraint violation, along the predicted trajectory (0 without soft constraints)."""
    slacks = [solver.get(k, field) for k in range(N + 1) for field in ("sl", "su")]
    return max((float(np.max(s)) for s in slacks if np.size(s) > 0), default=0.0)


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
    Bounds of stage 0 that keep the first-interval cooling nonnegative.

    The initial state is fixed, hence q_0 = eta_r*cp*a_0*(T_return - T_supply) is linear in a_0:
    a unit with a negative temperature difference cannot cool, so it is switched off (a = 0).
    The permanently-on unit cannot be switched off, it is allowed to run at its minimum flow instead
    (slightly negative cooling for one interval).
    """
    M = c.M
    lbu = np.r_[np.zeros(M), np.full(M, c.temperature_min), np.zeros(M)]
    ubu = np.r_[np.full(M, c.flow_max), np.full(M, c.temperature_max), np.ones(M)]
    if c.permanent_on_unit is not None:
        lbu[2*M + c.permanent_on_unit] = 1.0
    lbx1 = np.full(c.n_thermal, c.temperature_min)
    for i, diff in enumerate(x_phys[0] - x_phys[1:c.n_thermal]):
        if diff < 0 and i != c.permanent_on_unit:
            ubu[i] = 0.0
            ubu[2*M + i] = 0.0
    return lbu, ubu, lbx1


def nominal_guess(c: ChillerConfig, plant: AcadosSimSolver):
    """Roll out a constant nominal input (first unit running at NOMINAL_FLOW) as initial guess."""
    x = c.initial_state()
    v = c.initial_switches()
    u = np.r_[NOMINAL_FLOW * v, np.full(c.M, INITIAL_TEMPERATURE), v]
    xs, us = [x], []
    for _ in range(N):
        x = plant.simulate(x=x, u=u[:2*c.M], p=np.array([NOMINAL_LOAD]))
        xs.append(x)
        us.append(u)
    return np.array(xs), np.array(us)


def run_closed_loop(solver: AcadosMixedIntegerOcpSolver, c: ChillerConfig):
    plant = create_plant(c)
    raw, filtered = demand_profile(c, N_SIM + N)
    q_fun, power_f = cooling_fun(c), power_fun(c)

    x_phys = c.initial_state()
    X, U, V = [x_phys], [], []
    Q, P, status_list, slack_list = [], [], [], []

    xs, us = nominal_guess(c, plant)
    solver.set_flat("x", np.asarray(xs).flatten())
    solver.set_flat("u", np.asarray(us).flatten())

    # History of binary inputs (newest first), initialized from the plant's starting configuration.
    u_initial = np.r_[np.zeros(2*c.M), c.initial_switches()]
    u_history = np.tile(u_initial[solver.history_inputs], (solver.N_u_history, 1))
    preparation_times, feedback_times = [], []

    for k in range(N_SIM):
        # update parameters
        for j in range(N + 1):
            jj = min(j, N - 1)
            # stage_index skips the transition stage of the multiphase formulation (identity otherwise)
            solver.set(solver.stage_index(j), "p", np.array([raw[k + jj], filtered[k + jj]]))

        # Preparation phase: solve NLP with binaries fixed to previous solution and using predicted state
        if k > 0:
            phase_start = perf_counter()
            u0 = solver.solve_for_x0_fixed_binaries(x_predicted, u_history=u_history, N_horizon_binary=N_HORIZON_BINARY-1)
            preparation_times.append(perf_counter() - phase_start)

        # Feedback phase: set true state and solve MIQP
        phase_start = perf_counter()
        lbu, ubu, lbx1 = first_stage_bounds(c, x_phys)
        solver.set(0, "lbu", lbu)
        solver.set(0, "ubu", ubu)
        solver.set(1, "lbx", lbx1)

        u0 = solver.solve_for_x0(x_phys, N_horizon_binary=N_HORIZON_BINARY, u_history=u_history)
        feedback_times.append(perf_counter() - phase_start)
        status = solver.status
        slack = max_slack(solver)

        status_list.append(status)
        slack_list.append(slack)

        a, T_set, v = u0[:c.M], u0[c.M:2*c.M], np.rint(u0[2*c.M:])
        a = np.where(v == 0, 0.0, a) # off units carry no flow
        u_applied = np.r_[a, T_set]
        q_now = np.asarray(q_fun(x_phys, a)).reshape(-1)
        chiller, pump = (np.asarray(f).reshape(-1) for f in power_f(x_phys, a, v))
        Q.append(q_now)
        P.append(np.r_[chiller.sum(), pump.sum()])

        x_phys = plant.simulate(x=x_phys, u=u_applied, p=np.array([filtered[k]]))

        u_history = solver.update_u_history(u_history, np.r_[u_applied, v])

        X.append(x_phys)
        U.append(u_applied)
        V.append(v)

        solver.shift_solution()

        x_predicted = solver.get(0, "x") # after the shift the predicted state the initial state

        print(f"k={k:3d}  status={status}  v={v.astype(int)}  a={np.round(a, 1)}  "
              f"Q={q_now.sum():7.1f} kW (raw demand {raw[k]:7.1f})  T_ret={x_phys[0]:5.2f}  "
              f"max slack={slack:.2e}")

    print("\nSolver phase timing (wall-clock):")
    for phase_name, durations in (("Feedback", feedback_times), ("Preparation", preparation_times)):
        times = np.asarray(durations)
        if times.size:
            print(f"  {phase_name}: {times.size} calls, total={times.sum():.3f} s, "
                  f"mean={times.mean() * 1e3:.2f} ms, median={np.median(times) * 1e3:.2f} ms, "
                  f"min={times.min() * 1e3:.2f} ms, max={times.max() * 1e3:.2f} ms")
        else:
            print(f"  {phase_name}: no calls")

    return dict(X=np.array(X), U=np.array(U), V=np.array(V), Q=np.array(Q), P=np.array(P),
                raw=raw[:N_SIM], filtered=filtered[:N_SIM], status=np.array(status_list),
                slack=np.array(slack_list))


def cooling_fun(c):
    x, a = ca.SX.sym("x", c.n_phys), ca.SX.sym("a", c.M)
    return ca.Function("cooling", [x, a], [cooling(c, x, a)])


def power_fun(c):
    x, a, v = ca.SX.sym("x", c.n_phys), ca.SX.sym("a", c.M), ca.SX.sym("v", c.M)
    return ca.Function("power", [x, a, v], list(power(c, cooling(c, x, a), a, v)))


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
          f"QP/NLP failures {int(np.sum(res['status'] != 0))}/{N_SIM}, "
          f"max predicted constraint violation (slack) {res['slack'].max():.2e}")

    plot(c, res)
    plt.show()


if __name__ == "__main__":
    main()