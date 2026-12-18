#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

"""Multiphase version of the unstable binary-control tracking example.

The first phase augments the plant state with control history for the
minimum-uptime constraints. A discrete transition then removes this history,
so the final phase uses only the scalar plant state. Consequently, the
minimum-uptime constraints apply only during the first phase.
"""

import casadi as ca
import matplotlib.pyplot as plt
import numpy as np
from acados_template import (
    AcadosModel,
    AcadosMultiphaseOcp,
    AcadosOcp,
    AcadosOcpSolver,
)


N = 30
N_PHASE_0 = 15
N_TRANSITION = 1
N_PHASE_2 = N - N_PHASE_0 - N_TRANSITION
T = 1.5
T_PHASE_0 = 0.4 * T
T_PHASE_2 = T - T_PHASE_0
X0 = 0.9
X_REF = 0.7
MIN_UPTIME = 2


def create_tracking_model(name: str) -> AcadosModel:
    x = ca.SX.sym("x")
    u = ca.SX.sym("u")

    f_expl = x**3 - u

    model = AcadosModel()
    model.name = name
    model.x = x
    model.u = u
    model.f_expl_expr = f_expl
    model.xdot = ca.SX.sym("xdot")
    model.f_impl_expr = f_expl - model.xdot
    model.cost_y_expr = x
    return model


def configure_tracking_phase(ocp: AcadosOcp, terminal: bool = False) -> None:
    ocp.cost.cost_type = "NONLINEAR_LS"
    ocp.cost.W = np.array([[2.0]])
    ocp.cost.yref = np.array([X_REF])

    if terminal:
        ocp.model.cost_y_expr_e = ocp.model.x
        ocp.cost.cost_type_e = "NONLINEAR_LS"
        ocp.cost.W_e = np.array([[2.0]])
        ocp.cost.yref_e = np.array([X_REF])

    ocp.constraints.idxbinu = np.array([0])
    ocp.constraints.idxbu = np.array([0])
    ocp.constraints.lbu = np.array([0.0])
    ocp.constraints.ubu = np.array([1.0])


def create_multiphase_solver() -> tuple[AcadosOcpSolver, AcadosMultiphaseOcp]:
    mocp = AcadosMultiphaseOcp(
        N_list=[N_PHASE_0, N_TRANSITION, N_PHASE_2]
    )
    mocp.name = "minmpc_varying_state_dimension"

    # Phase 0: retain the recent controls as states to enforce minimum uptime.
    time_steps_phase_0 =  N_PHASE_0 * [T_PHASE_0 / N_PHASE_0]
    phase_0 = AcadosOcp()
    phase_0.model = create_tracking_model("minmpc_history")
    phase_0.solver_options.integrator_type = "IRK"
    _, u_history = phase_0.reformulate_with_history(N_u_history=MIN_UPTIME)
    phase_0.formulate_up_down_time_constraints(
        phase_0.model.u, u_history, min_uptime=MIN_UPTIME,
        time_steps=time_steps_phase_0
    )
    # The phase integrator is configured on the multiphase OCP below.
    phase_0.solver_options.integrator_type = "ERK"
    configure_tracking_phase(phase_0)
    phase_0.constraints.x0 = np.concatenate(
        (np.zeros(MIN_UPTIME), np.array([X0]))
    )
    mocp.set_phase(phase_0, 0)

    # The transition preserves x while discarding the control-history states.
    transition = AcadosOcp()
    transition.model = AcadosModel()
    transition.model.name = "minmpc_history_transition"
    transition.model.x = ca.SX.sym(
        "x_transition", MIN_UPTIME + 1
    )
    transition.model.u = ca.SX.sym("u_transition", 0, 0)
    transition.model.disc_dyn_expr = transition.model.x[-1]
    transition.model.cost_expr_ext_cost = ca.SX(0)
    transition.cost.cost_type = "EXTERNAL"
    mocp.set_phase(transition, 1)

    # Phase 2: continue tracking with the original scalar plant model.
    phase_2 = AcadosOcp()
    phase_2.model = create_tracking_model("minmpc_scalar")
    configure_tracking_phase(phase_2, terminal=True)
    mocp.set_phase(phase_2, 2)

    mocp.mocp_opts.integrator_type = ["IRK_WITH_DISCRETE", "DISCRETE", "IRK"]
    mocp.solver_options.tf = T
    mocp.solver_options.time_steps = np.array(
       time_steps_phase_0
        + [0.0]
        + N_PHASE_2 * [T_PHASE_2 / N_PHASE_2]
    )
    mocp.solver_options.cost_scaling = np.array(
        N_PHASE_0 * [T_PHASE_0 / N_PHASE_0]
        + [1.0]
        + N_PHASE_2 * [T_PHASE_2 / N_PHASE_2]
        + [1.0]
    )
    mocp.solver_options.nlp_solver_type = "SQP_RTI"
    mocp.solver_options.hessian_approx = "GAUSS_NEWTON"
    mocp.solver_options.levenberg_marquardt = 1e-6
    mocp.solver_options.qp_solver = "PARTIAL_CONDENSING_DAQP"
    mocp.solver_options.qp_solver_cond_N = N
    mocp.solver_options.qp_solver_iter_max = 100

    return AcadosOcpSolver(mocp, verbose=False), mocp


def main() -> None:
    solver, mocp = create_multiphase_solver()

    state_dims = [model.x.numel() for model in mocp.model]
    transition_output_dim = mocp.model[1].disc_dyn_expr.numel()
    print(
        f"State dimensions by phase: {state_dims}; "
        f"transition output dimension: {transition_output_dim}"
    )

    status = solver.solve()
    solver.print_statistics()
    if status != 0:
        raise RuntimeError(f"acados returned status {status}")

    iterate = solver.get_iterate()
    x_traj = np.array([
        np.asarray(x).reshape(-1)[-1 if k <= N_PHASE_0 else 0]
        for k, x in enumerate(iterate.x)
    ])
    u_traj = np.full(N, np.nan)
    for k, u in enumerate(iterate.u):
        u_values = np.asarray(u).reshape(-1)
        if u_values.size:
            u_traj[k] = u_values[0]

    print(f"Open-loop cost: {solver.get_cost():.6f}")

    time_nodes = mocp.solver_options.shooting_nodes
    transition_time = time_nodes[N_PHASE_0]
    fig, axes = plt.subplots(2, 1, sharex=True)
    axes[0].plot(time_nodes, x_traj, label="solution")
    axes[0].axhline(X_REF, color="C1", linestyle="--", label="reference")
    axes[0].axvline(
        transition_time, color="k", linestyle=":", label="state-dimension transition"
    )
    axes[0].set_ylabel("$x$")
    axes[0].legend()
    axes[1].step(time_nodes[:-1], u_traj, where="post")
    axes[1].set_ylabel("$u$")
    axes[1].set_xlabel("time [s]")
    for ax in axes:
        ax.grid(True)
    axes[1].axvline(transition_time, color="k", linestyle=":")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
