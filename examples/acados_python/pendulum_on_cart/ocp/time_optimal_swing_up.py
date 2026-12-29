#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import sys
sys.path.insert(0, '../common')

from acados_template import AcadosOcp, AcadosOcpSolver, ACADOS_INFTY, AcadosOcpOptions
from pendulum_model import export_pendulum_ode_model
import numpy as np


def formulate_ocp(opts: AcadosOcpOptions) -> AcadosOcp:
    # create ocp object to formulate the OCP
    N = 100
    Tf = 1.0

    # Parameters
    max_f = 5.
    max_x1 = 1.0
    max_v = 2.0

    x1_0 = 0.0
    theta_0 = np.pi
    dx1_0 = 0.0
    dtheta_0 = 0.0

    theta_f = 0.0
    dx1_f = 0.0
    dtheta_f = 0.0

    ocp = AcadosOcp()

    ocp.model = export_pendulum_ode_model()

    ocp.model.name = opts.qpscaling_scale_objective
    ocp.name = ocp.model.name

    # Initial conditions
    ocp.constraints.lbx_0 = np.array([x1_0, theta_0, dx1_0, dtheta_0])
    ocp.constraints.ubx_0 = np.array([x1_0, theta_0, dx1_0, dtheta_0])
    ocp.constraints.idxbx_0 = np.array([0, 1, 2, 3])

    # Actuator constraints
    ocp.constraints.lbu = np.array([-max_f])
    ocp.constraints.ubu = np.array([+max_f])
    ocp.constraints.idxbu = np.array([0])

    # intermediate state bounds
    ocp.constraints.lbx = np.array([-max_x1, -max_v])
    ocp.constraints.ubx = np.array([max_x1, max_v])
    ocp.constraints.idxbx = np.array([0, 2])

    # Terminal constraints
    ocp.constraints.lbx_e = np.array([theta_f, dx1_f, dtheta_f])
    ocp.constraints.ubx_e = np.array([theta_f, dx1_f, dtheta_f])
    ocp.constraints.idxbx_e = np.array([1, 2, 3])

    # Time transformation
    ocp.reformulate_with_time_transformation(dt_as_control=False, dt_min=0., dt_max=ACADOS_INFTY)

    # Define objective function
    ocp.cost.cost_type_e = 'EXTERNAL'
    ocp.model.cost_expr_ext_cost_e = ocp.model.x[-1]

    # set solver options
    ocp.solver_options = opts
    ocp.solver_options.N_horizon = N
    ocp.solver_options.tf = Tf

    return ocp


def main(scale_objective: bool, use_clarabel: bool = False):

    opts = AcadosOcpOptions()
    if use_clarabel:
        opts.qp_solver = 'PARTIAL_CONDENSING_CLARABEL'
        opts.byrd_omojokon_slack_relaxation_factor = 1.1
    else:
        opts.qp_solver = 'PARTIAL_CONDENSING_HPIPM'
    opts.qp_solver_mu0 = 1e3
    opts.hessian_approx = 'EXACT'
    opts.regularize_method = 'MIRROR'
    opts.integrator_type = 'ERK'
    opts.print_level = 1
    opts.nlp_solver_max_iter = 1000
    opts.qp_solver_iter_max = 1000

    opts.nlp_solver_type = 'SQP_WITH_FEASIBLE_QP'#'SQP'#

    # Globalization
    opts.globalization = 'FUNNEL_L1PEN_LINESEARCH'#'MERIT_BACKTRACKING'#
    opts.globalization_full_step_dual = True
    opts.globalization_funnel_use_merit_fun_only = False

    # Scaling
    if scale_objective:
        opts.qpscaling_scale_objective = "OBJECTIVE_GERSHGORIN"
    else:
        opts.qpscaling_scale_objective = "NO_OBJECTIVE_SCALING"

    ocp = formulate_ocp(opts)

    N = ocp.solver_options.N_horizon

    # create solver
    ocp_solver = AcadosOcpSolver(ocp, verbose=False)

    # initialize
    T0 = 1.0
    for i in range(N):
        ocp_solver.set(i, "x", np.array([0.0, np.pi, 0.0, 0.0, T0]))
        ocp_solver.set(i, "u", np.array([0.0]))
    ocp_solver.set(N, "x", np.array([0.0, np.pi, 0.0, 0.0, T0]))

    # solve
    status = ocp_solver.solve()

    if use_clarabel:
        if status != 0:
            raise ValueError("Clarabel should solve the qps when slack relaxation factor is large!")
        print(f"Solver converged with Clarabel and large slack relaxation factors, status: {status}.")
    else:
        if scale_objective:
            if status != 0:
                raise ValueError("Objective scaling should make the problem solvable!")
            print(f"Objective scaling worked, status: {status}.")
        else:
            if status == 0:
                raise ValueError("Expected the unscaled problem to fail.")
            print("Problem not solvable without objective scaling, as expected.")


if __name__ == "__main__":
    main(scale_objective=False)
    main(scale_objective=True)
    main(scale_objective=False, use_clarabel=True)
