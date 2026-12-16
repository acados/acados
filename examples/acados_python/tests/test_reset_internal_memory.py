#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Test that solver.reset() resets all internal memory that is carried between solver calls,
# i.e. globalization memory, adaptive Levenberg-Marquardt parameters, oscillation detection memory, timeout heuristic memory and QP solver memory.
# After a reset, solving a problem has to give exactly the same result as with a freshly created solver.

import sys
sys.path.insert(0, '../pendulum_on_cart/common')

import numpy as np
from casadi import vertcat
from acados_template import AcadosOcp, AcadosOcpSolver
from pendulum_model import export_pendulum_ode_model

N = 20
X0_NOMINAL = np.array([0.0, np.pi, 0.0, 0.0])
X0_OTHER = np.array([0.5, 0.5*np.pi, -1.0, 2.0])


def create_ocp(nlp_solver_type: str, globalization: str, with_adaptive_lm: bool, timeout_heuristic: str, with_oscillation_detection: bool = False) -> AcadosOcp:
    ocp = AcadosOcp()
    ocp.model = export_pendulum_ode_model()
    nx = ocp.model.x.rows()
    nu = ocp.model.u.rows()

    ocp.solver_options.N_horizon = N
    ocp.solver_options.tf = 1.0

    ocp.cost.cost_type = 'NONLINEAR_LS'
    ocp.cost.cost_type_e = 'NONLINEAR_LS'
    ocp.model.cost_y_expr = vertcat(ocp.model.x, ocp.model.u)
    ocp.model.cost_y_expr_e = ocp.model.x
    ocp.cost.W = 2*np.diag([1e3, 1e3, 1e-2, 1e-2, 1e-2])
    ocp.cost.W_e = 2*np.diag([1e3, 1e3, 1e-2, 1e-2])
    ocp.cost.yref = np.zeros((nx+nu,))
    ocp.cost.yref_e = np.zeros((nx,))

    ocp.constraints.x0 = X0_NOMINAL
    if nlp_solver_type != 'DDP':
        # DDP only supports initial state constraints
        Fmax = 80
        ocp.constraints.lbu = np.array([-Fmax])
        ocp.constraints.ubu = np.array([+Fmax])
        ocp.constraints.idxbu = np.array([0])
    if nlp_solver_type == 'SQP_WITH_FEASIBLE_QP':
        # slacked control bounds
        ocp.constraints.idxsbu = np.array([0])
        ocp.cost.zl = 1e2 * np.ones((1,))
        ocp.cost.zu = 1e2 * np.ones((1,))
        ocp.cost.Zl = np.zeros((1,))
        ocp.cost.Zu = np.zeros((1,))

    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_HPIPM'
    ocp.solver_options.hessian_approx = 'GAUSS_NEWTON'
    ocp.solver_options.integrator_type = 'ERK'
    ocp.solver_options.nlp_solver_type = nlp_solver_type
    ocp.solver_options.globalization = globalization
    ocp.solver_options.with_adaptive_levenberg_marquardt = with_adaptive_lm
    ocp.solver_options.with_oscillation_detection = with_oscillation_detection
    if nlp_solver_type == 'SQP_WITH_FEASIBLE_QP':
        ocp.solver_options.globalization_full_step_dual = True
        ocp.solver_options.use_constraint_hessian_in_feas_qp = False
        ocp.solver_options.search_direction_mode = 'BYRD_OMOJOKUN'
        ocp.solver_options.allow_direction_mode_switch_to_nominal = True
    if timeout_heuristic is not None:
        ocp.solver_options.timeout_max_time = 100.0
        ocp.solver_options.timeout_heuristic = timeout_heuristic

    ocp.code_gen_options.code_export_directory = f'c_generated_code_reset_{nlp_solver_type}_{globalization}'
    return ocp


def run_test(nlp_solver_type: str, globalization: str, with_adaptive_lm: bool, timeout_heuristic: str, with_oscillation_detection: bool = False, qp_solver: str = None):
    print(f"\ntesting reset of internal memory for {nlp_solver_type}, {globalization}, adaptive LM {with_adaptive_lm}, timeout heuristic {timeout_heuristic}, oscillation detection {with_oscillation_detection}, QP solver {qp_solver}")
    ocp = create_ocp(nlp_solver_type, globalization, with_adaptive_lm, timeout_heuristic, with_oscillation_detection)
    if qp_solver is not None:
        # warm start the first QP, such that the result depends on the QP solver memory
        ocp.solver_options.qp_solver = qp_solver
        ocp.solver_options.qp_solver_warm_start = 1
        ocp.solver_options.nlp_solver_warm_start_first_qp = True
    solver = AcadosOcpSolver(ocp, verbose=False)

    # reference solve with fresh solver
    solver.solve_for_x0(X0_NOMINAL, fail_on_nonzero_status=False, print_stats_on_failure=False)
    status_ref = solver.status
    stats_ref = solver.get_stats('statistics').copy()
    iterate_ref = solver.get_iterate()
    # NOTE: status 2 (max iter) is fine, all iterations are compared.
    assert status_ref in [0, 2], f"reference solve failed with status {status_ref}"

    # change internal solver state with a different problem
    solver.solve_for_x0(X0_OTHER, fail_on_nonzero_status=False, print_stats_on_failure=False)

    # reset and solve nominal problem again
    # NOTE: reset_x_to_x0_bar uses the current value of lbx_0, so x0 has to be set before the reset.
    solver.set(0, 'lbx', X0_NOMINAL)
    solver.set(0, 'ubx', X0_NOMINAL)
    solver.reset(reset_x_to_x0_bar=True)
    status = solver.solve()
    stats = solver.get_stats('statistics').copy()
    iterate = solver.get_iterate()

    assert status == status_ref, f"status {status} after reset differs from reference status {status_ref}"
    assert stats.shape == stats_ref.shape, f"number of iterations after reset {stats.shape} differs from reference {stats_ref.shape}"
    np.testing.assert_array_equal(stats, stats_ref, err_msg="statistics after reset differ from fresh solver")
    assert iterate_ref.allclose(iterate), f"iterates don't match"
    print(f"success: status {status}, {solver.get_stats('nlp_iter')} iterations, identical results after reset.")


if __name__ == '__main__':
    run_test('SQP', 'MERIT_BACKTRACKING', with_adaptive_lm=True, timeout_heuristic='MAX_OVERALL')
    run_test('SQP', 'FUNNEL_L1PEN_LINESEARCH', with_adaptive_lm=True, timeout_heuristic='MAX_OVERALL')
    run_test('SQP', 'FIXED_STEP', with_adaptive_lm=True, timeout_heuristic=None)
    run_test('SQP', 'FIXED_STEP', with_adaptive_lm=False, timeout_heuristic=None, with_oscillation_detection=True)
    run_test('SQP_WITH_FEASIBLE_QP', 'FUNNEL_L1PEN_LINESEARCH', with_adaptive_lm=False, timeout_heuristic='MAX_OVERALL')
    run_test('DDP', 'MERIT_BACKTRACKING', with_adaptive_lm=True, timeout_heuristic=None)
    for qp_solver in ['PARTIAL_CONDENSING_DAQP', 'FULL_CONDENSING_DAQP']:
        run_test('SQP', 'FIXED_STEP', with_adaptive_lm=False, timeout_heuristic=None, qp_solver=qp_solver)
