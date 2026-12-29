# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import numpy as np
from acados_template import AcadosOcp, AcadosMultiphaseOcp, AcadosOcpSolver, AcadosFatropOcpSolver, ACADOS_INFTY
from minimal_transition_example import (T_HORIZON, formulate_double_integrator_ocp,
                                        formulate_single_integrator_ocp, get_transition_model, L2_COST_P, L2_COST_V)

TEST_TOL = 5e-5


def raise_test_failure_message(msg: str):
    raise Exception(msg)


def create_transition_mocp() -> AcadosMultiphaseOcp:
    """Phases with different nx, connected by a discrete transition stage with nu = 0."""
    N_list = [10, 1, 15]
    mocp = AcadosMultiphaseOcp(N_list=N_list)
    mocp.set_phase(formulate_double_integrator_ocp(), 0)

    transition = AcadosOcp()
    transition.model = get_transition_model()
    transition.cost.cost_type = 'NONLINEAR_LS'
    transition.model.cost_y_expr = transition.model.x
    transition.cost.W = np.diag([L2_COST_P, 1e-1 * L2_COST_V])
    transition.cost.yref = np.zeros(2)
    mocp.set_phase(transition, 1)

    mocp.set_phase(formulate_single_integrator_ocp(), 2)
    mocp.mocp_opts.integrator_type = ['ERK', 'DISCRETE', 'ERK']

    T1 = 0.4 * T_HORIZON
    T2 = T_HORIZON - T1
    mocp.solver_options.tf = T_HORIZON
    mocp.solver_options.time_steps = np.array(N_list[0] * [T1 / N_list[0]] + [0.0] + N_list[2] * [T2 / N_list[2]])
    mocp.solver_options.cost_scaling = np.array(N_list[0] * [T1 / N_list[0]] + [1.0] +
                                                N_list[2] * [T2 / N_list[2]] + [1.0])
    return mocp


def create_equal_dims_mocp() -> AcadosMultiphaseOcp:
    """Two phases with the same dims but different cost and constraints."""
    N_list = [10, 10]
    mocp = AcadosMultiphaseOcp(N_list=N_list)
    mocp.set_phase(formulate_double_integrator_ocp(), 0)

    phase_1 = formulate_double_integrator_ocp()
    phase_1.model.name = 'double_integrator_vmax'
    phase_1.cost.W = np.diag([1e1, 1e-2, 1e-3])
    phase_1.model.con_h_expr = phase_1.model.x[1] ** 2
    phase_1.constraints.lh = np.array([-ACADOS_INFTY])
    phase_1.constraints.uh = np.array([1.0])
    phase_1.cost.cost_type_e = 'NONLINEAR_LS'
    phase_1.model.cost_y_expr_e = phase_1.model.x
    phase_1.cost.W_e = np.diag([1e1, 1e0])
    phase_1.cost.yref_e = np.zeros(2)
    mocp.set_phase(phase_1, 1)

    mocp.mocp_opts.integrator_type = ['ERK', 'ERK']
    mocp.solver_options.tf = T_HORIZON
    return mocp


def set_options(mocp: AcadosMultiphaseOcp, name: str):
    opts = mocp.solver_options
    opts.nlp_solver_type = 'SQP'
    opts.hessian_approx = 'EXACT'
    opts.nlp_solver_max_iter = 200
    for tol in ['nlp_solver_tol_stat', 'nlp_solver_tol_eq', 'nlp_solver_tol_ineq', 'nlp_solver_tol_comp']:
        setattr(opts, tol, 1e-9)
    mocp.name = name
    mocp.code_gen_options.code_export_directory = f'c_generated_code_{name}'
    mocp.code_gen_options.json_file = f'acados_ocp_{name}.json'


def main(create_mocp, name: str):
    ## solve using acados
    mocp = create_mocp()
    set_options(mocp, name)
    mocp.solver_options.globalization = 'MERIT_BACKTRACKING'
    mocp.solver_options.regularize_method = 'MIRROR'
    ocp_solver = AcadosOcpSolver(mocp, verbose=False)
    status = ocp_solver.solve()
    if status != 0:
        raise_test_failure_message(f'acados solver returned status {status}.')

    ## solve using fatrop, from the same initial guess
    mocp_fatrop = create_mocp()
    set_options(mocp_fatrop, f'{name}_fatrop')
    fatrop_solver = AcadosFatropOcpSolver(mocp_fatrop, verbose=False)
    status = fatrop_solver.solve()
    fatrop_solver.print_statistics()
    if status != 0:
        raise_test_failure_message(f'fatrop solver returned status {status}.')

    # evaluate difference
    ref = ocp_solver.get_flat_iterate()
    sol = fatrop_solver.get_flat_iterate()
    if not ref.allclose(sol, rtol=TEST_TOL, atol=TEST_TOL):
        diff = {field: np.max(np.abs(getattr(ref, field) - getattr(sol, field)), initial=0.0)
                for field in ['x', 'u', 'pi', 'lam']}
        raise_test_failure_message(f'Test failed: acados and fatrop solution differ, max abs difference per field: {diff}')
    if abs(ocp_solver.get_cost() - fatrop_solver.get_cost()) > TEST_TOL:
        raise_test_failure_message('Test failed: cost of acados and fatrop solution differ.')
    print(f'{name}: acados SQP {ocp_solver.get_stats("nlp_iter")} iterations, '
          f'max abs difference x {np.max(np.abs(ref.x - sol.x)):.2e}, u {np.max(np.abs(ref.u - sol.u)):.2e}')

    del ocp_solver, fatrop_solver


if __name__ == '__main__':
    main(create_transition_mocp, 'fatrop_mocp_transition')
    main(create_equal_dims_mocp, 'fatrop_mocp_equal_dims')
