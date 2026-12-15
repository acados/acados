#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Test option force_full_step:
# - if True, the step size is 1.0 in all iterations, independent of the globalization
# - if turned off again, the solver behaves exactly like a solver for which the option was never turned on.
# - not supported for DDP and SQP_RTI

import numpy as np
from acados_template import AcadosOcp, AcadosOcpSolver
from test_reset_internal_memory import create_ocp, N, X0_NOMINAL, X0_OTHER

X0_MILD = np.array([0.1, 0.2, 0.0, 0.0])


def create_solver(nlp_solver_type: str, globalization: str, name: str, force_full_step: bool = False) -> AcadosOcpSolver:
    ocp: AcadosOcp = create_ocp(nlp_solver_type, globalization, with_adaptive_lm=False, timeout_heuristic=None)
    ocp.model.name = f'{ocp.model.name}_{name}'
    ocp.code_gen_options.code_export_directory = f'c_generated_code_{name}'
    ocp.code_gen_options.json_file = f'{name}.json'
    ocp.solver_options.force_full_step = force_full_step
    ocp.solver_options.nlp_solver_max_iter = 30
    return AcadosOcpSolver(ocp, verbose=False)


def solve(solver: AcadosOcpSolver, x0: np.ndarray):
    """solve from a default initialization without resetting any solver memory"""
    for i in range(N+1):
        solver.set(i, 'x', x0)
        solver.set(i, 'lam', np.zeros_like(solver.get(i, 'lam')))
        if i < N:
            solver.set(i, 'u', np.zeros((1,)))
            solver.set(i, 'pi', np.zeros((4,)))
            for field in ['sl', 'su']:
                solver.set(i, field, np.zeros_like(solver.get(i, field)))
    solver.set(0, 'lbx', x0)
    solver.set(0, 'ubx', x0)
    solver.solve()
    return solver.get_iterate()


def get_alpha(solver: AcadosOcpSolver, nlp_solver_type: str) -> np.ndarray:
    """step sizes of all iterations"""
    if nlp_solver_type == 'SQP_WITH_FEASIBLE_QP':
        # get_stats('alpha') is not available; first row of statistics is the iteration index
        return solver.get_stats('statistics')[11][1:].copy()
    return solver.get_stats('alpha')[1:].copy()


def assert_equal_iterates(iterate, iterate_ref, msg: str):
    assert iterate.allclose(iterate_ref, rtol=0.0, atol=1e-10), msg


def test_sqp_type(nlp_solver_type: str, globalization: str):
    print(f"\ntesting force_full_step for {nlp_solver_type}, {globalization}")
    key = f'ffs_{nlp_solver_type}_{globalization}'.lower()
    solver = create_solver(nlp_solver_type, globalization, key)

    # reference with globalization
    iterate_glob = solve(solver, X0_NOMINAL)
    alpha_glob = get_alpha(solver, nlp_solver_type)
    assert np.min(alpha_glob) < 1.0, "test problem should require globalization"

    # force full step
    solver.options_set('force_full_step', True)
    iterate_full = solve(solver, X0_NOMINAL)
    alpha_full = get_alpha(solver, nlp_solver_type)
    assert len(alpha_full) > 0
    np.testing.assert_array_equal(alpha_full, 1.0)

    # compare with solver without globalization
    ref_solver = create_solver(nlp_solver_type, 'FIXED_STEP', key + '_ref')
    assert_equal_iterates(iterate_full, solve(ref_solver, X0_NOMINAL), "force_full_step differs from FIXED_STEP with step length 1.0")

    # turn off again after solving a different problem
    solve(solver, X0_OTHER)
    solver.options_set('force_full_step', False)
    iterate = solve(solver, X0_NOMINAL)
    np.testing.assert_array_equal(get_alpha(solver, nlp_solver_type), alpha_glob)
    assert_equal_iterates(iterate, iterate_glob, "result differs after turning off force_full_step")


def test_not_supported(nlp_solver_type: str, globalization: str):
    print(f"\ntesting that force_full_step is rejected for {nlp_solver_type}")
    key = f'ffs_{nlp_solver_type}'.lower()
    # at solver creation
    try:
        create_solver(nlp_solver_type, globalization, key, force_full_step=True)
    except NotImplementedError as e:
        print(f"got expected error: {e}")
    else:
        raise AssertionError(f"creating a {nlp_solver_type} solver with force_full_step=True should fail")

    # at runtime
    solver = create_solver(nlp_solver_type, globalization, key)
    try:
        solver.options_set('force_full_step', True)
    except NotImplementedError as e:
        print(f"got expected error: {e}")
    else:
        raise AssertionError(f"setting force_full_step=True for a {nlp_solver_type} solver should fail")

    # setting the default value is fine
    solver.options_set('force_full_step', False)
    solve(solver, X0_MILD)
    assert solver.status == 0, f"got status {solver.status}"


if __name__ == '__main__':
    test_sqp_type('SQP', 'MERIT_BACKTRACKING')
    test_sqp_type('SQP', 'FUNNEL_L1PEN_LINESEARCH')
    test_sqp_type('SQP_WITH_FEASIBLE_QP', 'FUNNEL_L1PEN_LINESEARCH')
    test_not_supported('DDP', 'MERIT_BACKTRACKING')
    test_not_supported('SQP_RTI', 'MERIT_BACKTRACKING')
    print("\nall tests passed.")
