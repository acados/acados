#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Test option force_full_step:
# - if True, the step size is 1.0 in all iterations, independent of the globalization
# - if turned off again, the solver behaves exactly like a solver for which the option was never turned on.
# - not supported for DDP

import numpy as np
from acados_template import AcadosOcp, AcadosOcpSolver
from test_reset_internal_memory import create_ocp, N, X0_NOMINAL, X0_OTHER

X0_MILD = np.array([0.1, 0.2, 0.0, 0.0])


def create_solver(nlp_solver_type: str, globalization: str, name: str, force_full_step: bool = False,
                  fixed_step_length: float = 1.0, with_anderson_acceleration: bool = False) -> AcadosOcpSolver:
    ocp: AcadosOcp = create_ocp(nlp_solver_type, globalization, with_adaptive_lm=False, timeout_heuristic=None)
    ocp.model.name = f'{ocp.model.name}_{name}'
    ocp.code_gen_options.code_export_directory = f'c_generated_code_{name}'
    ocp.code_gen_options.json_file = f'{name}.json'
    ocp.solver_options.force_full_step = force_full_step
    ocp.solver_options.globalization_fixed_step_length = fixed_step_length
    ocp.solver_options.with_anderson_acceleration = with_anderson_acceleration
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


def test_ddp_not_supported():
    print("\ntesting that force_full_step is rejected for DDP")
    # at solver creation
    try:
        create_solver('DDP', 'MERIT_BACKTRACKING', 'ffs_ddp', force_full_step=True)
    except NotImplementedError as e:
        print(f"got expected error: {e}")
    else:
        raise AssertionError("creating a DDP solver with force_full_step=True should fail")

    # at runtime
    solver = create_solver('DDP', 'MERIT_BACKTRACKING', 'ffs_ddp')
    try:
        solver.options_set('force_full_step', True)
    except NotImplementedError as e:
        print(f"got expected error: {e}")
    else:
        raise AssertionError("setting force_full_step=True for a DDP solver should fail")

    # setting the default value is fine
    solver.options_set('force_full_step', False)
    solve(solver, X0_MILD)
    assert solver.status == 0, f"got status {solver.status}"


def test_rti(globalization: str, fixed_step_length: float = 1.0, with_anderson_acceleration: bool = False):
    """
    For SQP_RTI, merit function weights and Anderson acceleration memory are carried over between solver calls.
    """
    print(f"\ntesting force_full_step for SQP_RTI, {globalization}, step length {fixed_step_length}, Anderson {with_anderson_acceleration}")
    key = f'ffs_rti_{globalization}_{int(with_anderson_acceleration)}'.lower()
    kwargs = dict(fixed_step_length=fixed_step_length, with_anderson_acceleration=with_anderson_acceleration)
    solver = create_solver('SQP_RTI', globalization, key, **kwargs)
    # fresh solver: option turned on at creation, never performed any step with globalization
    fresh_solver = create_solver('SQP_RTI', globalization, key + '_fresh', force_full_step=True, **kwargs)
    ref_solver = create_solver('SQP_RTI', 'FIXED_STEP', key + '_ref')

    # fill globalization and Anderson acceleration memory
    solve(solver, X0_OTHER)

    # forced full step
    # NOTE: use a different x0 than below, as Anderson acceleration is not defined (0/0) for two identical subsequent QP steps.
    solver.options_set('force_full_step', True)
    iterate_full = solve(solver, X0_MILD)
    assert_equal_iterates(iterate_full, solve(ref_solver, X0_MILD), "force_full_step differs from FIXED_STEP with step length 1.0")
    assert_equal_iterates(iterate_full, solve(fresh_solver, X0_MILD), "force_full_step depends on previous solver calls")

    # turn off: Anderson acceleration has to be independent of everything before the forced step
    # NOTE: merit function weights are not modified by forced full steps and thus still depend on previous solver calls.
    compare_with_fresh_solver = globalization == 'FIXED_STEP'
    solver.options_set('force_full_step', False)
    fresh_solver.options_set('force_full_step', False)
    differs_from_full_step = False
    # NOTE: start with a cold started problem, for which the line search reduces the step size.
    for i in range(5):
        if i == 0:
            iterate, iterate_fresh, iterate_ref = [solve(s, X0_NOMINAL) for s in (solver, fresh_solver, ref_solver)]
        else:
            for s in (solver, fresh_solver, ref_solver):
                s.solve()
            iterate, iterate_fresh, iterate_ref = [s.get_iterate() for s in (solver, fresh_solver, ref_solver)]
        if compare_with_fresh_solver:
            assert_equal_iterates(iterate, iterate_fresh, f"iterates differ in step {i} after turning off force_full_step")
        differs_from_full_step |= not iterate.allclose(iterate_ref)
    assert differs_from_full_step, "globalization should be active again after turning off force_full_step"


if __name__ == '__main__':
    test_sqp_type('SQP', 'MERIT_BACKTRACKING')
    test_sqp_type('SQP', 'FUNNEL_L1PEN_LINESEARCH')
    test_sqp_type('SQP_WITH_FEASIBLE_QP', 'FUNNEL_L1PEN_LINESEARCH')
    test_ddp_not_supported()
    test_rti('MERIT_BACKTRACKING')
    test_rti('FIXED_STEP', fixed_step_length=0.5)
    test_rti('FIXED_STEP', with_anderson_acceleration=True)
    print("\nall tests passed.")
