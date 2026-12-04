#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Tests of the simplex feasibility detection of FULL_CONDENSING_HPIPM (with_simplex_feas_detect = 1).

import numpy as np
from acados_template import AcadosOcpQp, AcadosOcpQpOptions, AcadosOcpQpSolver

ACADOS_SUCCESS = 0
ACADOS_MAXITER = 2
ACADOS_INFEASIBLE = 9
ACADOS_INFEASIBILITY_DETECTION_FAILED = 10

N_HORIZON = 5
U_MAX = 1.0


def max_reachable_position(N: int) -> float:
    # double integrator starting at rest with |u| <= U_MAX
    p, v = 0.0, 0.0
    for _ in range(N):
        p, v = p + v + 0.5 * U_MAX, v + U_MAX
    return p


def create_double_integrator_qp(p_terminal_min: float, N: int = N_HORIZON) -> AcadosOcpQp:
    """
    Double integrator with x = (position, velocity), starting at rest, |u| <= U_MAX
    and terminal constraint position >= p_terminal_min.
    The QP is infeasible if p_terminal_min > max_reachable_position(N).
    """
    qp = AcadosOcpQp(N=N)
    A = np.array([[1.0, 1.0], [0.0, 1.0]])
    B = np.array([[0.5], [1.0]])
    for k in range(N):
        qp.set('A', k, A)
        qp.set('B', k, B)
        qp.set('b', k, np.zeros(2))
        qp.set('Q', k, 1e-2 * np.eye(2))
        qp.set('R', k, np.eye(1))
        qp.set('S', k, np.zeros((1, 2)))
        qp.set('q', k, np.zeros(2))
        qp.set('r', k, np.zeros(1))
        if k == 0:
            # u, then x0 = 0
            qp.set('idxb', k, np.array([0, 1, 2]))
            qp.set('lbx', k, np.zeros(2))
            qp.set('ubx', k, np.zeros(2))
        else:
            qp.set('idxb', k, np.array([0]))
            qp.set('lbx', k, np.zeros(0))
            qp.set('ubx', k, np.zeros(0))
        qp.set('lbu', k, -U_MAX * np.ones(1))
        qp.set('ubu', k, U_MAX * np.ones(1))
    qp.set('Q', N, 1e-2 * np.eye(2))
    qp.set('q', N, np.zeros(2))
    qp.set('idxb', N, np.array([0]))
    qp.set('lbx', N, np.array([p_terminal_min]))
    qp.set('ubx', N, np.array([1e3]))

    for k in range(N + 1):
        nbu = len(qp.lbu[k]) if k < N else 0
        nbx = len(qp.lbx[k])
        qp.set('lbu_mask', k, np.ones(nbu))
        qp.set('ubu_mask', k, np.ones(nbu))
        qp.set('lbx_mask', k, np.ones(nbx))
        qp.set('ubx_mask', k, np.ones(nbx))
        qp.set('idxs_rev', k, -np.ones(nbu + nbx))
    return qp


def create_solver(qp: AcadosOcpQp, qp_solver: str = 'FULL_CONDENSING_HPIPM', with_simplex_feas_detect: int = 0,
                  simplex_max_iter: int = 2000) -> AcadosOcpQpSolver:
    opts = AcadosOcpQpOptions()
    opts.qp_solver = qp_solver
    opts.iter_max = 100
    if qp_solver == 'FULL_CONDENSING_HPIPM':
        opts.with_simplex_feas_detect = with_simplex_feas_detect
        opts.simplex_max_iter = simplex_max_iter
    return AcadosOcpQpSolver(qp, opts=opts)


def test_infeasible_qp():
    qp = create_double_integrator_qp(p_terminal_min=max_reachable_position(N_HORIZON) + 1.0)

    solver = create_solver(qp)
    status = solver.solve()
    print(f"infeasible QP, FULL_CONDENSING_HPIPM: status {status}")
    assert status != ACADOS_SUCCESS, "infeasible QP solved successfully without feasibility detection"

    solver = create_solver(qp, with_simplex_feas_detect=1)
    status = solver.solve()
    simplex_status = solver.get_stats('simplex_status')
    print(f"infeasible QP, FULL_CONDENSING_HPIPM with simplex: status {status}, "
          f"simplex_status {simplex_status}, simplex_iter {solver.get_stats('simplex_iter')}")
    assert status == ACADOS_INFEASIBLE, f"expected ACADOS_INFEASIBLE, got status {status}"
    assert simplex_status == ACADOS_INFEASIBLE
    # the IPM is not called
    assert solver.get_stats('iter') == 0


def test_feasible_qp():
    # tight but feasible terminal constraint
    qp = create_double_integrator_qp(p_terminal_min=max_reachable_position(N_HORIZON) - 0.5)

    solver_ref = create_solver(qp)
    status_ref = solver_ref.solve()
    assert status_ref == ACADOS_SUCCESS, f"reference solver returned status {status_ref}"
    sol_ref = solver_ref.get_iterate()

    solver = create_solver(qp, with_simplex_feas_detect=1)
    status = solver.solve()
    print(f"feasible QP, FULL_CONDENSING_HPIPM with simplex: status {status}, "
          f"simplex_status {solver.get_stats('simplex_status')}, simplex_iter {solver.get_stats('simplex_iter')}")
    assert status == ACADOS_SUCCESS, f"expected ACADOS_SUCCESS, got status {status}"
    assert solver.get_stats('simplex_status') == ACADOS_SUCCESS
    assert solver.get_stats('iter') == solver_ref.get_stats('iter')

    # the feasibility stage does not change the IPM solution
    sol = solver.get_iterate()
    for stage in range(N_HORIZON + 1):
        for field in ['x', 'u', 'lam']:
            np.testing.assert_allclose(getattr(sol, field)[stage], getattr(sol_ref, field)[stage], atol=1e-10,
                                       err_msg=f"{field} mismatch at stage {stage}")


def test_simplex_iteration_limit():
    # the feasibility LP stops before it can prove feasibility
    qp = create_double_integrator_qp(p_terminal_min=max_reachable_position(N_HORIZON) - 0.5)
    solver = create_solver(qp, with_simplex_feas_detect=1)
    status = solver.solve()
    simplex_iter = solver.get_stats('simplex_iter')
    assert status == ACADOS_SUCCESS and simplex_iter > 0, \
        f"test requires a feasible QP with simplex iterations, got status {status}, simplex_iter {simplex_iter}"

    simplex_max_iter = simplex_iter - 1
    solver = create_solver(qp, with_simplex_feas_detect=1, simplex_max_iter=simplex_max_iter)
    status = solver.solve()
    simplex_status = solver.get_stats('simplex_status')
    print(f"feasible QP, simplex_max_iter = {simplex_max_iter}: status {status}, simplex_status {simplex_status}")
    assert status == ACADOS_INFEASIBILITY_DETECTION_FAILED, \
        f"expected ACADOS_INFEASIBILITY_DETECTION_FAILED, got status {status}"
    assert simplex_status == ACADOS_MAXITER, f"expected simplex_status ACADOS_MAXITER, got {simplex_status}"
    assert solver.get_stats('iter') == 0


def test_simplex_stats():
    qp = create_double_integrator_qp(p_terminal_min=max_reachable_position(N_HORIZON) + 1.0)
    solver = create_solver(qp, with_simplex_feas_detect=1)
    solver.solve()
    simplex_time = solver.get_stats('simplex_time')
    simplex_setup_time = solver.get_stats('simplex_setup_time')
    assert solver.get_stats('simplex_iter') >= 0
    assert 0.0 <= simplex_setup_time <= simplex_time

    # simplex statistics are only available for FULL_CONDENSING_HPIPM
    solver = create_solver(qp, qp_solver='PARTIAL_CONDENSING_HPIPM')
    solver.solve()
    try:
        solver.get_stats('simplex_status')
    except ValueError:
        pass
    else:
        raise AssertionError("get_stats('simplex_status') should raise a ValueError for PARTIAL_CONDENSING_HPIPM")


if __name__ == "__main__":
    test_infeasible_qp()
    test_feasible_qp()
    test_simplex_iteration_limit()
    test_simplex_stats()
