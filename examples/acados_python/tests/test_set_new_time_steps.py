#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import casadi as ca
import numpy as np
import pytest

from acados_template import AcadosModel, AcadosOcp, AcadosOcpSolver

N = 10
DT = 0.1
X0 = np.array([1.0, 0.5])


@pytest.fixture(scope="module")
def solver() -> AcadosOcpSolver:
    """Double integrator with parameters in the dynamics and the cost."""
    x = ca.SX.sym('x', 2)
    u = ca.SX.sym('u')
    p = ca.SX.sym('p', 4)

    model = AcadosModel()
    model.name = 'set_new_time_steps'
    model.x = x
    model.u = u
    model.p = p
    model.f_expl_expr = ca.vertcat(x[1], u + p[0])
    model.cost_expr_ext_cost = ca.sumsqr(x - p[1:3]) + p[3] * u + 0.1 * u**2
    model.cost_expr_ext_cost_e = 10 * ca.sumsqr(x)

    ocp = AcadosOcp()
    ocp.model = model
    ocp.cost.cost_type = 'EXTERNAL'
    ocp.cost.cost_type_e = 'EXTERNAL'
    ocp.constraints.x0 = X0
    ocp.parameter_values = np.zeros(4)
    ocp.solver_options.N_horizon = N
    ocp.solver_options.tf = N * DT
    ocp.solver_options.qp_solver_cond_N = 5
    ocp.solver_options.integrator_type = 'ERK'
    ocp.solver_options.nlp_solver_type = 'SQP'
    ocp.solver_options.hessian_approx = 'EXACT'
    return AcadosOcpSolver(ocp, verbose=False)


def solve(solver: AcadosOcpSolver) -> np.ndarray:
    solver.solve_for_x0(X0)
    return solver.get_flat('x')


def solve_reference(solver: AcadosOcpSolver, time_steps: list) -> np.ndarray:
    """Solution for the given time steps; afterwards, the solver has different time steps."""
    solver.set_new_time_steps(np.array(time_steps, dtype=np.float64))
    x = solve(solver)
    solver.set_new_time_steps(np.full(len(time_steps), DT))
    assert not np.allclose(solve(solver), x)
    return x


@pytest.mark.parametrize('dtype', [np.int64, np.float32])
def test_dtype_of_time_steps(solver, dtype):
    x_ref = solve_reference(solver, [1, 2] * (N // 2))
    solver.set_new_time_steps(np.array([1, 2] * (N // 2), dtype=dtype))
    np.testing.assert_allclose(solve(solver), x_ref, atol=1e-6)


def test_time_steps_from_column(solver):
    x_ref = solve_reference(solver, [0.2] * N)
    table = np.tile([0.2, 0.05, 0.03], (N, 1))
    solver.set_new_time_steps(table[:, 0])
    np.testing.assert_allclose(solve(solver), x_ref, atol=1e-6)


def test_time_steps_changed_in_place(solver):
    x_ref = solve_reference(solver, [0.2] * N)
    time_steps = np.full(N, 0.3)
    solver.set_new_time_steps(time_steps)
    time_steps[:] = 0.2
    solver.set_new_time_steps(time_steps)
    np.testing.assert_allclose(solve(solver), x_ref, atol=1e-6)


def test_set_params_sparse_from_column(solver):
    table = np.arange(12.0).reshape(4, 3)
    solver.set_params_sparse(0, np.arange(4), table[:, 1])
    p = solver.get(0, 'p')
    solver.set_params_sparse(0, np.arange(4), np.zeros(4))
    np.testing.assert_array_equal(p, table[:, 1])


@pytest.mark.parametrize('N_new', [7, 20])
def test_cost_per_stage_with_new_horizon(solver, N_new):
    solver.set_new_time_steps(np.full(N_new, DT))
    solve(solver)
    cost_per_stage = solver.get_cost(per_stage=True)
    cost = solver.get_cost()
    solver.set_new_time_steps(np.full(N, DT))
    assert cost_per_stage.shape == (N_new + 1,)
    np.testing.assert_allclose(np.sum(cost_per_stage), cost)
