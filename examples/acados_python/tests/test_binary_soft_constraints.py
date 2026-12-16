#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Binary constraints with soft constraints and PARTIAL_CONDENSING_DAQP: after branch and bound,
# the slacks have to cover the violation of the soft constraints.

import numpy as np
import casadi as ca
from acados_template import AcadosOcp, AcadosOcpSolver, AcadosModel

N = 8
X0 = 1.0
UB = 0.5


def create_solver() -> AcadosOcpSolver:
    # x+ = x - 0.1 u, u in {0, 1}: x <= UB cannot hold at the first stages (soft constraint)
    model = AcadosModel()
    model.name = 'binary_soft'
    x, u = ca.SX.sym('x'), ca.SX.sym('u')
    model.x, model.u = x, u
    model.disc_dyn_expr = x - 0.1 * u

    ocp = AcadosOcp()
    ocp.model = model
    ocp.name = model.name
    ocp.solver_options.N_horizon = N
    ocp.solver_options.tf = 0.1 * N
    ocp.solver_options.integrator_type = 'DISCRETE'
    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_DAQP'
    ocp.solver_options.nlp_solver_type = 'SQP_RTI'
    ocp.solver_options.hessian_approx = 'GAUSS_NEWTON'

    ocp.cost.cost_type = ocp.cost.cost_type_e = 'LINEAR_LS'
    ocp.cost.Vx, ocp.cost.Vu = np.array([[1.0], [0.0]]), np.array([[0.0], [1.0]])
    ocp.cost.W, ocp.cost.yref = np.diag([1.0, 0.01]), np.zeros(2)
    ocp.cost.Vx_e, ocp.cost.W_e, ocp.cost.yref_e = np.eye(1), np.eye(1), np.zeros(1)

    ocp.constraints.x0 = np.array([X0])
    ocp.constraints.idxbu, ocp.constraints.lbu, ocp.constraints.ubu = np.array([0]), np.array([0.0]), np.array([1.0])
    ocp.constraints.idxbinu = np.array([0])
    ocp.constraints.idxbx, ocp.constraints.lbx, ocp.constraints.ubx = np.array([0]), np.array([-10.0]), np.array([UB])
    ocp.constraints.idxsbx = np.array([0])
    ocp.cost.zl = ocp.cost.zu = 100 * np.ones(1)
    ocp.cost.Zl = ocp.cost.Zu = 10 * np.ones(1)

    return AcadosOcpSolver(ocp, verbose=False)


def solve(solver: AcadosOcpSolver, binary_horizon: int):
    solver.options_set('qp_binary_horizon', binary_horizon)
    solver.reset()
    solver.solve_for_x0(np.array([X0]))
    assert solver.status == 0, f'binary horizon {binary_horizon}: status {solver.status}'
    return solver.get_cost(), solver.get_flat_iterate()


def test_binary_soft_constraints():
    solver = create_solver()

    cost_relaxed, it_relaxed = solve(solver, 0)
    cost, it = solve(solver, -1)

    # the relaxed solution is binary (u = 1): same solution, multipliers and cost
    assert np.allclose(it.x, it_relaxed.x), f'x {it.x} != {it_relaxed.x}'
    assert np.allclose(it.u, it_relaxed.u), f'u {it.u} != {it_relaxed.u}'
    assert np.allclose(it.pi, it_relaxed.pi), f'pi {it.pi} != {it_relaxed.pi}'
    assert abs(cost - cost_relaxed) <= 1e-6 * max(1, cost_relaxed), f'cost {cost} != relaxed {cost_relaxed}'

    # slacks: the violation of the soft constraint x <= UB
    for t in range(1, N):
        x = solver.get(t, 'x')[0]
        su = solver.get(t, 'su')[0]
        sl = solver.get(t, 'sl')[0]
        assert abs(su - max(0, x - UB)) <= 1e-8, f'stage {t}: su = {su}, x - UB = {x - UB}'
        assert abs(sl) <= 1e-8, f'stage {t}: sl = {sl}'
    print(f'cost {cost:.6f}, relaxed {cost_relaxed:.6f}')


if __name__ == '__main__':
    test_binary_soft_constraints()
