#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import sys
sys.path.insert(0, '../getting_started')
from acados_template import AcadosOcp, AcadosOcpSolver, AcadosCasadiOcpSolver
from pendulum_model import export_pendulum_ode_model
import numpy as np
import casadi as ca

N_HORIZON = 20


def formulate_ocp(shared_slacks: bool, hessian_approx: str = 'GAUSS_NEWTON') -> AcadosOcp:
    """
    Pendulum on a cart with hard and soft constraints of all types.
    The bounds are chosen such that every type is violated on some stage.
    """
    ocp = AcadosOcp()
    model = export_pendulum_ode_model()
    model.name = f'pendulum_slack_{shared_slacks}_{hessian_approx}'.lower()
    # add dummy control
    model.u = ca.vertcat(model.u, ca.SX.sym('dummy_u'))
    ocp.model = model
    nx, nu = model.x.rows(), model.u.rows()
    p, theta, v, _ = ca.vertsplit(model.x)

    ocp.solver_options.N_horizon = N_HORIZON
    ocp.solver_options.tf = 1.0

    # cost
    Q_mat = 2*np.diag([1e3, 1e3, 1e-2, 1e-2])
    R_mat = 2*np.diag([1e-2, 1e-2])
    ocp.cost.cost_type = 'NONLINEAR_LS'
    ocp.model.cost_y_expr = ca.vertcat(model.x, model.u)
    ocp.cost.yref = np.zeros((nx+nu,))
    ocp.cost.W = ca.diagcat(Q_mat, R_mat).full()
    ocp.cost.cost_type_e = 'NONLINEAR_LS'
    ocp.cost.yref_e = np.zeros((nx,))
    ocp.model.cost_y_expr_e = model.x
    ocp.cost.W_e = Q_mat

    con = ocp.constraints
    con.x0 = np.array([0, np.pi, 0, 0])

    # bounds on u, soft on the force
    con.idxbu = np.array([1, 0])
    con.lbu = np.array([-1, -40.])
    con.ubu = np.array([1, 45.])
    # bounds on x, soft on v
    con.idxbx = np.array([3, 2])
    con.lbx = np.array([-20, -3.])
    con.ubx = np.array([20, 4.])
    # soft on v and p
    con.idxbx_e = np.array([2, 3, 0])
    con.lbx_e = np.array([3., -20, 0.2])
    con.ubx_e = np.array([4., 20, 1.])
    # linear constraints, soft on p
    con.C = np.array([[1, 0, 0.1, 0], [1., 0, 0, 0]])
    con.D = np.zeros((2, nu))
    con.lg = np.array([-5, -0.3])
    con.ug = np.array([5, 0.4])
    con.C_e = np.array([[0, 1., 0, 0]])
    con.lg_e = np.array([0.1])
    con.ug_e = np.array([1.])

    # nonlinear constraints
    model.con_h_expr_0 = ca.vertcat(model.u[0] + v, model.u[1])
    con.lh_0 = np.array([-60, -10])
    con.uh_0 = np.array([30, 10])
    model.con_h_expr = ca.vertcat(p**2 + theta, v * p)
    con.lh = np.array([-10, -0.5])
    con.uh = np.array([10, 0.5])
    if shared_slacks:
        model.con_h_expr_e = ca.vertcat(p + v, (p + 0.1)**2)
        con.lh_e = np.array([-10, -10])
        con.uh_e = np.array([20, 0.005])
    else:
        r = ca.SX.sym('r', 2)
        model.con_r_in_phi_e = r
        model.con_r_expr_e = ca.vertcat(p + 0.1, v)
        model.con_phi_expr_e = ca.vertcat(r[0]**2 + r[1]**2, r[0]**2)
        con.lphi_e = np.array([-10, -10])
        con.uphi_e = np.array([20, 0.005])

    if shared_slacks:
        # g and h share a slack
        con.idxs_rev_0 = np.array([-1, 0,   -1, -1, -1, -1,   -1, 1,   2, -1])
        con.idxs_rev = np.array([-1, 0,   -1, 1,   -1, 2,   -1, 2])
        con.idxs_rev_e = np.array([0, -1, 1,   -1,   -1, 1])
        ns_0, ns, ns_e = 3, 3, 2
        con.ls = np.array([0, 0.05, 0])
    else:
        con.idxsbu = np.array([1])
        con.idxsbx = np.array([1])
        con.idxsg = np.array([1])
        con.idxsh_0 = np.array([0])
        con.idxsh = np.array([1])
        con.idxsbx_e = np.array([0, 2])
        con.idxsg_e = np.array([0])
        con.idxsphi_e = np.array([1])
        ns_0, ns, ns_e = 3, 4, 4
        # nonzero lower bound on a slack
        con.lsbx = np.array([0.05])

    for suffix, n in [('_0', ns_0), ('', ns), ('_e', ns_e)]:
        setattr(ocp.cost, f'zl{suffix}', 1. + np.arange(n))
        setattr(ocp.cost, f'zu{suffix}', 2. + np.arange(n))
        setattr(ocp.cost, f'Zl{suffix}', 10. + np.arange(n))
        setattr(ocp.cost, f'Zu{suffix}', 20. + np.arange(n))

    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_HPIPM'
    ocp.solver_options.hessian_approx = hessian_approx
    ocp.solver_options.integrator_type = 'ERK'
    ocp.solver_options.nlp_solver_type = 'SQP'
    ocp.solver_options.nlp_solver_max_iter = 500
    ocp.solver_options.globalization = 'MERIT_BACKTRACKING'
    ocp.solver_options.qp_solver_iter_max = 200
    for tol in ['stat', 'eq', 'ineq', 'comp']:
        setattr(ocp.solver_options, f'nlp_solver_tol_{tol}', 1e-7)
        setattr(ocp.solver_options, f'qp_solver_tol_{tol}', 1e-9)
    return ocp


def compare(acados_solver: AcadosOcpSolver, casadi_solver: AcadosCasadiOcpSolver) -> np.ndarray:
    status = acados_solver.solve()
    if status != 0:
        raise Exception(f'acados returned status {status}.')
    result = acados_solver.get_iterate()
    casadi_solver.solve()
    if casadi_solver.status != 0:
        raise Exception(f'casadi returned status {casadi_solver.status}.')
    result_casadi = casadi_solver.get_iterate()
    for field in ['x', 'u', 'sl', 'su', 'pi', 'lam']:
        diff = np.max(np.abs(getattr(result.flatten(), field) - getattr(result_casadi.flatten(), field)))
        print(f"max difference in {field}: {diff:.2e}")
        if diff > 1e-3:
            raise Exception(f"Casadi solver result does not match acados solver result in {field}.")
    np.testing.assert_allclose(casadi_solver.get_cost(), acados_solver.get_cost(), rtol=1e-6)
    return result.flatten()


def main(shared_slacks: bool):
    ocp = formulate_ocp(shared_slacks)
    acados_solver = AcadosOcpSolver(ocp, verbose=False)
    opts = {'ipopt': {'tol': 1e-9, 'print_level': 0}}
    casadi_solver = AcadosCasadiOcpSolver(ocp, verbose=False, casadi_solver_opts=opts)

    result = compare(acados_solver, casadi_solver)
    # every slack should be used, otherwise the test is meaningless
    iterate = acados_solver.get_iterate()
    slack = [np.maximum(sl, su) for sl, su in zip(iterate.sl, iterate.su)]
    if np.min(np.max(slack[1:-1], axis=0)) < 1e-3 or np.min(slack[-1]) < 1e-3:
        raise Exception("Not every slack is used in this test problem.")

    # the multipliers can be set: SQP should stay at the solution
    casadi_sqp_solver = AcadosCasadiOcpSolver(ocp, solver="sqpmethod", verbose=False)
    casadi_sqp_solver.set_iterate(result)
    casadi_sqp_solver.solve()
    if casadi_sqp_solver.get_stats('nlp_iter') > 1:
        raise Exception(f"casadi SQP solver returned {casadi_sqp_solver.get_stats('nlp_iter')} iterations, expected at most 1.")

    # update hard and soft bounds
    for i in range(1, N_HORIZON):
        for field, value in [('lbu', [-0.5, -35.]), ('ubu', [0.5, 40.]), ('lbx', [-18., -2.5]), ('ubx', [18., 3.5]),
                             ('lg', [-4., -0.2]), ('ug', [4., 0.3]), ('lh', [-9., -0.4]), ('uh', [9., 0.4])]:
            for solver in [acados_solver, casadi_solver]:
                solver.constraints_set(i, field, np.array(value))
            np.testing.assert_allclose(casadi_solver.constraints_get(i, field).full().flatten(), value)
    compare(acados_solver, casadi_solver)

if __name__ == '__main__':
    main(shared_slacks=False)
    main(shared_slacks=True)
