#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Convex-over-nonlinear constraints (constraint type BGP) with hessian_approx = 'EXACT':
# the BGP module does not evaluate the exact constraint Hessian, so exact_hess_constr = 0 is needed,
# see the problem formulation, https://github.com/acados/acados/issues/1140

import numpy as np
import casadi as ca
import pytest

from acados_template import AcadosOcp, AcadosOcpSolver, AcadosModel

N_HORIZON = 10
PHI_MAX = 0.5


def create_ocp(name: str, constraint_type: str, exact_hess_constr: int) -> AcadosOcp:
    ocp = AcadosOcp()

    model = AcadosModel()
    model.name = name
    x = ca.SX.sym('x', 2)
    u = ca.SX.sym('u', 1)
    model.x = x
    model.u = u
    model.disc_dyn_expr = ca.vertcat(x[0] + 0.1 * x[1], x[1] + 0.1 * u)
    ocp.model = model

    # the constraint x[0]**2 + u**2 <= PHI_MAX is active at the solution
    con_r_expr = ca.vertcat(x[0], u)
    if constraint_type == 'BGP':
        r = ca.SX.sym('r', 2)
        model.con_r_in_phi = r
        model.con_phi_expr = ca.sumsqr(r)
        model.con_r_expr = con_r_expr
        ocp.constraints.lphi = np.array([-1e3])
        ocp.constraints.uphi = np.array([PHI_MAX])
    else:
        model.con_h_expr = ca.sumsqr(con_r_expr)
        ocp.constraints.lh = np.array([-1e3])
        ocp.constraints.uh = np.array([PHI_MAX])

    ocp.cost.cost_type = 'EXTERNAL'
    ocp.cost.cost_type_e = 'EXTERNAL'
    model.cost_expr_ext_cost = ca.sumsqr(x - 1.0) + 1e-1 * ca.sumsqr(u)
    model.cost_expr_ext_cost_e = ca.sumsqr(x - 1.0)

    ocp.constraints.x0 = np.zeros(2)

    ocp.solver_options.N_horizon = N_HORIZON
    ocp.solver_options.tf = 1.0
    ocp.solver_options.integrator_type = 'DISCRETE'
    ocp.solver_options.hessian_approx = 'EXACT'
    ocp.solver_options.exact_hess_constr = exact_hess_constr
    ocp.solver_options.nlp_solver_type = 'SQP'
    ocp.solver_options.nlp_solver_max_iter = 100
    ocp.solver_options.tol = 1e-8
    return ocp


def test_bgp_exact_hess_constr_raises():
    ocp = create_ocp('bgp_exact_hess_constr', 'BGP', exact_hess_constr=1)
    with pytest.raises(ValueError, match='exact_hess_constr'):
        AcadosOcpSolver(ocp, verbose=False)


def test_bgp_exact_hessian_matches_bgh():
    solutions = {}
    for constraint_type, exact_hess_constr in [('BGP', 0), ('BGH', 1)]:
        ocp = create_ocp(f'bgp_exact_hess_{constraint_type.lower()}', constraint_type, exact_hess_constr)
        solver = AcadosOcpSolver(ocp, verbose=False)
        status = solver.solve()
        assert status == 0, f'{constraint_type}: acados returned status {status}'
        assert ocp.constraints.constr_type == constraint_type
        solutions[constraint_type] = solver.get_flat_iterate()
        # path constraints act on the intermediate nodes 1, ..., N-1
        phi = np.array([solver.get(i, 'x')[0]**2 + solver.get(i, 'u')[0]**2 for i in range(1, N_HORIZON)])
        assert np.max(phi) <= PHI_MAX + 1e-6, f'{constraint_type}: constraint violated'
        assert np.max(phi) >= PHI_MAX - 1e-6, f'{constraint_type}: constraint is expected to be active'

    # r is linear in x and u, so the BGP Hessian approximation equals the exact Hessian of h
    assert solutions['BGP'].allclose(solutions['BGH']), 'BGP and BGH solutions differ'


if __name__ == '__main__':
    test_bgp_exact_hess_constr_raises()
    test_bgp_exact_hessian_matches_bgh()
