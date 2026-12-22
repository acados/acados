# This test is an extension of the 'minimal_example_ocp_reuse_code.py' example.
#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

from test_paths import add_example_paths

add_example_paths()

import pytest

from acados_template import AcadosOcp, AcadosOcpSolver
from pendulum_model import export_pendulum_ode_model
import numpy as np
import casadi as ca
import scipy.linalg
from utils import plot_pendulum

COST_TYPE = ['NONLINEAR_LS', 'CONVEX_OVER_NONLINEAR']
PLOT = False
COST_DISCRETIZATIONS = ['EULER', 'INTEGRATOR']

TOL = 1e-10
N_HORIZON = 20


def formulate_ocp(cost_type, collocation_type):
    model = export_pendulum_ode_model()

    ocp = AcadosOcp()
    ocp.model = model
    ocp.name = cost_type

    nx = model.x.rows()
    nu = model.u.rows()
    ny = nx + nu

    Tf = 1.0
    ocp.solver_options.N_horizon = N_HORIZON

    Q = 2 * np.diag([1e3, 1e3, 1e-2, 1e-2, 0.1, 1e-3])
    R = 2 * np.diag([1e-2])
    cost_W = scipy.linalg.block_diag(Q, R)

    ocp.cost.cost_type = cost_type
    ocp.cost.cost_type_e = cost_type

    ny = nx + nu + 2
    ny_e = nx + 2
    ocp.model.cost_y_expr = ca.vertcat(model.x, model.x[-1]**2, model.x[-1]*model.u, model.u)
    ocp.model.cost_y_expr_e = ca.vertcat(model.x, model.x[-1]**2, model.x[-1])
    ocp.cost.yref = np.zeros((ny, ))
    ocp.cost.yref_e = np.zeros((ny_e, ))

    ocp.solver_options.collocation_type = collocation_type
    ocp.solver_options.integrator_type = 'IRK'

    # augment with cost state
    cost_state = ca.SX.sym('cost_state')
    cost_state_dot = ca.SX.sym('cost_state_dot')
    res = ocp.model.cost_y_expr - ocp.cost.yref
    cost = 0.5*res.T @ cost_W @ res

    if cost_type == "NONLINEAR_LS":
        ocp.cost.W = cost_W
        ocp.cost.W_e = Q

    elif cost_type == 'CONVEX_OVER_NONLINEAR':
        r = ca.SX.sym('r', ny)
        r_e = ca.SX.sym('r_e', ny_e)

        ocp.model.cost_psi_expr = 0.5 * (r.T @ cost_W @ r)
        ocp.model.cost_psi_expr_e = 0.5 * (r_e.T @ Q @ r_e)

        ocp.model.cost_r_in_psi_expr = r
        ocp.model.cost_r_in_psi_expr_e = r_e
    elif cost_type == 'EXTERNAL':
        ocp.cost.W = cost_W
        ocp.cost.W_e = Q
        ocp.cost.cost_type = 'NONLINEAR_LS'
        ocp.cost.cost_type_e = 'NONLINEAR_LS'
        ocp.translate_intermediate_cost_term_to_external()
        ocp.translate_terminal_cost_term_to_external()
        # NOTE external cost only works in combination with ERK
        ocp.solver_options.integrator_type = 'ERK'
    else:
        raise Exception(f"cost_type {cost_type} not supported")

    ocp.model.f_expl_expr = ca.vertcat(ocp.model.f_expl_expr, cost)
    ocp.model.x = ca.vertcat(ocp.model.x, cost_state)
    ocp.model.xdot = ca.vertcat(ocp.model.xdot, cost_state_dot)
    ocp.model.f_impl_expr = ocp.model.f_expl_expr - ocp.model.xdot

    # set constraints
    Fmax = 80
    ocp.constraints.lbu = np.array([-Fmax])
    ocp.constraints.ubu = np.array([+Fmax])
    ocp.constraints.idxbu = np.array([0])
    ocp.constraints.x0 = np.array([0.0, np.pi, 0.0, 0.0, 0.0])

    return ocp, Tf, Fmax, nx, Q, cost_W


def set_options(ocp, cost_discretization, num_stages, collocation_type, cost_type):
    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_HPIPM'  # FULL_CONDENSING_QPOASES
    if cost_type == 'EXTERNAL':
        ocp.solver_options.hessian_approx = 'EXACT'
        ocp.solver_options.exact_hess_constr = False
        ocp.solver_options.exact_hess_dyn = False
    else:
        ocp.solver_options.hessian_approx = 'GAUSS_NEWTON'
    ocp.solver_options.collocation_type = collocation_type
    ocp.solver_options.integrator_type = 'IRK'
    ocp.solver_options.sim_method_num_stages = num_stages
    ocp.solver_options.sim_method_num_steps = 1
    ocp.solver_options.nlp_solver_type = 'SQP'  # SQP_RTI, SQP
    ocp.solver_options.cost_discretization = cost_discretization
    ocp.solver_options.nlp_solver_max_iter = 100
    ocp.solver_options.tf = 1.0


def solve_ocp(cost_discretization, cost_type, num_stages, collocation_type):
    ocp, Tf, Fmax, nx, Q, cost_W = formulate_ocp(cost_type, collocation_type)
    set_options(ocp, cost_discretization, num_stages, collocation_type, cost_type)
    ocp_solver = AcadosOcpSolver(ocp)

    # test setting HPIPM options
    ocp_solver.options_set('qp_tol_ineq', 1e-8)
    ocp_solver.options_set('qp_tau_min', 1e-10)
    ocp_solver.options_set('qp_mu0', 1e0)

    print(80*'-')
    print(f'solve OCP with {cost_type} {cost_discretization} N_HORIZON = {N_HORIZON} and Tf = {Tf} s:')
    status = ocp_solver.solve()

    ocp_solver.print_statistics()

    assert status == 0, f"acados returned status {status}."

    iterate = ocp_solver.get_iterate()
    simX = np.array(iterate.x)
    simU = np.array(iterate.u)

    # compare cost and value of cost state
    cost_solver = ocp_solver.get_cost()

    xN = simX[N_HORIZON, :nx]

    resN = ca.vertcat(xN, xN[-1]**2, xN[-1]).full()
    terminal_cost = 0.5* resN.T @ Q @ resN
    cost_state = simX[-1, -1] + terminal_cost

    abs_diff = np.abs(cost_solver - cost_state).item()

    print(f"\nComparing solver cost and cost state for {cost_type=}, {num_stages=}:\n  {abs_diff=:.3e}")
    if abs_diff < TOL:
        print('  SUCCESS!\n')
    else:
        pytest.fail(f"ERROR for {cost_type=}, {num_stages=}:\n{abs_diff=:.3e}")

    if PLOT:
        plot_pendulum(np.linspace(0, Tf, N_HORIZON + 1), Fmax, simU, simX[:, :-1], latexify=False, plt_show=True, X_true_label=f'original: N_HORIZON={N_HORIZON}, Tf={Tf}')

    return iterate


@pytest.mark.parametrize("cost_type", COST_TYPE)
def test_cost_discretizations_match(cost_type):
    reference_iterate = solve_ocp(
        "EULER",
        cost_type,
        num_stages=1,
        collocation_type="EXPLICIT_RUNGE_KUTTA",
    )
    iterate = solve_ocp(
        "INTEGRATOR",
        cost_type,
        num_stages=1,
        collocation_type="EXPLICIT_RUNGE_KUTTA",
    )
    assert reference_iterate.allclose(iterate, atol=1e-10, rtol=0.0), (
        f"comparing {cost_type=} failed with mismatching iterates"
    )


@pytest.mark.parametrize("cost_type", COST_TYPE)
def test_integrated_cost_with_gauss_legendre(cost_type):
    solve_ocp(
        "INTEGRATOR",
        cost_type,
        num_stages=3,
        collocation_type="GAUSS_LEGENDRE",
    )


def test_external_cost_integration_with_irk_rejected():
    with pytest.raises(ValueError, match="cost_discretization == INTEGRATOR with IRK only works with"):
        solve_ocp(
            "INTEGRATOR",
            "EXTERNAL",
            num_stages=3,
            collocation_type="GAUSS_LEGENDRE",
        )


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
