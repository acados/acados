#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.
from test_paths import add_example_paths

add_example_paths()

from pendulum_model import export_pendulum_ode_model
from acados_template.mpc_utils import detect_constraint_structure
import casadi as ca
import numpy as np
import pytest
from acados_template import ACADOS_INFTY, AcadosModel, AcadosOcp, AcadosOcpConstraints, AcadosOcpSolver


def solve_ocp(constr_to_test: str):
    # create ocp object to formulate the OCP
    ocp = AcadosOcp()

    # set model
    model = export_pendulum_ode_model()
    ocp.model = model

    Tf = 1.0
    nx = model.x.rows()
    nu = model.u.rows()
    N = 20

    # set prediction horizon
    ocp.solver_options.N_horizon = N
    ocp.solver_options.tf = Tf

    # cost matrices
    Q_mat = 2*np.diag([1e3, 1e3, 1e-2, 1e-2])
    R_mat = 2*np.diag([1e-2])

    # path cost
    ocp.cost.cost_type = 'NONLINEAR_LS'
    ocp.model.cost_y_expr = ca.vertcat(model.x, model.u)
    ocp.cost.yref = np.zeros((nx+nu,))
    ocp.cost.W = ca.diagcat(Q_mat, R_mat).full()

    # terminal cost
    ocp.cost.cost_type_e = 'NONLINEAR_LS'
    ocp.cost.yref_e = np.zeros((nx,))
    ocp.model.cost_y_expr_e = model.x
    ocp.cost.W_e = Q_mat

    # set constraints
    Fmax = 80
    if constr_to_test == "bounds":
        ocp.model.con_h_expr_0 = ocp.model.u
        ocp.model.con_h_expr = ocp.model.u
        ocp.constraints.lh = np.array([-Fmax])
        ocp.constraints.uh = np.array([+Fmax])
        ocp.constraints.lh_0 = np.array([-Fmax])
        ocp.constraints.uh_0 = np.array([+Fmax])
        detect_constraint_structure(ocp.model, ocp.constraints, "initial")
        detect_constraint_structure(ocp.model, ocp.constraints, "path")
    elif constr_to_test == "linear":
        ocp.model.con_h_expr_0 = ocp.model.u + \
            1e-9 * ca.DM(np.ones(4)).T @ ocp.model.x
        ocp.model.con_h_expr = ocp.model.u + \
            1e-9 * ca.DM(np.ones(4)).T @ ocp.model.x
        ocp.constraints.lh = np.array([-Fmax])
        ocp.constraints.uh = np.array([+Fmax])
        ocp.constraints.lh_0 = np.array([-Fmax])
        ocp.constraints.uh_0 = np.array([+Fmax])
        detect_constraint_structure(ocp.model, ocp.constraints, "initial")
        detect_constraint_structure(ocp.model, ocp.constraints, "path")
    elif constr_to_test == "ground_truth":
        ocp.constraints.lbu = np.array([-Fmax])
        ocp.constraints.ubu = np.array([+Fmax])
        ocp.constraints.idxbu = np.array([0])

    ocp.constraints.x0 = np.array([0.0, np.pi, 0.0, 0.0])

    # set options
    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_HPIPM'  # FULL_CONDENSING_QPOASES
    # PARTIAL_CONDENSING_HPIPM, FULL_CONDENSING_QPOASES, FULL_CONDENSING_HPIPM,
    # PARTIAL_CONDENSING_QPDUNES, PARTIAL_CONDENSING_OSQP, FULL_CONDENSING_DAQP
    ocp.solver_options.hessian_approx = 'GAUSS_NEWTON'  # 'GAUSS_NEWTON', 'EXACT'
    ocp.solver_options.integrator_type = 'IRK'
    # ocp.solver_options.print_level = 1
    ocp.solver_options.nlp_solver_type = 'SQP'  # SQP_RTI, SQP
    ocp.solver_options.globalization = 'MERIT_BACKTRACKING'  # turns on globalization

    ocp_solver = AcadosOcpSolver(ocp)

    simX = np.zeros((N+1, nx))
    simU = np.zeros((N, nu))

    status = ocp_solver.solve()
    # encapsulates: stat = ocp_solver.get_stats("statistics")
    ocp_solver.print_statistics()

    if status != 0:
        assert status == 0, f"acados returned status {status}."

    # get solution
    iterate = ocp_solver.get_iterate()
    simX[:] = iterate.x
    simU[:] = iterate.u

    return simX, simU


@pytest.mark.parametrize("constraint_type", ["bounds", "linear"])
def test_detected_constraint_structure_matches_bounds(constraint_type):
    sim_x_reference, sim_u_reference = solve_ocp("ground_truth")
    sim_x, sim_u = solve_ocp(constraint_type)

    np.testing.assert_allclose(sim_x, sim_x_reference, atol=1e-6, rtol=0)
    np.testing.assert_allclose(sim_u, sim_u_reference, atol=1e-6, rtol=0)


def test_detected_constraints_keep_offsets_and_signs():
    """
    The bounds of h are shifted by the constant part of the linear constraints, and swapped for negative coefficients.
    """
    x = ca.SX.sym("x", 3)
    u = ca.SX.sym("u", 2)
    model = AcadosModel()
    model.x, model.u = x, u
    model.con_h_expr = ca.vertcat(2*x[1] + 1, 3 - x[0], -4*u[1] - 2, x[0] - x[2] + u[0] + 5, 1 - x[2], x[0]**2 + 1)

    constraints = AcadosOcpConstraints()
    constraints.lh = np.array([-1, -2, -6, 1, -ACADOS_INFTY, 0])
    constraints.uh = np.array([5, 4, 10, 7, 8, 2])
    detect_constraint_structure(model, constraints, "path")

    np.testing.assert_array_equal(constraints.idxbx, [1, 0, 2])
    np.testing.assert_allclose(constraints.lbx, [-1, -1, -7])
    np.testing.assert_allclose(constraints.ubx, [2, 5, ACADOS_INFTY])
    np.testing.assert_array_equal(constraints.idxbu, [1])
    np.testing.assert_allclose(constraints.lbu, [-3])
    np.testing.assert_allclose(constraints.ubu, [1])
    np.testing.assert_allclose(constraints.C, [[1, 0, -1]])
    np.testing.assert_allclose(constraints.D, [[1, 0]])
    np.testing.assert_allclose(constraints.lg, [-4])
    np.testing.assert_allclose(constraints.ug, [2])
    assert model.con_h_expr.shape == (1, 1)
    np.testing.assert_allclose(constraints.lh, [0])
    np.testing.assert_allclose(constraints.uh, [2])
