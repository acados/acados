#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.


from acados_template import AcadosOcp, AcadosOcpSolver, AcadosModel

import casadi as ca
import numpy as np
from test_paths import add_example_paths

add_example_paths()

import pytest


def create_linear_model() -> AcadosModel:
    model = AcadosModel()
    nx = 4
    model.x = ca.SX.sym('x', nx)
    model.u = ca.SX.sym('u', 4)
    model.name = 'linear_model'
    A_mat = np.eye(nx)
    A_mat += 0.1 * np.random.rand(nx, nx)
    model.disc_dyn_expr = A_mat @ model.x + 0.5 * model.u
    return model

@pytest.mark.parametrize("regularize_method", [
    "NO_REGULARIZE",
    "MIRROR",
    "CONVEXIFY",
    "PROJECT",
])
def test_regularization(regularize_method):
    run_regularization(regularize_method)


def test_convexify_reg_epsilon():
    # CONVEXIFY projects the Hessian blocks that need regularization with reg_epsilon
    np.random.seed(0)
    hess_default = run_regularization("CONVEXIFY", reg_epsilon=1e-4)
    np.random.seed(0)
    hess_large = run_regularization("CONVEXIFY", reg_epsilon=1e-1)
    assert np.max(np.abs(hess_large - hess_default)) > 1e-6, \
        "the regularized Hessian of CONVEXIFY does not depend on reg_epsilon"


def run_regularization(regularize_method: str, reg_epsilon: float | None = None) -> np.ndarray:
    ocp = AcadosOcp()

    # set model
    model = create_linear_model()
    ocp.model = model

    Tf = 1.0
    nx = model.x.rows()

    ocp.solver_options.N_horizon = 1

    # set cost
    Q_mat = np.array([[8.332636379960917, -0.2025707437550449, 65.20466910278751, 0],
                      [-0.2025707437550449, 2.096166574366247e-05, -0.01903101665209866, 0],
                      [65.20466910278751, -0.01903101665209866, 22.29791833831988, 0],
                      [0, 0, 0, 2e-5],])
    # Q_mat = np.eye(nx)
    Q_mat_e = np.eye(nx) # Q_mat
    R_mat = Q_mat

    x = model.x
    u = model.u

    ocp.cost.cost_type = 'EXTERNAL'
    ocp.cost.cost_type_e = 'EXTERNAL'

    ocp.model.cost_expr_ext_cost = .5*x.T @ Q_mat @ x + .5*u.T @ R_mat @ u
    ocp.model.cost_expr_ext_cost_e = .5*x.T @ Q_mat_e @ x

    # set constraints
    Fmax = 80
    ocp.constraints.lbu = np.array([-Fmax])
    ocp.constraints.ubu = np.array([+Fmax])
    ocp.constraints.idxbu = np.array([0])

    ocp.constraints.x0 = np.ones((nx,))

    # options
    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_HPIPM'
    ocp.solver_options.hessian_approx = 'GAUSS_NEWTON'
    ocp.solver_options.regularize_method = regularize_method
    if reg_epsilon is not None:
        ocp.solver_options.reg_epsilon = reg_epsilon
        # a separate solver library for each reg_epsilon
        ocp.model.name = f'linear_model_reg_eps_{reg_epsilon:.0e}'.replace('-', 'm')
        ocp.code_gen_options.code_export_directory = f'c_generated_code_{ocp.model.name}'
        ocp.code_gen_options.json_file = f'{ocp.model.name}.json'
    ocp.solver_options.integrator_type = 'DISCRETE'
    ocp.solver_options.nlp_solver_type = 'SQP'
    ocp.solver_options.nlp_solver_max_iter = 1000
    ocp.solver_options.globalization_full_step_dual = 0
    ocp.solver_options.qp_solver_iter_max = 2000
    ocp.solver_options.tol = 1e-4
    ocp.solver_options.qp_tol = 1e-6

    ocp.solver_options.tf = Tf

    # create solver
    ocp_solver = AcadosOcpSolver(ocp, verbose=False)
    _ = ocp_solver.solve()

    ocp_solver.print_statistics()

    # get solution
    sol = ocp_solver.get_iterate()

    Q_0_mat = ocp_solver.get_from_qp_in(0, "Q")
    hess_block = ocp_solver.get_hessian_block(0)

    # check symmetry
    np.testing.assert_allclose(hess_block, hess_block.T)

    # printing
    print(f"Solver with {regularize_method} returned \n{sol}")
    print(f"regularized Hessian is {hess_block}\n")

    # check eigenvalues
    if regularize_method == 'NO_REGULARIZE':
        print(np.max(np.abs(Q_0_mat - Q_mat)))
        print(f"Q_0_mat = {Q_0_mat}")
        print(f"Q_mat = {Q_mat}")
        np.testing.assert_allclose(Q_0_mat, Q_mat)
    else:
        eigvals = np.linalg.eigvals(hess_block)
        assert np.min(eigvals) > 0
        print(f"eigenvalues after regularization {eigvals}\n")

    # clear solver
    ocp_solver = None
    return hess_block
