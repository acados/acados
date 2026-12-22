#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

from test_paths import add_example_paths

add_example_paths()

from acados_template import AcadosOcp, AcadosOcpSolver
from pendulum_model import export_pendulum_ode_model
import argparse
import numpy as np
import pytest
import scipy.linalg


def solve_ocp(qp_solver):
    print(f"Solving with {qp_solver}")
    ocp = AcadosOcp()

    # set model
    model = export_pendulum_ode_model()
    ocp.model = model

    Tf = 1.0
    nx = model.x.rows()
    nu = model.u.rows()
    ny = nx + nu
    ny_e = nx
    N = 20

    # set dimensions
    ocp.solver_options.N_horizon = N

    # set cost
    Q = 2*np.diag([1e3, 1e3, 1e-2, 1e-2])
    R = 2*np.diag([1e-2])

    ocp.cost.W_e = Q
    ocp.cost.W = scipy.linalg.block_diag(Q, R)

    ocp.cost.cost_type = 'LINEAR_LS'
    ocp.cost.cost_type_e = 'LINEAR_LS'

    ocp.cost.Vx = np.zeros((ny, nx))
    ocp.cost.Vx[:nx,:nx] = np.eye(nx)

    Vu = np.zeros((ny, nu))
    Vu[4,0] = 1.0
    ocp.cost.Vu = Vu

    ocp.cost.Vx_e = np.eye(nx)

    ocp.cost.yref  = np.zeros((ny, ))
    ocp.cost.yref_e = np.zeros((ny_e, ))

    # set constraints
    Fmax = 80
    ocp.constraints.lbu = np.array([-Fmax])
    ocp.constraints.ubu = np.array([+Fmax])
    ocp.constraints.idxbu = np.array([0])

    ocp.constraints.x0 = np.array([0.0, np.pi, 0.0, 0.0])

    # set options
    ocp.solver_options.qp_solver = qp_solver

    ocp.solver_options.hessian_approx = 'GAUSS_NEWTON'
    ocp.solver_options.integrator_type = 'ERK'
    ocp.solver_options.nlp_solver_type = 'SQP'
    ocp.solver_options.nlp_solver_max_iter = 20
    ocp.solver_options.qp_solver_iter_max = 2000
    ocp.solver_options.tf = Tf

    # create solver
    # fixed location, loaded by load_ocp.py
    ocp.code_gen_options.code_export_directory = "c_generated_code"
    ocp.code_gen_options.json_file = "acados_ocp.json"
    ocp_solver = AcadosOcpSolver(ocp)

    simX = np.zeros((N+1, nx))
    simU = np.zeros((N, nu))

    # test setter
    ocp_solver.set(0, "u", 0.0)
    ocp_solver.set(0, "u", 0)
    ocp_solver.set(0, "u", np.array([0]))

    status = ocp_solver.solve()

    ocp_solver.print_statistics()
    assert status == 0, f"acados returned status {status}."

    # get solution
    iterate = ocp_solver.get_iterate()
    simX[:] = iterate.x
    simU[:] = iterate.u

    print("cost function value", ocp_solver.get_cost())

    # plot_pendulum(np.linspace(0, Tf, N+1), Fmax, simU, simX, latexify=False)


@pytest.mark.parametrize("qp_solver", [
    "PARTIAL_CONDENSING_HPIPM",
    "PARTIAL_CONDENSING_OSQP",
    "PARTIAL_CONDENSING_CLARABEL",
])
def test_qp_solver(qp_solver):
    solve_ocp(qp_solver)


if __name__ == "__main__":
    # NOTE: the CI selects a solver via the command line and load_ocp.py uses the json file created here.
    parser = argparse.ArgumentParser()
    parser.add_argument('--qp_solver', type=str, default='PARTIAL_CONDENSING_OSQP', help='QP solver to use')
    args = parser.parse_args()
    solve_ocp(args.qp_solver)
