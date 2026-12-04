#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import sys
sys.path.insert(0, '../common')

import json
import casadi as ca
from acados_template import AcadosOcp, AcadosOcpSolver, ocp_get_default_cmake_builder
from pendulum_model import export_pendulum_ode_model, export_pendulum_ode_model_with_discrete_rk4
import numpy as np
import scipy.linalg
from utils import plot_pendulum
import argparse


INTEGRATOR_TYPES = ['ERK', 'IRK', 'GNSF', 'DISCRETE', 'IRK_WITH_DISCRETE', 'GNSF_WITH_DISCRETE']
BUILD_SYSTEMS = ['cmake', 'make']
QP_SOLVERS = ['PARTIAL_CONDENSING_HPIPM', 'FULL_CONDENSING_QPOASES', 'FULL_CONDENSING_HPIPM', \
                'PARTIAL_CONDENSING_QPDUNES', 'PARTIAL_CONDENSING_OSQP', \
                'FULL_CONDENSING_DAQP']


def run_ocp(integrator_type, build_system, qp_solver, mixed_partition=None):
    Tf = 1.0
    N = 20

    if integrator_type == 'DISCRETE':
        model = export_pendulum_ode_model_with_discrete_rk4(Tf/N)
    elif mixed_partition == 'discrete':
        model = export_pendulum_ode_model_with_discrete_rk4(Tf/N)
        model.xdot = ca.SX.sym('xdot', 0, 1)
        model.f_impl_expr = []
        model.f_expl_expr = []
    elif mixed_partition == 'mixed':
        model = export_pendulum_ode_model()
        model.disc_dyn_expr = model.x[0] + Tf/N * model.x[2]
        model.xdot = model.xdot[1:]
        model.f_impl_expr = model.f_impl_expr[1:]
    else:
        model = export_pendulum_ode_model()

    if mixed_partition is not None:
        model.name += f'_mixed_{mixed_partition}'

    ocp = AcadosOcp()
    ocp.model = model

    nx = model.x.rows()
    nu = model.u.rows()
    ny = nx + nu
    ny_e = nx

    ocp.solver_options.N_horizon = N

    Q = 2*np.diag([1e3, 1e3, 1e-2, 1e-2])
    R = 2*np.diag([1e-2])
    if qp_solver == 'PARTIAL_CONDENSING_QPDUNES':
        Q = 2*np.diag([1e3, 1e3, 1e-0, 1e-0])
        R = 2*np.diag([1e-0])

    ocp.cost.W_e = Q
    ocp.cost.W = scipy.linalg.block_diag(Q, R)

    ocp.cost.Vx = np.zeros((ny, nx))
    ocp.cost.Vx[:nx,:nx] = np.eye(nx)

    Vu = np.zeros((ny, nu))
    Vu[4,0] = 1.0
    ocp.cost.Vu = Vu

    ocp.cost.Vx_e = np.eye(nx)
    ocp.cost.yref = np.zeros((ny, ))
    ocp.cost.yref_e = np.zeros((ny_e, ))

    Fmax = 80
    ocp.constraints.lbu = np.array([-Fmax])
    ocp.constraints.ubu = np.array([+Fmax])
    ocp.constraints.x0 = np.array([0.0, np.pi, 0.0, 0.0])
    ocp.constraints.idxbu = np.array([0])

    ocp.solver_options.qp_solver = qp_solver
    ocp.solver_options.hessian_approx = 'GAUSS_NEWTON'
    ocp.solver_options.integrator_type = integrator_type
    ocp.solver_options.print_level = 1
    ocp.solver_options.log_dual_step_norm = True
    ocp.solver_options.log_primal_step_norm = True
    ocp.solver_options.tf = Tf
    ocp.solver_options.nlp_solver_type = 'SQP'

    if build_system == 'cmake':
        print("\nusing the CMake build system")
        ocp_solver = AcadosOcpSolver(ocp, cmake_builder=ocp_get_default_cmake_builder(), verbose=False)
    else:
        print("\nusing the make build system")
        ocp_solver = AcadosOcpSolver(ocp, verbose=False)

    simX = np.zeros((N+1, nx))
    simU = np.zeros((N, nu))

    status = ocp_solver.solve()
    if status != 0:
        raise Exception(f'acados returned status {status}.')

    iterate = ocp_solver.get_iterate()
    simX[:] = iterate.x
    simU[:] = iterate.u

    # test getting step norms
    primal_step_norms = ocp_solver.get_stats('primal_step_norm')
    dual_step_norms = ocp_solver.get_stats('dual_step_norm')
    print(f"primal step norms: {primal_step_norms}")
    print(f"dual step norms: {dual_step_norms}")

    # Assert that step norms are decreasing
    assert np.all(np.diff(primal_step_norms)[1:] <= 0), "Primal step norms are not decreasing."
    assert np.all(np.diff(dual_step_norms) <= 0), "Dual step norms are not decreasing."

    plot_pendulum(np.linspace(0, Tf, N+1), Fmax, simU, simX)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='test Python interface on pendulum example.')
    parser.add_argument('--INTEGRATOR_TYPE', dest='INTEGRATOR_TYPE', default="ERK",
                        help=f'INTEGRATOR_TYPE: supports {INTEGRATOR_TYPES}')
    parser.add_argument('--BUILD_SYSTEM', dest='BUILD_SYSTEM',
                        default='make',
                        help=f'BUILD_SYSTEM: supports {BUILD_SYSTEMS}')
    parser.add_argument('--QP_SOLVER', dest='QP_SOLVER', default='PARTIAL_CONDENSING_HPIPM',
                        help=f'QP_SOLVER: supports {QP_SOLVERS}')

    args = parser.parse_args()

    integrator_type = args.INTEGRATOR_TYPE
    if integrator_type not in INTEGRATOR_TYPES:
        msg = f'Invalid unit test value {integrator_type} for parameter INTEGRATOR_TYPE. Possible values are' \
              f' {INTEGRATOR_TYPES}, got {integrator_type}.'
        raise Exception(msg)

    build_system = args.BUILD_SYSTEM
    if build_system not in BUILD_SYSTEMS:
        msg = f'Invalid unit test value {build_system} for parameter BUILD_SYSTEM. Possible values are' \
              f' {BUILD_SYSTEMS}, got {build_system}.'
        raise Exception(msg)

    qp_solver = args.QP_SOLVER
    if qp_solver not in QP_SOLVERS:
        msg = f'Invalid unit test value {qp_solver} for parameter QP_SOLVER. Possible values are' \
              f' {QP_SOLVERS}, got {qp_solver}.'
        raise Exception(msg)

    if integrator_type == 'IRK_WITH_DISCRETE':
        mixed_partitions = ['continuous', 'discrete']
    elif integrator_type == 'GNSF_WITH_DISCRETE':
        mixed_partitions = ['continuous', 'mixed']
    else:
        mixed_partitions = [None]
    for mixed_partition in mixed_partitions:
        if mixed_partition is not None:
            print(f"\nTesting mixed dynamics partition: {mixed_partition}.")
        run_ocp(integrator_type, build_system, qp_solver, mixed_partition)
