#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import sys
sys.path.insert(0, '../getting_started')
import numpy as np
from dataclasses import replace
import casadi as ca
from typing import Union

from acados_template import AcadosOcp, AcadosOcpSolver, AcadosCasadiOcpSolver
from pendulum_model import export_pendulum_ode_model
from utils import plot_pendulum

PLOT = False

def formulate_ocp(Tf: float = 1.0, N: int = 20)-> AcadosOcp:
    # create ocp object to formulate the OCP
    ocp = AcadosOcp()

    # set model
    model = export_pendulum_ode_model()
    ocp.model = model

    nx = model.x.rows()
    nu = model.u.rows()
    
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
    ocp.constraints.lbu = np.array([-Fmax])
    ocp.constraints.ubu = np.array([+Fmax])
    ocp.constraints.idxbu = np.array([0])

    ocp.constraints.x0 = np.array([0, np.pi, 0, 0])  # initial state
    ocp.constraints.idxbx_0 = np.array([0, 1, 2, 3])

    # set options
    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_HPIPM' # FULL_CONDENSING_QPOASES
    ocp.solver_options.hessian_approx = 'GAUSS_NEWTON' # 'GAUSS_NEWTON', 'EXACT'
    ocp.solver_options.integrator_type = 'ERK'
    ocp.solver_options.nlp_solver_type = 'SQP' # SQP_RTI, SQP
    ocp.solver_options.globalization = 'MERIT_BACKTRACKING' # turns on globalization

    return ocp

def main():
    N_horizon = 5
    Tf = 1.0
    ocp = formulate_ocp(Tf, N_horizon)

    initial_iterate = ocp.create_default_initial_iterate()

    ## solve using acados
    # create acados solver
    ocp_solver = AcadosOcpSolver(ocp,verbose=False)
    ocp_solver.set_iterate(initial_iterate)
    # solve with acados
    status = ocp_solver.solve()
    if status != 0:
        raise Exception(f'acados returned status {status}.')
    result = ocp_solver.get_iterate()

    # ## solve using casadi
    casadi_ocp_solver = AcadosCasadiOcpSolver(ocp=ocp, solver="alpaqa", use_single_shooting=True, verbose=False)
    casadi_ocp_solver.set_iterate(result)
    casadi_ocp_solver.solve()

    # evaluate difference
    acados_iterate = ocp_solver.get_iterate()
    casadi_iterate = casadi_ocp_solver.get_iterate()
    acados_x = np.array(acados_iterate.x)
    casadi_x = np.array(casadi_iterate.x)
    acados_u = np.array(acados_iterate.u)
    casadi_u = np.array(casadi_iterate.u)

    diff_u = np.linalg.norm(acados_u - casadi_u)
    diff_x = np.linalg.norm(acados_x - casadi_x)
    print(f"Difference in states: {diff_x}")
    print(f"Difference in control inputs: {diff_u}")
    if diff_u > 1e-5 or diff_x > 1e-5:
        raise Exception("result differ significantly between acados and casadi.")

def compare_iterates(ocp_solver: AcadosOcpSolver, casadi_ocp_solver: AcadosCasadiOcpSolver, tol: float = 1e-5):
    # with single shooting, the states are eliminated from the CasADi NLP,
    # so there are no multipliers of the dynamics and the initial state: compare the primal iterates
    no_duals = dict(pi=np.empty(0), lam=np.empty(0))
    acados_iterate = replace(ocp_solver.get_flat_iterate(), **no_duals)
    casadi_iterate = replace(casadi_ocp_solver.get_flat_iterate(), **no_duals)
    if not acados_iterate.allclose(casadi_iterate, rtol=tol, atol=tol):
        raise Exception("result differ significantly between acados and casadi.")


def test_update_x0_and_p(integrator_type: str):
    """
    Check that the initial state and the parameters can be updated after creating a single shooting solver,
    see https://github.com/acados/acados/issues/1525
    """
    N_horizon = 5
    ocp = formulate_ocp(1.0, N_horizon)
    model = ocp.model
    # parameter scaling the actuation, to check that parameter updates are used in the dynamics
    p = ca.SX.sym('p', 1)
    model.p = p
    ocp.parameter_values = np.array([1.0])
    f_expl = ca.substitute(model.f_expl_expr, model.u, p * model.u)
    if integrator_type == 'DISCRETE':
        ocp.solver_options.integrator_type = 'DISCRETE'
        model.disc_dyn_expr = model.x + ocp.solver_options.tf / N_horizon * f_expl
    else:
        model.f_expl_expr = f_expl
        model.f_impl_expr = model.xdot - f_expl
    model.name = f'pendulum_single_shooting_{integrator_type.lower()}'

    ocp_solver = AcadosOcpSolver(ocp, verbose=False)
    casadi_ocp_solver = AcadosCasadiOcpSolver(ocp=ocp, solver="ipopt", use_single_shooting=True, verbose=False,
                                              casadi_solver_opts={'ipopt.print_level': 0, 'print_time': True})

    x0 = np.array([0.1, np.pi - 0.3, 0.0, 0.0])
    p_val = np.array([0.8])
    for i in range(N_horizon + 1):
        ocp_solver.set(i, 'p', p_val)
        casadi_ocp_solver.set(i, 'p', p_val)
    ocp_solver.solve_for_x0(x0)

    # initialize with the acados solution, since single shooting with IPOPT can converge to another local minimum
    for i in range(N_horizon):
        casadi_ocp_solver.set(i, 'u', ocp_solver.get(i, 'u'))
    casadi_ocp_solver.solve_for_x0(x0)

    if casadi_ocp_solver.status != 0:
        raise Exception(f'casadi returned status {casadi_ocp_solver.status}.')
    if not np.allclose(casadi_ocp_solver.get(0, 'x'), x0):
        raise Exception("initial state was not updated in single shooting.")
    compare_iterates(ocp_solver, casadi_ocp_solver)


if __name__ == "__main__":
    main()
    test_update_x0_and_p('ERK')
    test_update_x0_and_p('DISCRETE')