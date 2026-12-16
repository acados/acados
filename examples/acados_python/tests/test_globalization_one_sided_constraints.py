#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Checks the globalization strategies with one-sided (masked) constraints,
# see https://github.com/acados/acados/issues/1493
#
# An infinite bound (ACADOS_INFTY) is masked, i.e. removed from the problem.
# A finite bound that is never active should give the same SQP iterations: the
# masked bounds must not contribute to the merit function, the funnel or the
# step length selection.

import sys
sys.path.insert(0, '../getting_started')

import numpy as np
import casadi as ca

from acados_template import AcadosOcp, AcadosOcpSolver, ACADOS_INFTY
from pendulum_model import export_pendulum_ode_model

N_HORIZON = 20
FMAX = 20.0
# a bound that is far from active, used in place of the infinite one
INACTIVE_BOUND = 1e3


def create_solver(globalization: str, infinite_bound: float, nlp_solver_type: str) -> AcadosOcpSolver:
    ocp = AcadosOcp()
    model = export_pendulum_ode_model()
    model.name = f'one_sided_{globalization.lower()}_{nlp_solver_type.lower()}_{"masked" if infinite_bound == ACADOS_INFTY else "finite"}'
    ocp.model = model
    nx, nu = 4, 1

    ocp.solver_options.N_horizon = N_HORIZON
    ocp.solver_options.tf = 1.0

    ocp.cost.cost_type = 'NONLINEAR_LS'
    ocp.cost.cost_type_e = 'NONLINEAR_LS'
    model.cost_y_expr = ca.vertcat(model.x, model.u)
    model.cost_y_expr_e = model.x
    ocp.cost.W = np.diag([2e3, 2e3, 2e-2, 2e-2, 2e-2])
    ocp.cost.W_e = np.diag([2e3, 2e3, 2e-2, 2e-2])
    ocp.cost.yref = np.zeros(nx + nu)
    ocp.cost.yref_e = np.zeros(nx)

    # start close to the upright position, where all solvers converge
    ocp.constraints.x0 = np.array([0.0, 0.4, 0.0, 0.0])

    # one-sided bounds on u and on the cart position
    ocp.constraints.idxbu = np.array([0])
    ocp.constraints.lbu = np.array([-infinite_bound])
    ocp.constraints.ubu = np.array([FMAX])
    ocp.constraints.idxbx = np.array([0])
    ocp.constraints.lbx = np.array([-infinite_bound])
    ocp.constraints.ubx = np.array([0.05])

    # one-sided nonlinear constraint on the cart velocity
    model.con_h_expr = model.x[2]**2
    ocp.constraints.lh = np.array([-infinite_bound])
    ocp.constraints.uh = np.array([0.25])

    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_HPIPM'
    ocp.solver_options.hessian_approx = 'GAUSS_NEWTON'
    ocp.solver_options.integrator_type = 'ERK'
    ocp.solver_options.nlp_solver_type = nlp_solver_type
    ocp.solver_options.globalization = globalization
    ocp.solver_options.nlp_solver_max_iter = 200
    ocp.solver_options.tol = 1e-6

    ocp.code_gen_options.code_export_directory = f'c_generated_code_{model.name}'
    ocp.code_gen_options.json_file = f'{model.name}.json'
    return AcadosOcpSolver(ocp, verbose=False)


def solve(globalization: str, infinite_bound: float, nlp_solver_type: str):
    solver = create_solver(globalization, infinite_bound, nlp_solver_type)
    status = solver.solve()
    n_iter = solver.get_stats('nlp_iter')
    iterate = solver.get_iterate()
    # rows 1 to 4 of the statistics: res_stat, res_eq, res_ineq, res_comp per iteration
    residuals = solver.get_stats('statistics')[1:5, :n_iter+1]
    alphas = solver.get_stats('alpha')
    print(f'{nlp_solver_type} {globalization}, lower bounds {"masked" if infinite_bound == ACADOS_INFTY else infinite_bound:}: '
          f'status {status}, iterations {n_iter}')
    return status, n_iter, iterate, residuals, alphas


def main():
    for nlp_solver_type in ['SQP', 'SQP_WITH_FEASIBLE_QP']:
        for globalization in ['FIXED_STEP', 'MERIT_BACKTRACKING', 'FUNNEL_L1PEN_LINESEARCH']:
            if nlp_solver_type == 'SQP_WITH_FEASIBLE_QP' and globalization != 'FUNNEL_L1PEN_LINESEARCH':
                continue
            status_masked, n_iter_masked, iterate_masked, res_masked, alpha_masked = solve(globalization, ACADOS_INFTY, nlp_solver_type)
            status_finite, n_iter_finite, iterate_finite, res_finite, alpha_finite = solve(globalization, INACTIVE_BOUND, nlp_solver_type)

            assert status_masked == 0, f'{nlp_solver_type} {globalization} with masked bounds returned status {status_masked}'
            assert status_finite == 0, f'{nlp_solver_type} {globalization} with finite bounds returned status {status_finite}'
            assert n_iter_masked == n_iter_finite, \
                f'{nlp_solver_type} {globalization}: {n_iter_masked} iterations with masked bounds, {n_iter_finite} with finite inactive bounds'
            # same step sizes, i.e. the globalization took the same decisions
            assert np.allclose(alpha_masked, alpha_finite, rtol=0.0, atol=1e-10), \
                f'{nlp_solver_type} {globalization}: step sizes differ between masked and finite inactive bounds:\n{alpha_masked}\n{alpha_finite}'
            # same residuals, up to the accuracy of the interior point QP solver, which treats the finite bounds
            assert np.allclose(res_masked, res_finite, rtol=1e-4, atol=1e-6), \
                f'{nlp_solver_type} {globalization}: residuals differ between masked and finite inactive bounds'
            # the multipliers of the masked bounds are zero, those of the inactive bounds are numerically zero
            assert np.allclose(np.concatenate(iterate_masked.x), np.concatenate(iterate_finite.x), atol=1e-8)
            assert np.allclose(np.concatenate(iterate_masked.u), np.concatenate(iterate_finite.u), atol=1e-8)


if __name__ == '__main__':
    main()
