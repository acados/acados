#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Checks that the Hessians of NONLINEAR_LS residuals and nonlinear constraints h
# are only generated when they are used, see https://github.com/acados/acados/issues/1259

import os
import sys
import glob
sys.path.insert(0, '../getting_started')

import numpy as np
import casadi as ca

from acados_template import AcadosOcp, AcadosOcpSolver
from pendulum_model import export_pendulum_ode_model


def solve(name: str, hessian_approx: str, exact_hess_cost: int = 1, exact_hess_constr: int = 1, exact_hess_dyn: int = 1):
    ocp = AcadosOcp()
    model = export_pendulum_ode_model()
    model.name = name
    ocp.model = model

    ocp.solver_options.N_horizon = 20
    ocp.solver_options.tf = 1.0

    # nonlinear residuals
    y = ca.vertcat(model.x[0], model.x[1] + 0.1 * ca.sin(model.x[1]), model.x[2], model.x[3], model.u)
    for suffix in ['_0', '', '_e']:
        setattr(ocp.cost, 'cost_type' + suffix, 'NONLINEAR_LS')
    model.cost_y_expr_0 = y
    model.cost_y_expr = y
    model.cost_y_expr_e = y[:4]
    ocp.cost.W_0 = ocp.cost.W = np.diag([2e1, 2e1, 1e-2, 1e-2, 2e-3])
    ocp.cost.W_e = np.diag([2e1, 2e1, 1e-2, 1e-2])
    # regulate to the hanging down position
    ocp.cost.yref_0 = ocp.cost.yref = np.array([0.0, np.pi, 0.0, 0.0, 0.0])
    ocp.cost.yref_e = np.array([0.0, np.pi, 0.0, 0.0])

    # nonlinear constraints
    h = model.u + 0.05 * model.x[0]**2
    model.con_h_expr_0 = h
    model.con_h_expr = h
    ocp.constraints.lh_0 = ocp.constraints.lh = np.array([-80.0])
    ocp.constraints.uh_0 = ocp.constraints.uh = np.array([80.0])
    model.con_h_expr_e = model.x[0]**2
    ocp.constraints.lh_e = np.array([0.0])
    ocp.constraints.uh_e = np.array([0.25])

    ocp.constraints.x0 = np.array([0.8, np.pi - 0.4, 0.0, 0.0])

    ocp.solver_options.hessian_approx = hessian_approx
    ocp.solver_options.exact_hess_cost = exact_hess_cost
    ocp.solver_options.exact_hess_constr = exact_hess_constr
    ocp.solver_options.exact_hess_dyn = exact_hess_dyn
    ocp.solver_options.integrator_type = 'ERK'
    ocp.solver_options.nlp_solver_type = 'SQP'
    ocp.solver_options.regularize_method = 'MIRROR'
    ocp.solver_options.nlp_solver_max_iter = 200
    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_HPIPM'

    ocp.code_gen_options.code_export_directory = f'c_generated_code_{name}'
    ocp.code_gen_options.json_file = f'acados_ocp_{name}.json'
    solver = AcadosOcpSolver(ocp, verbose=False)

    status = solver.solve()
    assert status == 0, f'{name}: acados returned status {status}'

    generated = glob.glob(os.path.join(ocp.code_gen_options.code_export_directory, '**', '*.c'), recursive=True)
    cost_hess = [f for f in generated if '_cost_y' in f and f.endswith('_hess.c')]
    constr_hess = [f for f in generated if '_constr_h' in f and f.endswith('_hess.c')]

    N = ocp.solver_options.N_horizon
    x = np.array([solver.get(i, 'x') for i in range(N + 1)])
    u = np.array([solver.get(i, 'u') for i in range(N)])
    return x, u, cost_hess, constr_hess


def main():
    # all exact Hessian contributions: residual and constraint Hessians are generated
    _, _, cost_hess, constr_hess = solve('hess_all', 'EXACT')
    assert len(cost_hess) == 3, f'expected Hessians of the 3 residuals, got {cost_hess}'
    assert len(constr_hess) == 3, f'expected Hessians of the 3 constraints, got {constr_hess}'

    # only the cost Hessian contribution is turned off
    _, _, cost_hess, constr_hess = solve('hess_no_cost', 'EXACT', exact_hess_cost=0)
    assert len(cost_hess) == 0, f'unused residual Hessians were generated: {cost_hess}'
    assert len(constr_hess) == 3, f'expected Hessians of the 3 constraints, got {constr_hess}'

    # only the constraint Hessian contribution is turned off
    _, _, cost_hess, constr_hess = solve('hess_no_constr', 'EXACT', exact_hess_constr=0)
    assert len(cost_hess) == 3, f'expected Hessians of the 3 residuals, got {cost_hess}'
    assert len(constr_hess) == 0, f'unused constraint Hessians were generated: {constr_hess}'

    # EXACT with all contributions turned off is the Gauss-Newton Hessian
    x_ex, u_ex, cost_hess, constr_hess = solve('hess_none', 'EXACT', exact_hess_cost=0, exact_hess_constr=0, exact_hess_dyn=0)
    assert len(cost_hess) == 0 and len(constr_hess) == 0
    x_gn, u_gn, cost_hess, constr_hess = solve('hess_gn', 'GAUSS_NEWTON')
    assert len(cost_hess) == 0 and len(constr_hess) == 0
    assert np.allclose(x_ex, x_gn, atol=1e-6) and np.allclose(u_ex, u_gn, atol=1e-6), \
        'EXACT without Hessian contributions should match GAUSS_NEWTON'

    print('test_exact_hess_flags_codegen: passed')


if __name__ == '__main__':
    main()
