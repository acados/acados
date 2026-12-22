#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Checks that the Hessians of NONLINEAR_LS residuals and nonlinear constraints h
# are only generated when they are used, see https://github.com/acados/acados/issues/1259

import os
import glob

import numpy as np
import casadi as ca
import pytest

from acados_template import AcadosOcp, AcadosOcpSolver
from test_paths import load_example_module

export_pendulum_ode_model = load_example_module("getting_started/pendulum_model.py").export_pendulum_ode_model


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

    return solver.get_iterate(), cost_hess, constr_hess


@pytest.mark.parametrize(("name", "flags", "n_cost_hess", "n_constr_hess"), [
    # all exact Hessian contributions: residual and constraint Hessians are generated
    ("hess_all", {}, 3, 3),
    # only the cost Hessian contribution is turned off
    ("hess_no_cost", {"exact_hess_cost": 0}, 0, 3),
    # only the constraint Hessian contribution is turned off
    ("hess_no_constr", {"exact_hess_constr": 0}, 3, 0),
])
def test_only_used_hessians_are_generated(name, flags, n_cost_hess, n_constr_hess):
    _, cost_hess, constr_hess = solve(name, 'EXACT', **flags)
    assert len(cost_hess) == n_cost_hess, f'expected {n_cost_hess} residual Hessians, got {cost_hess}'
    assert len(constr_hess) == n_constr_hess, f'expected {n_constr_hess} constraint Hessians, got {constr_hess}'


def test_exact_without_contributions_matches_gauss_newton():
    iterate_ex, cost_hess, constr_hess = solve('hess_none', 'EXACT', exact_hess_cost=0, exact_hess_constr=0, exact_hess_dyn=0)
    assert len(cost_hess) == 0 and len(constr_hess) == 0
    iterate_gn, cost_hess, constr_hess = solve('hess_gn', 'GAUSS_NEWTON')
    assert len(cost_hess) == 0 and len(constr_hess) == 0
    assert iterate_ex.allclose(iterate_gn, atol=1e-6), \
        'EXACT without Hessian contributions should match GAUSS_NEWTON'


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
