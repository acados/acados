#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import numpy as np
import casadi as ca

from acados_template import AcadosModel, AcadosOcp, AcadosOcpSolver

X0 = np.array([2.0, 0.0])
N_HORIZON = 20
V_MAX = 0.5
U_MAX = 3.0
P_MAX = 3.0


def get_double_integrator_model() -> AcadosModel:
    model = AcadosModel()
    model.name = 'double_integrator_phi'
    p = ca.SX.sym('p')
    v = ca.SX.sym('v')
    model.x = ca.vertcat(p, v)
    model.u = ca.SX.sym('u')
    model.f_expl_expr = ca.vertcat(v, model.u)
    return model


def formulate_ocp(variant: str) -> AcadosOcp:
    ocp = AcadosOcp()
    ocp.model = get_double_integrator_model()
    ocp.model.name += f'_{variant}'

    ocp.solver_options.N_horizon = N_HORIZON
    ocp.solver_options.tf = 1.0
    ocp.solver_options.nlp_solver_type = 'SQP'
    ocp.solver_options.hessian_approx = 'GAUSS_NEWTON'
    ocp.solver_options.nlp_solver_max_iter = 100
    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_HPIPM'

    ocp.cost.cost_type = 'NONLINEAR_LS'
    ocp.cost.W = np.diag([1e0, 1e-1, 1e-3])
    ocp.cost.yref = np.zeros(3)
    ocp.model.cost_y_expr = ca.vertcat(ocp.model.x, ocp.model.u)

    ocp.constraints.lbu = np.array([-U_MAX])
    ocp.constraints.ubu = np.array([U_MAX])
    ocp.constraints.idxbu = np.array([0])

    # convex-over-nonlinear constraints v^2 <= V_MAX^2 and p^2 <= P_MAX^2
    r = ca.SX.sym('r', 2)
    ocp.model.con_r_in_phi = r
    ocp.model.con_r_expr = ca.vertcat(ocp.model.x[1], ocp.model.x[0])
    ocp.model.con_phi_expr = r**2
    ocp.constraints.lphi = np.array([-1.0, -1.0])
    ocp.constraints.uphi = np.array([V_MAX**2, P_MAX**2])

    # soft phi constraints, order of idxs_rev: bu, phi
    if variant == 'idxs':
        ocp.constraints.idxsphi = np.array([0, 1])
    elif variant == 'idxs_rev':
        ocp.constraints.idxs_rev = np.array([-1, 0, 1])
    elif variant == 'idxs_rev_shared':
        ocp.constraints.idxs_rev = np.array([-1, 0, 0])
    else:
        raise ValueError(f'unknown variant {variant}')

    ns = 1 if variant == 'idxs_rev_shared' else 2
    ocp.cost.Zl = ocp.cost.Zu = 1e1 * np.ones(ns)
    ocp.cost.zl = ocp.cost.zu = 1e0 * np.ones(ns)

    ocp.constraints.x0 = X0
    return ocp


def solve(variant: str):
    ocp = formulate_ocp(variant)
    ocp.code_gen_options.json_file = f'acados_ocp_{ocp.model.name}.json'
    ocp.code_gen_options.code_export_directory = f'c_generated_code_{ocp.model.name}'
    ocp_solver = AcadosOcpSolver(ocp, verbose=False)
    status = ocp_solver.solve()
    assert status == 0, f'variant {variant}: got status {status}, expected 0.'
    sol = ocp_solver.get_iterate()
    sqp_iter = ocp_solver.get_stats('sqp_iter')
    del ocp_solver
    return sol, sqp_iter


def main():
    sol_ref, iter_ref = solve('idxs')
    v_traj = np.array(sol_ref.x)[:, 1]
    assert np.any(np.abs(v_traj) > V_MAX + 1e-3), 'velocity constraint should be violated, otherwise test problem is bad'

    sol, sqp_iter = solve('idxs_rev')
    assert sqp_iter == iter_ref, f'idxs_rev took {sqp_iter} SQP iterations, idxs took {iter_ref}.'
    for field in ['x', 'u', 'sl', 'su', 'lam', 'pi']:
        for stage, (a, b) in enumerate(zip(getattr(sol, field), getattr(sol_ref, field))):
            np.testing.assert_allclose(a, b, atol=1e-8, err_msg=f'{field}[{stage}] differs between idxs and idxs_rev')

    solve('idxs_rev_shared')
    print('slack_phi_test: all good')


if __name__ == '__main__':
    main()
