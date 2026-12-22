#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Checks the gradient of the CONVEX_OVER_NONLINEAR cost, see https://github.com/acados/acados/issues/2069
#
# The gradient of a CONVEX_OVER_NONLINEAR cost is evaluated with the generated function
# conl_cost_fun_grad, which evaluates neither the inner Jacobians nor the outer Hessian.
# AS-RTI level C updates the cost gradient without updating the Hessian, so it uses this function.
# (Level D performs full SQP iterations, which use conl_cost_fun_jac_hess.) A CONVEX_OVER_NONLINEAR cost
# psi(r) = 0.5 * r^T W r must give the same closed loop as the equivalent EXTERNAL cost.
# As y = (x, u) or y = (x, u, z) is linear, the exact Hessian of the EXTERNAL cost equals the Gauss-Newton Hessian.

from test_paths import add_example_paths

add_example_paths()

import os

import pytest
import numpy as np
import casadi as ca

from acados_template import AcadosOcp, AcadosOcpSolver, AcadosSim, AcadosSimSolver
from pendulum_model import export_pendulum_ode_model

N_HORIZON = 40
TF = 0.8
FMAX = 80.0
N_SIM = 20
AS_RTI_LEVEL = 2  # level C
AS_RTI_ITER = 3


def create_solver(cost_type: str, as_rti_level: int, with_z: bool) -> AcadosOcpSolver:
    ocp = AcadosOcp()
    model = export_pendulum_ode_model()
    model.name = f'conl_grad_{cost_type.lower()}_level_{as_rti_level}_z_{int(with_z)}'
    ocp.model = model
    nx, nu = 4, 1

    ocp.solver_options.N_horizon = N_HORIZON
    ocp.solver_options.tf = TF

    W = 2 * np.diag([1e3, 1e3, 1e-2, 1e-2, 1e-2])
    W_e = 2 * np.diag([1e3, 1e3, 1e-2, 1e-2])
    y = ca.vertcat(model.x, model.u)
    y_e = model.x

    if with_z:
        # algebraic variable that depends nonlinearly on x and on u, penalized in the cost
        model.z = ca.SX.sym('z')
        theta, dtheta = model.x[1], model.x[3]
        model.f_impl_expr = ca.vertcat(model.f_impl_expr, model.z - (dtheta * ca.cos(theta) + 0.1 * model.u))
        y = ca.vertcat(y, model.z)
        W = np.diag(np.append(np.diag(W), 10.0))

    if cost_type == 'CONVEX_OVER_NONLINEAR':
        ocp.cost.cost_type = 'NONLINEAR_LS'
        ocp.cost.cost_type_e = 'NONLINEAR_LS'
        model.cost_y_expr = y
        model.cost_y_expr_e = y_e
        ocp.cost.W = W
        ocp.cost.W_e = W_e
        ocp.cost.yref = np.zeros(y.shape[0])
        ocp.cost.yref_e = np.zeros(nx)
        ocp.translate_nls_cost_to_conl()
    elif cost_type == 'EXTERNAL':
        ocp.cost.cost_type = 'EXTERNAL'
        ocp.cost.cost_type_e = 'EXTERNAL'
        # both cost types are scaled with the time step on the path stages
        model.cost_expr_ext_cost = 0.5 * y.T @ W @ y
        model.cost_expr_ext_cost_e = 0.5 * y_e.T @ W_e @ y_e
    else:
        raise ValueError(f'unknown cost_type {cost_type}')

    ocp.constraints.x0 = np.array([0.0, np.pi, 0.0, 0.0])
    ocp.constraints.idxbu = np.array([0])
    ocp.constraints.lbu = np.array([-FMAX])
    ocp.constraints.ubu = np.array([FMAX])

    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_HPIPM'
    ocp.solver_options.hessian_approx = 'GAUSS_NEWTON'
    ocp.solver_options.integrator_type = 'IRK'
    ocp.solver_options.sim_method_newton_iter = 10
    ocp.solver_options.qp_solver_cond_N = N_HORIZON
    ocp.solver_options.nlp_solver_type = 'SQP_RTI'
    ocp.solver_options.as_rti_level = as_rti_level
    ocp.solver_options.as_rti_iter = AS_RTI_ITER

    ocp.code_gen_options.code_export_directory = f'c_generated_code_{model.name}'
    ocp.code_gen_options.json_file = f'{model.name}.json'
    solver = AcadosOcpSolver(ocp, verbose=False)

    if cost_type == 'CONVEX_OVER_NONLINEAR':
        # the gradient function is generated for all stages
        cost_dir = os.path.join(ocp.code_gen_options.code_export_directory, f'{model.name}_cost')
        for suffix in ['_conl_cost_0_fun_grad', '_conl_cost_fun_grad', '_conl_cost_e_fun_grad']:
            path = os.path.join(cost_dir, f'{model.name}{suffix}.c')
            assert os.path.isfile(path), f'{path} was not generated'

    return solver


@pytest.fixture(scope="module")
def plant() -> AcadosSimSolver:
    sim = AcadosSim()
    sim.model = export_pendulum_ode_model()
    sim.model.name = 'conl_grad_plant'
    sim.solver_options.T = TF / N_HORIZON
    sim.solver_options.integrator_type = 'IRK'
    sim.solver_options.num_stages = 4
    sim.solver_options.num_steps = 4
    sim.code_gen_options.code_export_directory = 'c_generated_code_conl_grad_plant'
    sim.code_gen_options.json_file = 'conl_grad_plant.json'
    return AcadosSimSolver(sim, verbose=False)


def closed_loop(cost_type: str, as_rti_level: int, plant: AcadosSimSolver, with_z: bool) -> np.ndarray:
    solver = create_solver(cost_type, as_rti_level, with_z)
    x = np.array([0.0, np.pi, 0.0, 0.0])
    u_traj = np.zeros(N_SIM)
    for k in range(N_SIM):
        # preparation phase, which runs the AS-RTI iterations
        solver.options_set('rti_phase', 1)
        status = solver.solve()
        assert status in [0, 2, 5], f'{cost_type}, AS-RTI level {as_rti_level}: preparation status {status} in step {k}'
        # feedback phase
        solver.set(0, 'lbx', x)
        solver.set(0, 'ubx', x)
        solver.options_set('rti_phase', 2)
        status = solver.solve()
        assert status in [0, 2, 5], f'{cost_type}, AS-RTI level {as_rti_level}: feedback status {status} in step {k}'
        u_traj[k] = solver.get(0, 'u')[0]
        x = plant.simulate(x=x, u=solver.get(0, 'u'))
    print(f'{cost_type}, AS-RTI level {as_rti_level}: u = {u_traj}')
    return u_traj


@pytest.mark.parametrize("with_z", [False, True])
def test_conl_matches_external(with_z, plant):
    u_ext = closed_loop('EXTERNAL', AS_RTI_LEVEL, plant, with_z)
    u_conl = closed_loop('CONVEX_OVER_NONLINEAR', AS_RTI_LEVEL, plant, with_z)
    assert np.allclose(u_ext, u_conl, rtol=1e-6, atol=1e-6), \
        f'CONVEX_OVER_NONLINEAR and EXTERNAL differ:\n{u_conl}\n{u_ext}'


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
