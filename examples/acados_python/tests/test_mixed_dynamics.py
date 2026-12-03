#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import tempfile

import casadi as ca
import numpy as np

from acados_template import AcadosModel, AcadosOcp, AcadosOcpSolver


def test_double_integrator_control_history(integrator_type):
    nx = 4
    nu = 1
    horizon = 10
    tf = 1.0
    max_deviation = 0.1
    dt = tf / horizon

    model = AcadosModel()
    model.name = f"double_integrator_control_history_{integrator_type.lower()}"
    model.x = ca.SX.sym("x", nx)
    model.u = ca.SX.sym("u", nu)

    last_u = model.x[0]
    velocity = model.x[3]
    if integrator_type == "DISCRETE":
        x_cont = model.x[2:]

        def f_cont(x_cont):
            return ca.vertcat(x_cont[1], model.u[0])

        k1 = f_cont(x_cont)
        k2 = f_cont(x_cont + 0.5 * dt * k1)
        k3 = f_cont(x_cont + 0.5 * dt * k2)
        k4 = f_cont(x_cont + dt * k3)
        x_cont_next = x_cont + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        model.disc_dyn_expr = ca.vertcat(model.u[0],
                                         last_u,
                                         x_cont_next)
    else:
        nx_cont = 2
        model.xdot = ca.SX.sym("xdot", nx_cont)
        model.f_impl_expr = ca.vertcat(
            model.xdot[0] - velocity,
            model.xdot[1] - model.u[0],
        )
        model.disc_dyn_expr = ca.vertcat(model.u[0], last_u)

    ocp = AcadosOcp()
    ocp.model = model
    ocp.solver_options.N_horizon = horizon
    ocp.solver_options.tf = tf
    ocp.solver_options.integrator_type = integrator_type
    ocp.solver_options.sim_method_num_stages = 2
    ocp.solver_options.sim_method_num_steps = 1
    ocp.solver_options.nlp_solver_type = "SQP"

    ny = nx + nu
    ocp.cost.cost_type = "LINEAR_LS"
    ocp.cost.Vx = np.vstack((np.eye(nx), np.zeros((nu, nx))))
    ocp.cost.Vu = np.vstack((np.zeros((nx, nu)), np.eye(nu)))
    ocp.cost.W = np.diag([0.0, 0.0, 1.0, 0.1, 0.01])
    ocp.cost.yref = np.zeros(ny)
    ocp.cost.cost_type_e = "LINEAR_LS"
    ocp.cost.Vx_e = np.eye(nx)
    ocp.cost.W_e = np.diag([0.0, 0.0, 100.0, 1.0])
    ocp.cost.yref_e = np.array([0.0, 0.0, 10.0, 0.0])

    ocp.constraints.x0 = np.zeros(nx)
    ocp.constraints.C = np.array([
        [-1.0, 0.0, 0.0, 0.0],
        [0.0, -1.0, 0.0, 0.0],
    ])
    ocp.constraints.D = np.ones((2, nu))
    ocp.constraints.lg = -max_deviation * np.ones(2)
    ocp.constraints.ug = max_deviation * np.ones(2)

    solver = AcadosOcpSolver(ocp, verbose=False)
    status = solver.solve()
    assert status == 0, f"{integrator_type} returned status {status}"

    iterate = solver.get_iterate()
    states = np.asarray(iterate.x)
    controls = np.asarray(iterate.u).reshape(-1)

    deviations = controls[:, None] - states[:-1, :2]
    assert np.max(np.abs(deviations)) <= max_deviation + 1e-7
    assert np.any(np.isclose(np.abs(deviations), max_deviation, atol=1e-5))

    return iterate


if __name__ == "__main__":

    iterate_ref = test_double_integrator_control_history(integrator_type = "DISCRETE")
    iterate_1 = test_double_integrator_control_history(integrator_type = "IRK_WITH_DISCRETE")
    iterate_2 = test_double_integrator_control_history(integrator_type = "GNSF_WITH_DISCRETE")

    assert iterate_ref.allclose(iterate_1)
    assert iterate_ref.allclose(iterate_2)
