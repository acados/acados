#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Time-varying dynamics with the ERK integrator (acados/acados#1211):
# ERK is compared to IRK, which supports time-varying dynamics, on a forced pendulum,
# for the state and the forward, adjoint, Hessian and parameter sensitivities.

import numpy as np
import casadi as ca

from acados_template import AcadosModel, AcadosSim, AcadosSimSolver


def export_forced_pendulum_model(name: str) -> AcadosModel:
    theta = ca.SX.sym('theta')
    omega = ca.SX.sym('omega')
    x = ca.vertcat(theta, omega)
    u = ca.SX.sym('u')
    p = ca.SX.sym('p')  # damping
    t = ca.SX.sym('t')

    f_expl = ca.vertcat(
        omega,
        -(1 + 0.5 * ca.cos(2 * t)) * ca.sin(theta) - p * omega + u * ca.exp(-t),
    )
    xdot = ca.SX.sym('xdot', 2)

    model = AcadosModel()
    model.name = name
    model.x = x
    model.xdot = xdot
    model.u = u
    model.p = p
    model.t = t
    model.f_expl_expr = f_expl
    model.f_impl_expr = xdot - f_expl
    return model


def create_integrator(integrator_type: str) -> AcadosSimSolver:
    sim = AcadosSim()
    sim.model = export_forced_pendulum_model(f'time_varying_pendulum_{integrator_type.lower()}')
    sim.parameter_values = np.array([0.1])
    opts = sim.solver_options
    opts.T = 0.5
    opts.integrator_type = integrator_type
    opts.num_stages = 4
    if integrator_type == 'ERK':
        opts.num_steps = 50
    else:
        opts.num_steps = 5
        opts.collocation_type = 'GAUSS_LEGENDRE'
        opts.newton_iter = 20
        opts.newton_tol = 1e-14
    opts.sens_forw = True
    opts.sens_adj = True
    opts.sens_hess = True
    sim.code_gen_options.sens_forw_p = True
    return AcadosSimSolver(sim, verbose=False)


def simulate(integrator: AcadosSimSolver, t0: float, x0: np.ndarray, u0: np.ndarray, seed_adj: np.ndarray) -> dict:
    integrator.set('t0', t0)
    integrator.set('x', x0)
    integrator.set('u', u0)
    integrator.set('seed_adj', seed_adj)
    if integrator.sim.solver_options.integrator_type == 'IRK':
        integrator.set('xdot', np.zeros(2))
    status = integrator.solve()
    assert status == 0, f'acados returned status {status}'
    return {field: integrator.get(field) for field in ['x', 'S_forw', 'S_adj', 'S_hess', 'S_p']}


def test_time_varying_erk():
    erk = create_integrator('ERK')
    irk = create_integrator('IRK')

    x0 = np.array([0.8, -0.3])
    u0 = np.array([0.7])
    seed_adj = np.array([1.0, -0.5])

    results = {}
    for t0 in [0.0, 1.0, 2.5]:
        result_erk = simulate(erk, t0, x0, u0, seed_adj)
        result_irk = simulate(irk, t0, x0, u0, seed_adj)
        for field in result_erk:
            assert np.allclose(result_erk[field], result_irk[field], rtol=0, atol=1e-7), \
                f't0 = {t0}: ERK and IRK differ in {field} by {np.max(np.abs(result_erk[field] - result_irk[field])):.2e}'
        results[t0] = result_erk

    # the dynamics are time-varying: the result depends on t0
    for field in results[0.0]:
        assert np.max(np.abs(results[1.0][field] - results[0.0][field])) > 1e-3, \
            f'{field} does not depend on t0'
    print('ERK with time-varying dynamics matches IRK.')


if __name__ == '__main__':
    test_time_varying_erk()
