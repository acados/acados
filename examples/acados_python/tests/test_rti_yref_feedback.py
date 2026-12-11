#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Checks that y_ref can be changed between the RTI preparation and feedback phase,
# see https://github.com/acados/acados/issues/2040

import sys
sys.path.insert(0, '../getting_started')

import numpy as np
import casadi as ca

from acados_template import AcadosOcp, AcadosOcpSolver
from pendulum_model import export_pendulum_ode_model

N_HORIZON = 20
X0 = np.array([0.0, np.pi / 4, 0.0, 0.0])


def create_solver(cost_type: str) -> AcadosOcpSolver:
    ocp = AcadosOcp()
    model = export_pendulum_ode_model()
    model.name = f'pendulum_rti_yref_{cost_type.lower()}'
    ocp.model = model
    nx, nu = 4, 1
    ny = nx + nu

    ocp.solver_options.N_horizon = N_HORIZON
    ocp.solver_options.tf = 1.0

    ocp.cost.cost_type = cost_type
    ocp.cost.cost_type_e = cost_type
    ocp.cost.W = np.diag([2e3, 2e3, 1e-2, 1e-2, 1e-2])
    ocp.cost.W_e = np.diag([2e3, 2e3, 1e-2, 1e-2])
    if cost_type == 'LINEAR_LS':
        ocp.cost.Vx = np.vstack((np.eye(nx), np.zeros((nu, nx))))
        ocp.cost.Vu = np.vstack((np.zeros((nx, nu)), np.eye(nu)))
        ocp.cost.Vx_e = np.eye(nx)
    else:
        # nonlinear residual in the pendulum angle
        model.cost_y_expr = ca.vertcat(model.x[0], ca.sin(model.x[1]), model.x[2], model.x[3], model.u)
        model.cost_y_expr_e = ca.vertcat(model.x[0], ca.sin(model.x[1]), model.x[2], model.x[3])
    ocp.cost.yref = np.zeros(ny)
    ocp.cost.yref_e = np.zeros(nx)

    ocp.constraints.lbu = np.array([-80.0])
    ocp.constraints.ubu = np.array([80.0])
    ocp.constraints.idxbu = np.array([0])
    ocp.constraints.x0 = X0

    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_HPIPM'
    ocp.solver_options.hessian_approx = 'GAUSS_NEWTON'
    ocp.solver_options.integrator_type = 'ERK'
    ocp.solver_options.nlp_solver_type = 'SQP_RTI'

    ocp.code_gen_options.code_export_directory = f'c_generated_code_{model.name}'
    ocp.code_gen_options.json_file = f'{model.name}.json'
    return AcadosOcpSolver(ocp, verbose=False)


def set_yref(solver: AcadosOcpSolver, yref_shift: float):
    # track a cart position different from zero
    for i in range(N_HORIZON):
        solver.set(i, 'yref', np.array([yref_shift, 0.0, 0.0, 0.0, 0.0]))
    solver.set(N_HORIZON, 'yref', np.array([yref_shift, 0.0, 0.0, 0.0]))


def rti_step(solver: AcadosOcpSolver, yref_shift: float, set_before_preparation: bool):
    solver.reset()
    solver.set(0, 'lbx', X0)
    solver.set(0, 'ubx', X0)
    for i in range(N_HORIZON + 1):
        solver.set(i, 'x', X0)
    set_yref(solver, 0.0)

    if set_before_preparation:
        set_yref(solver, yref_shift)
    solver.options_set('rti_phase', 1)
    status = solver.solve()
    assert status in [0, 5], f'preparation phase returned status {status}'

    if not set_before_preparation:
        set_yref(solver, yref_shift)
    solver.options_set('rti_phase', 2)
    status = solver.solve()
    assert status == 0, f'feedback phase returned status {status}'

    return solver.get_iterate()


def main():
    for cost_type in ['LINEAR_LS', 'NONLINEAR_LS']:
        solver = create_solver(cost_type)
        yref_shift = 0.5

        iterate_ref = rti_step(solver, yref_shift, set_before_preparation=True)
        iterate_feedback = rti_step(solver, yref_shift, set_before_preparation=False)
        iterate_unchanged = rti_step(solver, 0.0, set_before_preparation=True)

        # y_ref does not enter the Gauss-Newton Hessian, so setting it between preparation and
        # feedback has to give the same RTI step as setting it before the preparation phase.
        assert iterate_feedback.allclose(iterate_ref, atol=1e-8), \
            f'{cost_type}: y_ref set before the feedback phase was not taken into account.'
        assert not iterate_feedback.allclose(iterate_unchanged, atol=1e-3), \
            f'{cost_type}: the change of y_ref should change the RTI step.'
        print(f'{cost_type}: RTI step with y_ref changed before the feedback phase matches.')


if __name__ == '__main__':
    main()
