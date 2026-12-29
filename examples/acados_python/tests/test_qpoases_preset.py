# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# The option qpoases_preset selects a predefined qpOASES option set (MPC, RELIABLE, DEFAULT),
# see https://github.com/acados/acados/issues/1184

import numpy as np
import casadi as ca
import pytest

from test_paths import add_example_paths

add_example_paths()

from acados_template import AcadosOcp, AcadosOcpOptions, AcadosOcpSolver
from pendulum_model import export_pendulum_ode_model

N_HORIZON = 20


def solve_pendulum(qpoases_preset: str):
    ocp = AcadosOcp()
    ocp.model = export_pendulum_ode_model()
    ocp.model.name = f'pendulum_qpoases_preset_{qpoases_preset.lower()}'
    ocp.solver_options.N_horizon = N_HORIZON
    ocp.solver_options.tf = 1.0

    ocp.cost.cost_type = 'NONLINEAR_LS'
    ocp.cost.cost_type_e = 'NONLINEAR_LS'
    ocp.model.cost_y_expr = ca.vertcat(ocp.model.x, ocp.model.u)
    ocp.model.cost_y_expr_e = ocp.model.x
    ocp.cost.W = np.diag([1e3, 1e3, 1e-2, 1e-2, 1e-2])
    ocp.cost.W_e = np.diag([1e3, 1e3, 1e-2, 1e-2])
    ocp.cost.yref = np.zeros(5)
    ocp.cost.yref_e = np.zeros(4)

    ocp.constraints.x0 = np.array([0.0, np.pi, 0.0, 0.0])
    ocp.constraints.idxbu = np.array([0])
    ocp.constraints.lbu = np.array([-80.0])
    ocp.constraints.ubu = np.array([80.0])

    ocp.solver_options.qp_solver = 'FULL_CONDENSING_QPOASES'
    ocp.solver_options.qpoases_preset = qpoases_preset
    ocp.solver_options.nlp_solver_type = 'SQP'
    ocp.solver_options.nlp_solver_max_iter = 100
    ocp.code_gen_options.code_export_directory = f'c_generated_code_{ocp.model.name}'
    ocp.code_gen_options.json_file = f'{ocp.model.name}.json'

    solver = AcadosOcpSolver(ocp, verbose=False)
    status = solver.solve()
    assert status == 0, f'qpoases_preset {qpoases_preset}: status {status}'
    x = np.array([solver.get(i, 'x') for i in range(N_HORIZON + 1)])
    u = np.array([solver.get(i, 'u') for i in range(N_HORIZON)])
    qp_iter = int(np.sum(solver.get_stats('qp_iter')))
    return x, u, qp_iter


def test_qpoases_preset():
    x_ref, u_ref, qp_iter_mpc = solve_pendulum('MPC')
    qp_iter = {'MPC': qp_iter_mpc}
    for preset in ['RELIABLE', 'DEFAULT']:
        x, u, qp_iter[preset] = solve_pendulum(preset)
        assert np.allclose(x, x_ref, atol=1e-6), f'qpoases_preset {preset}: x differs from MPC'
        assert np.allclose(u, u_ref, atol=1e-6), f'qpoases_preset {preset}: u differs from MPC'
    print(f'qpOASES iterations per preset: {qp_iter}')
    # the presets reach qpOASES: setToMPC disables ramping and flipping bounds, so it needs other iterations
    assert qp_iter['MPC'] != qp_iter['DEFAULT'], f'qpOASES iterations per preset: {qp_iter}'


def test_qpoases_preset_invalid():
    opts = AcadosOcpOptions()
    with pytest.raises(ValueError):
        opts.qpoases_preset = 'FAST'


if __name__ == '__main__':
    test_qpoases_preset()
    test_qpoases_preset_invalid()
