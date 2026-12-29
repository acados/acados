#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

"""Initial state of the advanced problem in the AS-RTI preparation phase, for all as_rti_advancement_strategy values."""

from test_paths import add_example_paths

add_example_paths()

import numpy as np
import pytest
import scipy.linalg
from acados_template import AcadosOcp, AcadosOcpSolver, AcadosSim, AcadosSimSolver
from pendulum_model import export_pendulum_ode_model

SHIFT_ADVANCE, SIMULATE_ADVANCE, NO_ADVANCE = 0, 1, 2
STRATEGIES = [SHIFT_ADVANCE, SIMULATE_ADVANCE, NO_ADVANCE]

X0 = np.array([0.0, np.pi, 0.0, 0.0])
X0_USER = np.array([0.1, 3.0, 0.2, -0.1])


def create_ocp(strategy=None) -> AcadosOcp:
    ocp = AcadosOcp()
    ocp.model = export_pendulum_ode_model()
    nx, nu = ocp.model.x.rows(), ocp.model.u.rows()

    ocp.cost.cost_type = 'LINEAR_LS'
    ocp.cost.cost_type_e = 'LINEAR_LS'
    Q = np.diag([1e3, 1e3, 1e-2, 1e-2])
    ocp.cost.W = scipy.linalg.block_diag(Q, 1e-2)
    ocp.cost.W_e = Q
    ocp.cost.Vx = np.eye(nx + nu, nx)
    ocp.cost.Vu = np.eye(nx + nu)[:, nx:]
    ocp.cost.Vx_e = np.eye(nx)
    ocp.cost.yref = np.zeros(nx + nu)
    ocp.cost.yref_e = np.zeros(nx)

    ocp.constraints.x0 = X0
    ocp.constraints.idxbu = np.array([0])
    ocp.constraints.lbu = np.array([-80.0])
    ocp.constraints.ubu = np.array([80.0])

    opts = ocp.solver_options
    opts.N_horizon = 15
    opts.tf = 1.0
    opts.integrator_type = 'ERK'
    opts.nlp_solver_type = 'SQP_RTI'
    opts.as_rti_level = 3
    opts.as_rti_iter = 1
    if strategy is not None:
        opts.as_rti_advancement_strategy = strategy
    return ocp


def check_advanced_state(solver: AcadosOcpSolver, integrator: AcadosSimSolver, strategy: int):
    # the first preparation phase after a reset does not advance the problem
    solver.reset()
    solver.set(0, 'lbx', X0)
    solver.set(0, 'ubx', X0)
    for phase in (1, 2):
        solver.options_set('rti_phase', phase)
        assert solver.solve() in (0, 5)

    # the iterate is not converged, thus shifting and simulating give different states
    expected = {
        SHIFT_ADVANCE: solver.get(1, 'x'),
        SIMULATE_ADVANCE: integrator.simulate(x=solver.get(0, 'x'), u=solver.get(0, 'u')),
        NO_ADVANCE: X0_USER,
    }
    assert np.linalg.norm(expected[SHIFT_ADVANCE] - expected[SIMULATE_ADVANCE]) > 1e-3

    solver.set(0, 'lbx', X0_USER)
    solver.set(0, 'ubx', X0_USER)
    solver.options_set('rti_phase', 1)
    solver.solve()
    for field in ('lbx', 'ubx'):
        np.testing.assert_allclose(solver.constraints_get(0, field), expected[strategy], atol=1e-10)


def test_advancement_strategies():
    ocp = create_ocp()
    assert ocp.solver_options.as_rti_advancement_strategy == SIMULATE_ADVANCE
    solver = AcadosOcpSolver(ocp, verbose=False)
    integrator = AcadosSimSolver(AcadosSim.from_ocp(ocp), verbose=False)
    check_advanced_state(solver, integrator, SIMULATE_ADVANCE)

    # changed online
    for strategy in STRATEGIES:
        solver.options_set('as_rti_advancement_strategy', strategy)
        check_advanced_state(solver, integrator, strategy)
    with pytest.raises(ValueError):
        solver.options_set('as_rti_advancement_strategy', 3)

    # set at creation
    for strategy in STRATEGIES:
        ocp = create_ocp(strategy)
        ocp.model.name += f'_{strategy}'
        solver = AcadosOcpSolver(ocp, verbose=False)
        check_advanced_state(solver, integrator, strategy)

        # the option is part of the json file
        ocp_json = AcadosOcp.from_json(ocp.code_gen_options.json_file)
        assert ocp_json.solver_options.as_rti_advancement_strategy == strategy


def test_invalid_option():
    with pytest.raises(ValueError):
        create_ocp(3)


if __name__ == '__main__':
    test_advancement_strategies()
    test_invalid_option()
