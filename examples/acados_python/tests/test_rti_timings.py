#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

from test_paths import add_example_paths

add_example_paths()

import numpy as np
import pytest

from acados_template import AcadosOcp, AcadosOcpSolver
from pendulum_model import export_pendulum_ode_model


def create_solver(integrator_type, split_phases):
    ocp = AcadosOcp()
    model = export_pendulum_ode_model()
    model.name = f'rti_timings_{integrator_type.lower()}_{int(split_phases)}'
    ocp.model = model

    ocp.cost.cost_type = 'LINEAR_LS'
    ocp.cost.cost_type_e = 'LINEAR_LS'
    ocp.cost.W = np.diag([1e3, 1e3, 1e-2, 1e-2, 1e-2])
    ocp.cost.W_e = np.diag([1e3, 1e3, 1e-2, 1e-2])
    ocp.cost.Vx = np.eye(5, 4)
    ocp.cost.Vu = np.eye(5)[:, 4:]
    ocp.cost.Vx_e = np.eye(4)
    ocp.cost.yref = np.zeros(5)
    ocp.cost.yref_e = np.zeros(4)
    ocp.constraints.x0 = np.array([0.0, 0.2, 0.0, 0.0])

    ocp.solver_options.N_horizon = 20
    ocp.solver_options.tf = 1.0
    ocp.solver_options.integrator_type = integrator_type
    ocp.solver_options.nlp_solver_type = 'SQP_RTI'
    ocp.code_gen_options.json_file = f'{model.name}.json'
    return AcadosOcpSolver(ocp, verbose=False)


@pytest.mark.parametrize('split_phases', [False, True])
@pytest.mark.parametrize('integrator_type', ['ERK', 'IRK'])
def test_integrator_timings_do_not_accumulate(integrator_type, split_phases):
    """Timings refer to one RTI step: the integrator runs within the linearization."""
    solver = create_solver(integrator_type, split_phases)
    fields = ['time_lin', 'time_sim', 'time_sim_ad', 'time_sim_la']
    times = []
    for _ in range(100):
        for phase in ([1, 2] if split_phases else [0]):
            solver.options_set('rti_phase', phase)
            status = solver.solve()
            # the preparation keeps the previous status, ACADOS_READY = 5 at first
            assert status == 0 or (phase == 1 and status == 5)
        times.append([float(solver.get_stats(field)) for field in fields])

    time_lin, time_sim, time_ad, time_la = np.sum(times, axis=0)
    assert time_ad > 0
    # 10% for the resolution of the timer
    assert time_sim < 1.1 * time_lin
    assert time_ad + time_la < 1.1 * time_sim
