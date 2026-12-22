#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Closed-loop NMPC (swing-up of a pendulum with SQP_RTI): DAQP has to give the same trajectories as HPIPM.

from test_paths import add_example_paths

add_example_paths()

import numpy as np
import pytest
from casadi import vertcat
from acados_template import AcadosOcp, AcadosOcpSolver, AcadosSim, AcadosSimSolver
from pendulum_model import export_pendulum_ode_model

X0 = np.array([0.0, np.pi, 0.0, 0.0])
FMAX = 80.0
VMAX = 5.0
N_SIM = 100
TOL = 1e-5


def create_ocp(qp_solver: str) -> AcadosOcp:
    ocp = AcadosOcp()
    ocp.model = export_pendulum_ode_model()
    ocp.model.name = f'pendulum_{qp_solver.lower()}'

    ocp.cost.cost_type = 'NONLINEAR_LS'
    ocp.cost.cost_type_e = 'NONLINEAR_LS'
    ocp.model.cost_y_expr = vertcat(ocp.model.x, ocp.model.u)
    ocp.model.cost_y_expr_e = ocp.model.x
    ocp.cost.W = 2*np.diag([1e3, 1e3, 1e-2, 1e-2, 1e-2])
    ocp.cost.W_e = 2*np.diag([1e3, 1e3, 1e-2, 1e-2])
    ocp.cost.yref = np.zeros((5,))
    ocp.cost.yref_e = np.zeros((4,))

    ocp.constraints.x0 = X0
    ocp.constraints.idxbu = np.array([0])
    ocp.constraints.lbu = np.array([-FMAX])
    ocp.constraints.ubu = np.array([FMAX])
    ocp.constraints.idxbx = np.array([2])
    ocp.constraints.lbx = np.array([-VMAX])
    ocp.constraints.ubx = np.array([VMAX])

    ocp.solver_options.N_horizon = 40
    ocp.solver_options.tf = 0.8
    ocp.solver_options.nlp_solver_type = 'SQP_RTI'
    ocp.solver_options.qp_solver = qp_solver
    ocp.solver_options.qp_tol = 1e-9
    ocp.code_gen_options.code_export_directory = f'c_generated_code_{qp_solver.lower()}'
    return ocp


def simulate(qp_solver: str, integrator: AcadosSimSolver):
    solver = AcadosOcpSolver(create_ocp(qp_solver), verbose=False)
    x_traj = [X0]
    u_traj = []
    for _ in range(N_SIM):
        u_traj.append(solver.solve_for_x0(x_traj[-1]))
        x_traj.append(integrator.simulate(x=x_traj[-1], u=u_traj[-1]))
    return np.array(x_traj), np.array(u_traj)


@pytest.fixture(scope="module")
def integrator():
    return AcadosSimSolver(AcadosSim.from_ocp(create_ocp('PARTIAL_CONDENSING_HPIPM')), verbose=False)


@pytest.fixture(scope="module")
def reference(integrator):
    x_ref, u_ref = simulate('PARTIAL_CONDENSING_HPIPM', integrator)

    # make sure that the comparison is meaningful
    assert np.max(np.abs(u_ref)) > FMAX - 1e-3, "input bounds are never active"
    assert np.max(np.abs(x_ref[:, 2])) > VMAX - 1e-2, "velocity bounds are never active"
    assert np.max(np.abs(x_ref[-1])) < 0.1, "pendulum is not stabilized"
    return x_ref, u_ref


@pytest.mark.parametrize("qp_solver", ['PARTIAL_CONDENSING_DAQP', 'FULL_CONDENSING_DAQP'])
def test_closed_loop_matches_hpipm(qp_solver, integrator, reference):
    x_ref, u_ref = reference
    x_traj, u_traj = simulate(qp_solver, integrator)
    diff_x, diff_u = np.max(np.abs(x_traj - x_ref)), np.max(np.abs(u_traj - u_ref))
    print(f"{qp_solver}: max difference to HPIPM: x {diff_x:.1e}, u {diff_u:.1e}")
    assert diff_x < TOL and diff_u < TOL * FMAX, f"closed loop with {qp_solver} differs from HPIPM"


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
