#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# Gradient of the optimal value function wrt. p_global for a multi-phase OCP, compared against finite differences.
import copy

import numpy as np
import pytest

from acados_template import AcadosMultiphaseOcp, AcadosOcpSolver, ocp_get_default_cmake_builder
from sensitivity_utils import export_parametric_ocp

N_HORIZON = 50
T_HORIZON = 2.0
X0 = np.array([0.0, np.pi / 2, 0.0, 0.0])
F_MAX = 80.0
P_NOMINAL = 1.0


def create_mocp_solver(use_cmake: bool) -> AcadosOcpSolver:
    ocp_0 = export_parametric_ocp(x0=X0, N_horizon=N_HORIZON, T_horizon=T_HORIZON, Fmax=F_MAX, qp_solver_ric_alg=1)
    ocp_1 = copy.deepcopy(ocp_0)
    ocp_1.model.substitute(ocp_1.model.p_global, ocp_0.model.p_global)

    mocp = AcadosMultiphaseOcp([N_HORIZON // 2, N_HORIZON // 2])
    mocp.set_phase(ocp_0, 0)
    mocp.set_phase(ocp_1, 1)

    mocp.name = f"value_gradient_mocp_{'cmake' if use_cmake else 'make'}"
    mocp.solver_options.tf = T_HORIZON
    mocp.solver_options.N_horizon = N_HORIZON
    mocp.code_gen_options.with_value_sens_wrt_params = True
    mocp.p_global_values = np.array([P_NOMINAL])
    mocp.mocp_opts.integrator_type = ["DISCRETE", "DISCRETE"]

    cmake_builder = ocp_get_default_cmake_builder() if use_cmake else None
    return AcadosOcpSolver(mocp, cmake_builder=cmake_builder, verbose=False)


@pytest.mark.parametrize("use_cmake", [False, True])
def test_value_gradient_mocp(use_cmake):
    ocp_solver = create_mocp_solver(use_cmake)

    delta_p = 0.002
    p_test = np.arange(P_NOMINAL - 0.5, P_NOMINAL + 0.5, delta_p)
    optimal_value = np.zeros(p_test.shape)
    optimal_value_grad = np.zeros(p_test.shape)

    for i, p in enumerate(p_test):
        ocp_solver.set_p_global_and_precompute_dependencies(np.array([p]))
        ocp_solver.solve_for_x0(X0)
        optimal_value[i] = ocp_solver.get_cost()
        optimal_value_grad[i] = ocp_solver.eval_and_get_optimal_value_gradient("p_global").item()

    optimal_value_grad_via_fd = np.gradient(optimal_value, delta_p)
    mean_rel_diff = np.mean(np.abs(optimal_value_grad - optimal_value_grad_via_fd) / np.abs(optimal_value_grad_via_fd))

    test_tol = 1e-2
    assert mean_rel_diff <= test_tol, f"mean relative difference between acados and FD value gradient {mean_rel_diff} exceeds {test_tol}"
