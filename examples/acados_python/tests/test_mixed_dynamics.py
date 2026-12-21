#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import copy
import warnings

import casadi as ca
import numpy as np

from acados_template import AcadosModel, AcadosOcp, AcadosMultiphaseOcp, AcadosOcpDims, AcadosOcpSolver
from acados_template.gnsf import detect_gnsf_structure


def f_cont(x_cont, u):
    return ca.vertcat(x_cont[1], u - 1.*x_cont[1]**2)


def test_mixed_dynamics_continuous_input_dimension_tracks_discrete_state_dependency():
    for depends_on_discrete_state, expected_nu_cont in ((False, 1), (True, 2)):
        iterates = {}
        for integrator_type in ("IRK_WITH_DISCRETE", "GNSF_WITH_DISCRETE"):
            model = AcadosModel()
            model.name = f"mixed_dynamics_{integrator_type.lower()}_{depends_on_discrete_state}"
            model.x = ca.SX.sym("x", 2)
            model.xdot = ca.SX.sym("xdot", 1)
            model.u = ca.SX.sym("u", 1)
            continuous_dynamics = model.x[1] + model.u[0]
            if depends_on_discrete_state:
                continuous_dynamics += model.x[0]
            model.f_impl_expr = continuous_dynamics - model.xdot
            model.disc_dyn_expr = model.x[0] + model.u[0]

            ocp = AcadosOcp()
            ocp.model = model
            ocp.solver_options.N_horizon = 5
            ocp.solver_options.tf = 1.0
            ocp.solver_options.integrator_type = integrator_type
            ocp.solver_options.nlp_solver_type = "SQP"
            ocp.solver_options.hessian_approx = "GAUSS_NEWTON"
            ocp.solver_options.sim_method_num_stages = 4
            ocp.solver_options.sim_method_num_steps = 2

            ocp.cost.cost_type = "LINEAR_LS"
            ocp.cost.Vx = np.array([[1.0, 0.0], [0.0, 1.0], [0.0, 0.0]])
            ocp.cost.Vu = np.array([[0.0], [0.0], [1.0]])
            ocp.cost.W = np.diag([1.0, 1.0, 0.1])
            ocp.cost.yref = np.zeros(3)
            ocp.cost.cost_type_e = "LINEAR_LS"
            ocp.cost.Vx_e = np.eye(2)
            ocp.cost.W_e = np.eye(2)
            ocp.cost.yref_e = np.zeros(2)
            ocp.constraints.x0 = np.array([1.0, -0.5])

            solver = AcadosOcpSolver(ocp, verbose=False)
            assert solver.ocp.dims.nu_cont == expected_nu_cont
            if integrator_type == "GNSF_WITH_DISCRETE":
                expected_gnsf_nu = expected_nu_cont
                assert solver.ocp.model.gnsf_model.u.shape[0] == expected_gnsf_nu

            status = solver.solve()
            assert status == 0, f"{integrator_type} returned status {status}"
            iterates[integrator_type] = solver.get_iterate()

        assert iterates["IRK_WITH_DISCRETE"].allclose(iterates["GNSF_WITH_DISCRETE"]), \
            f"IRK_WITH_DISCRETE and GNSF_WITH_DISCRETE iterates differ for discrete-state dependency={depends_on_discrete_state}."


def test_mixed_dynamics_continuous_inputs_are_shortest_discrete_state_prefix():
    """
    The continuous dynamics get (u, x_discr[:k]) as controls, with the shortest prefix x_discr[:k]
    that contains all discrete states they depend on, see https://github.com/acados/acados/issues/2041
    """
    nx_discr = 3
    # index of the discrete state the continuous dynamics depend on -> expected nu_cont
    for discrete_state_index, expected_nu_cont in ((None, 1), (0, 2), (1, 3), (2, 4)):
        iterates = {}
        for integrator_type in ("IRK_WITH_DISCRETE", "GNSF_WITH_DISCRETE"):
            model = AcadosModel()
            model.name = f"mixed_dynamics_prefix_{integrator_type.lower()}_{discrete_state_index}"
            model.x = ca.SX.sym("x", nx_discr + 2)
            model.xdot = ca.SX.sym("xdot", 2)
            model.u = ca.SX.sym("u", 1)
            x_cont = model.x[nx_discr:]
            f_expl = f_cont(x_cont, model.u[0])
            if discrete_state_index is not None:
                f_expl[1] += 0.5 * model.x[discrete_state_index]
            model.f_impl_expr = f_expl - model.xdot
            model.disc_dyn_expr = ca.vertcat(model.x[0] + model.u[0], 0.5 * model.x[1] + model.x[0], model.x[2] - model.x[1])

            ocp = AcadosOcp()
            ocp.model = model
            ocp.solver_options.N_horizon = 5
            ocp.solver_options.tf = 1.0
            ocp.solver_options.integrator_type = integrator_type
            ocp.solver_options.nlp_solver_type = "SQP"
            ocp.solver_options.hessian_approx = "GAUSS_NEWTON"
            ocp.solver_options.sim_method_num_stages = 4
            ocp.solver_options.sim_method_num_steps = 2

            nx = nx_discr + 2
            ocp.cost.cost_type = "LINEAR_LS"
            ocp.cost.Vx = np.vstack((np.eye(nx), np.zeros((1, nx))))
            ocp.cost.Vu = np.vstack((np.zeros((nx, 1)), np.eye(1)))
            ocp.cost.W = np.diag([1.0] * nx + [0.1])
            ocp.cost.yref = np.zeros(nx + 1)
            ocp.cost.cost_type_e = "LINEAR_LS"
            ocp.cost.Vx_e = np.eye(nx)
            ocp.cost.W_e = np.eye(nx)
            ocp.cost.yref_e = np.zeros(nx)
            ocp.constraints.x0 = np.array([1.0, -0.5, 0.3, 0.2, -0.1])

            solver = AcadosOcpSolver(ocp, verbose=False)
            assert solver.ocp.dims.nu_cont == expected_nu_cont, \
                f"expected nu_cont = {expected_nu_cont}, got {solver.ocp.dims.nu_cont}"
            if integrator_type == "GNSF_WITH_DISCRETE":
                assert solver.ocp.model.gnsf_model.u.shape[0] == expected_nu_cont

            status = solver.solve()
            assert status == 0, f"{integrator_type} returned status {status}"
            iterates[integrator_type] = solver.get_iterate()

        assert iterates["IRK_WITH_DISCRETE"].allclose(iterates["GNSF_WITH_DISCRETE"]), \
            f"IRK_WITH_DISCRETE and GNSF_WITH_DISCRETE iterates differ for discrete state index {discrete_state_index}."


def test_mixed_dynamics_user_supplied_gnsf_model():
    """
    A gnsf_model provided together with f_impl_expr determines nu_cont: it may use more discrete states
    than necessary, but not fewer than f_impl_expr depends on.
    """
    nx_discr, nx_cont, nu = 3, 2, 1
    nx = nx_discr + nx_cont

    def create_ocp(n_discr_gnsf):
        # the continuous dynamics depend on the first two discrete states
        model = AcadosModel()
        model.name = f"mixed_dynamics_user_gnsf_{n_discr_gnsf}"
        model.x = ca.SX.sym("x", nx)
        model.xdot = ca.SX.sym("xdot", nx_cont)
        model.u = ca.SX.sym("u", nu)
        f_expl = f_cont(model.x[nx_discr:], model.u[0])
        f_expl[1] += 0.5 * model.x[1]
        model.f_impl_expr = f_expl - model.xdot
        model.disc_dyn_expr = ca.vertcat(model.x[0] + model.u[0], 0.5 * model.x[1] + model.x[0], model.x[2] - model.x[1])

        if n_discr_gnsf is not None:
            model_gnsf = copy.copy(model)
            dims_gnsf = AcadosOcpDims()
            model_gnsf.make_consistent(dims_gnsf, mixed_dynamics=True)
            model_gnsf.x = model.x[nx_discr:]
            model_gnsf.u = ca.vertcat(model.u, model.x[:n_discr_gnsf])
            dims_gnsf.nx = nx_cont
            dims_gnsf.nu = nu + n_discr_gnsf
            detect_gnsf_structure(model_gnsf, dims_gnsf)
            model.gnsf_model = model_gnsf.gnsf_model

        ocp = AcadosOcp()
        ocp.model = model
        ocp.solver_options.N_horizon = 5
        ocp.solver_options.tf = 1.0
        ocp.solver_options.integrator_type = "GNSF_WITH_DISCRETE"
        ocp.solver_options.nlp_solver_type = "SQP"
        ocp.cost.cost_type = "LINEAR_LS"
        ocp.cost.Vx = np.eye(nx + nu)[:, :nx]
        ocp.cost.Vu = np.eye(nx + nu)[:, nx:]
        ocp.cost.W = np.eye(nx + nu)
        ocp.cost.yref = np.zeros(nx + nu)
        ocp.cost.cost_type_e = "LINEAR_LS"
        ocp.cost.Vx_e = np.eye(nx)
        ocp.cost.W_e = np.eye(nx)
        ocp.cost.yref_e = np.zeros(nx)
        ocp.constraints.x0 = np.array([1.0, -0.5, 0.3, 0.2, -0.1])
        return ocp

    # None: gnsf_model is detected automatically, 2: shortest prefix, 3: all discrete states
    iterates = []
    for n_discr_gnsf, expected_nu_cont in ((None, 3), (2, 3), (3, 4)):
        solver = AcadosOcpSolver(create_ocp(n_discr_gnsf), verbose=False)
        assert solver.ocp.dims.nu_cont == expected_nu_cont
        status = solver.solve()
        assert status == 0, f"solver returned status {status} for n_discr_gnsf = {n_discr_gnsf}"
        iterates.append(solver.get_iterate())

    for iterate in iterates[1:]:
        assert iterates[0].allclose(iterate)

    # gnsf_model misses a discrete state that f_impl_expr depends on.
    # The model is taken without the dependency on x[1], as the detection would reject it otherwise.
    ocp = create_ocp(None)
    model_gnsf = copy.copy(ocp.model)
    model_gnsf.f_impl_expr = ca.substitute(ocp.model.f_impl_expr, ocp.model.x[1], 0)
    dims_gnsf = AcadosOcpDims()
    model_gnsf.make_consistent(dims_gnsf, mixed_dynamics=True)
    model_gnsf.x = ocp.model.x[nx_discr:]
    dims_gnsf.nx = nx_cont
    detect_gnsf_structure(model_gnsf, dims_gnsf)
    ocp.model.gnsf_model = model_gnsf.gnsf_model
    try:
        ocp.model.make_consistent(AcadosOcpDims(), mixed_dynamics=True)
    except ValueError as exc:
        assert "gnsf_model.u must contain" in str(exc)
    else:
        raise AssertionError("gnsf_model with missing discrete-state input was accepted")


def test_mixed_dynamics_dependency_detection_supports_mx():
    model = AcadosModel()
    model.name = "mixed_dynamics_mx_dependency"
    model.x = ca.MX.sym("x", 3)
    model.xdot = ca.MX.sym("xdot", 2)
    model.u = ca.MX.sym("u", 1)
    model.f_impl_expr = ca.vertcat(model.x[0] + model.u[0] - model.xdot[0],
                                   model.x[1] + model.xdot[1])
    model.disc_dyn_expr = model.x[:1]

    dims = AcadosOcpDims()
    model.make_consistent(dims, mixed_dynamics=True)

    assert dims.nu_cont == 2


def test_mixed_dynamics_dimension_check_precedes_mx_dependency_analysis():
    model = AcadosModel()
    model.name = "mixed_dynamics_invalid_dimensions"
    model.x = ca.MX.sym("x", 3)
    model.xdot = ca.MX.sym("xdot", 1)
    model.u = ca.MX.sym("u", 1)
    model.f_impl_expr = model.x[0] + model.u[0] - model.xdot[0]
    model.disc_dyn_expr = model.x[:1]

    try:
        model.make_consistent(AcadosOcpDims(), mixed_dynamics=True)
    except ValueError as exc:
        assert "nx_discr + nx_cont must match nx" in str(exc)
    else:
        raise AssertionError("invalid mixed-dynamics dimensions were accepted")


def test_mixed_dynamics_with_only_discrete_states_needs_no_implicit_model():
    model = AcadosModel()
    model.name = "mixed_dynamics_fully_discrete"
    model.x = ca.SX.sym("x", 2)
    model.u = ca.SX.sym("u", 1)
    model.disc_dyn_expr = ca.vertcat(model.x[0] + model.u[0], model.x[1])

    dims = AcadosOcpDims()
    model.make_consistent(dims, mixed_dynamics=True)

    assert dims.nx_cont == 0
    assert dims.nu_cont == dims.nu

def test_mixed_dynamics_exact_hessian_with_non_square_control_state_block():
    model = AcadosModel()
    model.name = "mixed_dynamics_exact_hess_non_square"
    model.x = ca.SX.sym("x", 5)
    model.xdot = ca.SX.sym("xdot", 2)
    model.u = ca.SX.sym("u", 2)
    model.f_impl_expr = ca.vertcat(
        model.x[0] * model.u[0] + model.x[1] * model.u[1] - model.xdot[0],
        model.x[0] * model.u[1] + model.x[2] * model.u[0] - model.xdot[1],
    )
    model.disc_dyn_expr = model.x[:3]

    ocp = AcadosOcp()
    ocp.model = model
    ocp.solver_options.N_horizon = 1
    ocp.solver_options.tf = 1.0
    ocp.solver_options.integrator_type = "IRK_WITH_DISCRETE"
    ocp.solver_options.nlp_solver_type = "SQP"
    ocp.solver_options.hessian_approx = "EXACT"
    ocp.solver_options.sim_method_num_stages = 4
    ocp.solver_options.sim_method_num_steps = 1

    ocp.cost.cost_type = "LINEAR_LS"
    ocp.cost.Vx = np.vstack((np.eye(5), np.zeros((2, 5))))
    ocp.cost.Vu = np.vstack((np.zeros((5, 2)), np.eye(2)))
    ocp.cost.W = np.eye(7)
    ocp.cost.yref = np.zeros(7)
    ocp.cost.cost_type_e = "LINEAR_LS"
    ocp.cost.Vx_e = np.eye(5)
    ocp.cost.W_e = np.eye(5)
    ocp.cost.yref_e = np.zeros(5)
    ocp.constraints.x0 = np.ones(5)

    solver = AcadosOcpSolver(ocp, verbose=False)
    assert solver.ocp.dims.nu_cont == 5
    solver.set_flat("pi", np.array([0.0, 0.0, 0.0, 1.3, -0.7]))
    solver.options_set("nlp_solver_max_iter", 1)
    status = solver.solve()
    assert status in (0, 2), f"mixed dynamics solver returned status {status}"

    # For T=1, the continuous transition has the same mixed x_discr/u
    # Hessian as its right-hand side. The linear least-squares cost adds
    # no cross terms, so this block is an independent exact oracle.
    expected_S_discrete = np.array([
        [1.3, 0.0, -0.7],
        [-0.7, 1.3, 0.0],
    ])
    np.testing.assert_allclose(solver.get_last_qp()["S_0"][:, :3], expected_S_discrete, atol=1e-10)


def test_reformulate_with_history_augmented_states_first():
    for symbol_type in (ca.SX, ca.MX):
        ocp = AcadosOcp()
        ocp.solver_options.integrator_type = "DISCRETE"
        model = ocp.model
        model.x = symbol_type.sym("x", 2)
        model.u = symbol_type.sym("u", 1)
        model.disc_dyn_expr = ca.vertcat(model.x[0] + model.u[0], model.x[1] + 2)

        x_blocks, u_blocks = ocp.reformulate_with_history(N_x_history=1, N_u_history=2)
        history = ca.Function(f"history_{symbol_type.__name__}", [model.x], [ca.vertcat(*x_blocks, *u_blocks)])
        step = ca.Function(f"step_{symbol_type.__name__}", [model.x, model.u], [model.disc_dyn_expr])

        x_aug = [10, 11, 20, 21, 30, 31]
        assert np.array_equal(np.asarray(history(x_aug)).reshape(-1), [10, 11, 20, 21])
        assert np.array_equal(np.asarray(step(x_aug, [3])).reshape(-1), [30, 31, 3, 20, 33, 33])


def test_reformulate_with_history_labels_match_augmented_state():
    for u_labels, expected_u_hist_labels in ((["a", "b"], ["b_prev1", "b_prev2"]), (None, ["u1_prev1", "u1_prev2"])):
        ocp = AcadosOcp()
        ocp.solver_options.integrator_type = "DISCRETE"
        ocp.model.x = ca.SX.sym("x", 2)
        ocp.model.u = ca.SX.sym("u", 2)
        ocp.model.disc_dyn_expr = ocp.model.x + ocp.model.u
        ocp.model.x_labels = ["p", "v"]
        if u_labels is not None:
            ocp.model.u_labels = u_labels

        ocp.reformulate_with_history(N_x_history=1, N_u_history=2, idxu=np.array([1]))
        # same order as the augmented state: state history, control history, original state
        assert ocp.model.x_labels == ["p_prev1", "v_prev1"] + expected_u_hist_labels + ["p", "v"]


def test_reformulate_with_history_overrides_disc_dyn_expr_with_warning():
    ocp = AcadosOcp()
    ocp.solver_options.integrator_type = "IRK"
    model = ocp.model
    model.x = ca.SX.sym("x", 2)
    model.xdot = ca.SX.sym("xdot", 2)
    model.u = ca.SX.sym("u", 1)
    model.f_impl_expr = f_cont(model.x, model.u[0]) - model.xdot
    model.disc_dyn_expr = 2 * model.x

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        ocp.reformulate_with_history(N_u_history=1)

    assert any("override non-empty model.disc_dyn_expr" in str(w.message) for w in caught)
    assert ocp.solver_options.integrator_type == "IRK_WITH_DISCRETE"
    # only the control history is discrete
    assert model.disc_dyn_expr.shape == (1, 1)
    assert ca.is_equal(model.disc_dyn_expr[0], model.u[0])


def test_multiphase_with_two_mixed_dynamics_phases():
    """
    Two phases with mixed dynamics and different nu_cont, comparing IRK_WITH_DISCRETE and GNSF_WITH_DISCRETE.
    """
    nx, nu = 4, 1
    N_list = [2, 3]
    iterates = []
    for integrator_types in (["IRK_WITH_DISCRETE", "IRK_WITH_DISCRETE"],
                             ["GNSF_WITH_DISCRETE", "GNSF_WITH_DISCRETE"],
                             ["IRK_WITH_DISCRETE", "GNSF_WITH_DISCRETE"]):
        mocp = AcadosMultiphaseOcp(N_list=N_list)
        for phase_idx in range(2):
            model = AcadosModel()
            model.name = f"two_mixed_phases_{phase_idx}"
            model.x = ca.SX.sym("x", nx)
            model.xdot = ca.SX.sym("xdot", 2)
            model.u = ca.SX.sym("u", nu)
            f_expl = f_cont(model.x[2:], model.u[0])
            f_expl[1] += 0.5 * model.x[phase_idx]
            model.f_impl_expr = f_expl - model.xdot
            model.disc_dyn_expr = ca.vertcat(model.u[0], model.x[0])

            ocp = AcadosOcp()
            ocp.model = model
            ocp.cost.cost_type = "LINEAR_LS"
            ocp.cost.Vx = np.eye(nx + nu)[:, :nx]
            ocp.cost.Vu = np.eye(nx + nu)[:, nx:]
            ocp.cost.W = np.eye(nx + nu)
            ocp.cost.yref = np.zeros(nx + nu)
            ocp.cost.cost_type_e = "LINEAR_LS"
            ocp.cost.Vx_e = np.eye(nx)
            ocp.cost.W_e = np.eye(nx)
            ocp.cost.yref_e = np.zeros(nx)
            if phase_idx == 0:
                ocp.constraints.x0 = np.array([1.0, -0.5, 0.2, -0.1])
            mocp.set_phase(ocp, phase_idx)

        mocp.solver_options.tf = 1.0
        mocp.solver_options.nlp_solver_type = "SQP"
        mocp.solver_options.sim_method_num_stages = 4
        mocp.solver_options.sim_method_num_steps = 2
        mocp.mocp_opts.integrator_type = integrator_types

        solver = AcadosOcpSolver(mocp, verbose=False)
        assert [dims.nu_cont for dims in mocp.phases_dims] == [2, 3]
        status = solver.solve()
        assert status == 0, f"{integrator_types} returned status {status}"
        iterates.append(solver.get_iterate())

    for iterate in iterates[1:]:
        assert iterates[0].allclose(iterate)


def test_double_integrator_control_history(integrator_type, hess_approx):
    nx = 4
    nu = 1
    N_horizon = 10
    tf = 1.0
    max_deviation = 0.1
    dt = tf / N_horizon

    model = AcadosModel()
    model.name = f"double_integrator_control_history_{integrator_type.lower()}"
    model.x = ca.SX.sym("x", nx)
    model.u = ca.SX.sym("u", nu)

    last_u = model.x[0]

    if integrator_type == "DISCRETE":
        x_cont = model.x[2:]

        num_steps = 2
        dt_step = dt / num_steps
        x_cont_next = x_cont
        for _ in range(num_steps):
            k1 = f_cont(x_cont_next, model.u[0])
            k2 = f_cont(x_cont_next + 0.5 * dt_step * k1, model.u[0])
            k3 = f_cont(x_cont_next + 0.5 * dt_step * k2, model.u[0])
            k4 = f_cont(x_cont_next + dt_step * k3, model.u[0])
            x_cont_next += dt_step / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        model.disc_dyn_expr = ca.vertcat(model.u[0],
                                         last_u,
                                         x_cont_next)
    else:
        nx_cont = 2
        model.xdot = ca.SX.sym("xdot", nx_cont)
        model.f_impl_expr = f_cont(model.x[2:], model.u) - model.xdot
        model.disc_dyn_expr = ca.vertcat(model.u[0], last_u)

    ocp = AcadosOcp()
    ocp.model = model
    ocp.solver_options.N_horizon = N_horizon
    ocp.solver_options.tf = tf
    ocp.solver_options.integrator_type = integrator_type
    ocp.solver_options.sim_method_num_stages = 4
    ocp.solver_options.sim_method_num_steps = 2
    ocp.solver_options.nlp_solver_type = "SQP"
    ocp.solver_options.hessian_approx = hess_approx
    ocp.solver_options.collocation_type = 'EXPLICIT_RUNGE_KUTTA'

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

    ocp.constraints.x0 = np.ones(nx)
    ocp.constraints.C = np.array([
        [-1.0, 0.0, 0.0, 0.0],
        [0.0, -1.0, 0.0, 0.0],
    ])
    ocp.constraints.D = np.ones((2, nu))
    ocp.constraints.lg = -max_deviation * np.ones(2)
    ocp.constraints.ug = max_deviation * np.ones(2)

    solver = AcadosOcpSolver(ocp, verbose=False)

    if integrator_type in ("IRK_WITH_DISCRETE", "GNSF_WITH_DISCRETE"):
        assert solver.ocp.dims.nu_cont == nu
        if integrator_type == "GNSF_WITH_DISCRETE":
            assert solver.ocp.model.gnsf_model.u.shape[0] == nu

    # initializat at nonzero values to test exact Hessian
    solver.set_flat("u", 0.01*np.ones((nu*N_horizon)))
    solver.set_flat("x", 0.01*np.ones((nx*(N_horizon+1))))
    solver.set_flat("pi", 0.01*np.ones((nx*N_horizon)))

    solver.options_set("nlp_solver_max_iter", 1)
    status = solver.solve()
    first_qp = solver.get_last_qp()

    solver.options_set("nlp_solver_max_iter", 10)
    status = solver.solve()
    assert status == 0, f"{integrator_type} returned status {status}"

    iterate = solver.get_iterate()
    states = np.asarray(iterate.x)
    controls = np.asarray(iterate.u).reshape(-1)

    deviations = controls[:, None] - states[:-1, :2]
    assert np.max(np.abs(deviations)) <= max_deviation + 1e-7
    assert np.any(np.isclose(np.abs(deviations), max_deviation, atol=1e-5))

    return iterate, first_qp


def test_double_integrator_control_history_multiphase(hess_approx):
    nx = 4
    nu = 1
    N_list = [5, 5]
    N_horizon = sum(N_list)
    tf = 1.0
    max_deviation = 0.1
    dt = tf / N_horizon

    mocp = AcadosMultiphaseOcp(N_list=N_list)

    for phase_idx, integrator_type in enumerate(["DISCRETE", "IRK_WITH_DISCRETE"]):
        model = AcadosModel()
        model.name = f"double_integrator_control_history_phase_{phase_idx}"
        model.x = ca.SX.sym(f"x_{phase_idx}", nx)
        model.u = ca.SX.sym(f"u_{phase_idx}", nu)

        if integrator_type == "DISCRETE":
            x_cont = model.x[2:]
            num_steps = 2
            dt_step = dt / num_steps
            x_cont_next = x_cont
            for _ in range(num_steps):
                k1 = f_cont(x_cont_next, model.u[0])
                k2 = f_cont(x_cont_next + 0.5 * dt_step * k1, model.u[0])
                k3 = f_cont(x_cont_next + 0.5 * dt_step * k2, model.u[0])
                k4 = f_cont(x_cont_next + dt_step * k3, model.u[0])
                x_cont_next += dt_step / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
            model.disc_dyn_expr = ca.vertcat(model.u[0], model.x[0], x_cont_next)
        else:
            model.xdot = ca.SX.sym(f"xdot_{phase_idx}", 2)
            model.f_impl_expr = f_cont(model.x[2:], model.u) - model.xdot
            model.disc_dyn_expr = ca.vertcat(model.u[0], model.x[0])

        ocp = AcadosOcp()
        ocp.model = model
        ocp.solver_options.N_horizon = N_list[phase_idx]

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

        if phase_idx == 0:
            ocp.constraints.x0 = np.ones(nx)
        ocp.constraints.C = np.array([
            [-1.0, 0.0, 0.0, 0.0],
            [0.0, -1.0, 0.0, 0.0],
        ])
        ocp.constraints.D = np.ones((2, nu))
        ocp.constraints.lg = -max_deviation * np.ones(2)
        ocp.constraints.ug = max_deviation * np.ones(2)

        mocp.set_phase(ocp, phase_idx)

    mocp.solver_options.tf = tf
    mocp.solver_options.nlp_solver_type = "SQP"
    mocp.solver_options.hessian_approx = hess_approx
    mocp.solver_options.sim_method_num_stages = 4
    mocp.solver_options.sim_method_num_steps = 2
    mocp.solver_options.collocation_type = "EXPLICIT_RUNGE_KUTTA"
    mocp.mocp_opts.integrator_type = ["DISCRETE", "IRK_WITH_DISCRETE"]

    solver = AcadosOcpSolver(mocp, verbose=False)
    solver.set_flat("u", 0.01 * np.ones(nu * N_horizon))
    solver.set_flat("x", 0.01 * np.ones(nx * (N_horizon + 1)))
    solver.set_flat("pi", 0.01 * np.ones(nx * N_horizon))

    solver.options_set("nlp_solver_max_iter", 1)
    solver.solve()
    first_qp = solver.get_last_qp()

    solver.options_set("nlp_solver_max_iter", 10)
    status = solver.solve()
    assert status == 0, f"multiphase returned status {status}"

    iterate = solver.get_iterate()
    states = np.asarray(iterate.x)
    controls = np.asarray(iterate.u).reshape(-1)
    deviations = controls[:, None] - states[:-1, :2]
    assert np.max(np.abs(deviations)) <= max_deviation + 1e-7
    assert np.any(np.isclose(np.abs(deviations), max_deviation, atol=1e-5))

    return iterate, first_qp


if __name__ == "__main__":

    test_mixed_dynamics_continuous_input_dimension_tracks_discrete_state_dependency()
    test_mixed_dynamics_continuous_inputs_are_shortest_discrete_state_prefix()
    test_mixed_dynamics_user_supplied_gnsf_model()
    test_mixed_dynamics_dependency_detection_supports_mx()
    test_mixed_dynamics_dimension_check_precedes_mx_dependency_analysis()
    test_mixed_dynamics_exact_hessian_with_non_square_control_state_block()
    test_mixed_dynamics_with_only_discrete_states_needs_no_implicit_model()
    test_reformulate_with_history_augmented_states_first()
    test_reformulate_with_history_labels_match_augmented_state()
    test_reformulate_with_history_overrides_disc_dyn_expr_with_warning()
    test_multiphase_with_two_mixed_dynamics_phases()

    for hess_approx in ["GAUSS_NEWTON", "EXACT"]:
        iterate_ref, qp_ref = test_double_integrator_control_history(integrator_type = "DISCRETE", hess_approx=hess_approx)
        iterate_1, qp_1 = test_double_integrator_control_history(integrator_type = "IRK_WITH_DISCRETE", hess_approx=hess_approx)
        iterate_mocp, qp_mocp = test_double_integrator_control_history_multiphase(hess_approx)

        assert iterate_ref.allclose(iterate_1), f"IRK_WITH_DISCRETE with {hess_approx} Hessian does not match reference solution."
        assert iterate_ref.allclose(iterate_mocp), f"multiphase with {hess_approx} Hessian does not match reference solution."

        if hess_approx != "EXACT":
            iterate_2, qp_2 = test_double_integrator_control_history(integrator_type = "GNSF_WITH_DISCRETE", hess_approx=hess_approx)
            assert iterate_ref.allclose(iterate_2), f"GNSF_WITH_DISCRETE with {hess_approx} Hessian does not match reference solution."

        for k in qp_ref.keys():
            v_ref = qp_ref[k]
            v_1 = qp_1[k]
            if not np.allclose(v_ref, v_1):
                print(f"{k}: \n{v_ref}\n{v_1}")

                assert np.allclose(v_ref, v_1)

            v_mocp = qp_mocp[k]
            if not np.allclose(v_ref, v_mocp):
                print(f"{k}: \n{v_ref}\n{v_mocp}")

                assert np.allclose(v_ref, v_mocp)

            if hess_approx != "EXACT":
                v_2 = qp_2[k]
                if not np.allclose(v_ref, v_2):
                    print(f"{k}: \n{v_ref}\n{v_2}")

                assert np.allclose(v_ref, v_2)
