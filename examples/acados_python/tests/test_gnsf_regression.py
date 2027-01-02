#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import casadi as ca
import numpy as np
from acados_template import AcadosModel, AcadosSim, AcadosSimSolver, GnsfModel



def make_nonlinear_dae(nontrivial_f_lo=False):
    model = AcadosModel()
    x = ca.SX.sym("x", 3)
    xdot = ca.SX.sym("xdot", 3)
    z = ca.SX.sym("z")
    u = ca.SX.sym("u")
    f_lo = ca.vertcat(ca.sin(x[0]), 0) if nontrivial_f_lo else ca.SX.zeros(2, 1)

    model.x = x
    model.xdot = xdot
    model.z = z
    model.u = u
    model.name = "gnsf_regression_nonlinear_dae"
    model.f_impl_expr = ca.vertcat(
        xdot[0] - ca.sin(z),
        z - x[0],
        xdot[1] + 0.3 * x[1] - f_lo[0] - 0.1 * u,
        xdot[2] + 0.2 * x[2] - 0.2 * u,
    )
    model.gnsf_model = GnsfModel(
        x=x,
        xdot=xdot,
        z=z,
        u=u,
        p=model.p,
        p_global=model.p_global,
        y=z,
        uhat=ca.SX.zeros(0, 1),
        phi=ca.sin(z),
        f_LO=f_lo,
        E=np.eye(2),
        A=np.array([[0.0], [1.0]]),
        B=np.zeros((2, 1)),
        C=np.array([[1.0], [0.0]]),
        c=np.zeros(2),
        E_LO=np.eye(2),
        A_LO=np.diag([-0.3, -0.2]),
        B_LO=np.array([[0.1], [0.2]]),
        c_LO=np.zeros((2, 1)),
        idx_perm_x=np.arange(3),
        idx_perm_z=np.arange(1),
    )
    return model


def make_fully_linear_dae(c_lo):
    model = AcadosModel()
    x = ca.SX.sym("x")
    xdot = ca.SX.sym("xdot")
    z = ca.SX.sym("z")
    u = ca.SX.sym("u")

    model.x = x
    model.xdot = xdot
    model.z = z
    model.u = u
    model.name = "gnsf_regression_linear_dae"
    model.f_impl_expr = ca.vertcat(
        xdot + 0.5 * x - 0.3 * u - c_lo[0],
        z - 0.8 * x - 0.2 * u - c_lo[1],
    )
    model.gnsf_model = GnsfModel(
        x=x,
        xdot=xdot,
        z=z,
        u=u,
        p=model.p,
        p_global=model.p_global,
        y=ca.SX.zeros(0, 1),
        uhat=ca.SX.zeros(0, 1),
        phi=ca.SX.zeros(0, 1),
        f_LO=ca.SX.zeros(2, 1),
        E=np.empty((0, 0)),
        A=np.empty((0, 0)),
        B=np.empty((0, 1)),
        C=np.empty((0, 0)),
        c=np.empty(0),
        E_LO=np.eye(2),
        A_LO=np.array([[-0.5], [0.8]]),
        B_LO=np.array([[0.3], [0.2]]),
        c_LO=np.array([[c_lo[0]], [c_lo[1]]]),
        idx_perm_x=np.arange(1),
        idx_perm_z=np.arange(1),
    )
    return model


def create_solver(model, integrator_type):
    sim = AcadosSim()
    sim.model = model
    sim.solver_options.integrator_type = integrator_type
    sim.solver_options.T = 0.1
    sim.solver_options.num_stages = 2
    sim.solver_options.num_steps = 2
    sim.solver_options.newton_iter = 8
    sim.solver_options.newton_tol = 1e-12
    sim.solver_options.sens_forw = True
    sim.solver_options.sens_adj = True
    sim.solver_options.sens_algebraic = True
    sim.solver_options.output_z = True
    return AcadosSimSolver(sim, verbose=False)


def make_fully_linear_dae_2d(c_lo):
    model = AcadosModel()
    x = ca.SX.sym("x", 2)
    xdot = ca.SX.sym("xdot", 2)
    z = ca.SX.sym("z")
    u = ca.SX.sym("u", 2)

    model.x = x
    model.xdot = xdot
    model.z = z
    model.u = u
    model.name = "gnsf_regression_linear_dae_2d"
    model.f_impl_expr = ca.vertcat(
        xdot[0] + 0.5 * x[0] - 0.2 * x[1] - 0.3 * u[0] + 0.1 * u[1] - c_lo[0],
        xdot[1] + 0.1 * x[0] + 0.4 * x[1] - 0.2 * u[0] - 0.5 * u[1] - c_lo[1],
        z - 0.7 * x[0] - 0.3 * x[1] - 0.25 * u[0] + 0.4 * u[1] - c_lo[2],
    )
    model.gnsf_model = GnsfModel(
        x=x,
        xdot=xdot,
        z=z,
        u=u,
        p=model.p,
        p_global=model.p_global,
        y=ca.SX.zeros(0, 1),
        uhat=ca.SX.zeros(0, 1),
        phi=ca.SX.zeros(0, 1),
        f_LO=ca.SX.zeros(3, 1),
        E=np.empty((0, 0)),
        A=np.empty((0, 0)),
        B=np.empty((0, 2)),
        C=np.empty((0, 0)),
        c=np.empty(0),
        E_LO=np.eye(3),
        A_LO=np.array([[-0.5, 0.2], [-0.1, -0.4], [0.7, 0.3]]),
        B_LO=np.array([[0.3, -0.1], [0.2, 0.5], [0.25, -0.4]]),
        c_LO=np.array([[c_lo[0]], [c_lo[1]], [c_lo[2]]]),
        idx_perm_x=np.arange(2),
        idx_perm_z=np.arange(1),
    )
    return model


def solve(solver, x0, u0, seed_adj=None):
    solver.set("x", x0)
    solver.set("u", u0)
    if seed_adj is not None:
        solver.set("seed_adj", seed_adj)
    status = solver.solve()
    assert status == 0, f"{solver.sim.solver_options.integrator_type} returned {status}"
    return {
        "x": solver.get("x"),
        "z": solver.get("z"),
        "S_forw": solver.get("S_forw"),
        "S_adj": solver.get("S_adj"),
        "S_algebraic": solver.get("S_algebraic"),
    }


def test_nonlinear_gnsf_matches_irk():
    gnsf = create_solver(make_nonlinear_dae(), "GNSF")
    irk = create_solver(make_nonlinear_dae(), "IRK")

    x0 = np.array([0.3, -0.4, 0.7])
    u0 = np.array([0.2])
    seed_adj = np.array([1.0, -0.2, 0.3])
    gnsf_result = solve(gnsf, x0, u0, seed_adj)
    irk_result = solve(irk, x0, u0, seed_adj)

    for field in ("x", "z", "S_forw", "S_adj", "S_algebraic"):
        np.testing.assert_allclose(gnsf_result[field], irk_result[field], rtol=2e-8, atol=2e-9,
                                   err_msg=f"GNSF/IRK mismatch in {field}")



def test_fully_linear_shortcut_with_disabled_sensitivities():
    gnsf = create_solver(make_fully_linear_dae(np.zeros(2)), "GNSF")
    irk = create_solver(make_fully_linear_dae(np.zeros(2)), "IRK")

    x0 = np.array([0.4])
    u0 = np.array([-0.2])
    gnsf_result = solve(gnsf, x0, u0)
    irk_result = solve(irk, x0, u0)
    np.testing.assert_allclose(gnsf_result["x"], irk_result["x"], rtol=2e-8, atol=2e-9)
    np.testing.assert_allclose(gnsf_result["z"], irk_result["z"], rtol=2e-8, atol=2e-9)

    # The shortcut has no AD or LA work, so timing fields must not retain the
    # measurements from precompute or an earlier general-path call.
    assert gnsf.get("ADtime") == 0.0
    assert gnsf.get("LAtime") == 0.0


def test_fully_linear_with_nonzero_affine_term():
    c_lo = np.array([0.1, -0.05])
    gnsf = create_solver(make_fully_linear_dae(c_lo), "GNSF")
    irk = create_solver(make_fully_linear_dae(c_lo), "IRK")

    x0 = np.array([0.4])
    u0 = np.array([-0.2])
    gnsf_result = solve(gnsf, x0, u0)
    irk_result = solve(irk, x0, u0)
    np.testing.assert_allclose(gnsf_result["x"], irk_result["x"], rtol=2e-8, atol=2e-9)
    np.testing.assert_allclose(gnsf_result["z"], irk_result["z"], rtol=2e-8, atol=2e-9)


def test_nontrivial_f_lo_adjoint_matches_irk_and_times_are_valid():
    gnsf = create_solver(make_nonlinear_dae(nontrivial_f_lo=True), "GNSF")
    irk = create_solver(make_nonlinear_dae(nontrivial_f_lo=True), "IRK")

    seed_adj = np.array([0.6, -0.3, 0.8])
    gnsf_result = solve(gnsf, np.array([0.2, -0.5, 0.4]), np.array([0.1]), seed_adj)
    irk_result = solve(irk, np.array([0.2, -0.5, 0.4]), np.array([0.1]), seed_adj)
    for field in ("x", "z", "S_adj"):
        np.testing.assert_allclose(gnsf_result[field], irk_result[field], rtol=2e-8, atol=2e-9,
                                   err_msg=f"GNSF/IRK mismatch in {field}")

    cpu_time = gnsf.get("CPUtime")
    la_time = gnsf.get("LAtime")
    assert np.isfinite(la_time) and 0.0 <= la_time <= cpu_time + 1e-6


def test_fully_linear_shortcut_adjoint_matches_irk():
    c_lo = np.array([0.15, -0.08, 0.22])
    gnsf = create_solver(make_fully_linear_dae_2d(c_lo), "GNSF")
    irk = create_solver(make_fully_linear_dae_2d(c_lo), "IRK")

    x0 = np.array([0.4, -0.6])
    u0 = np.array([-0.2, 0.35])
    seed_adj = np.array([0.7, -0.5])

    gnsf_result = solve(gnsf, x0, u0, seed_adj=seed_adj)
    irk_result = solve(irk, x0, u0, seed_adj=seed_adj)

    for field in ("x", "z", "S_forw", "S_adj", "S_algebraic"):
        np.testing.assert_allclose(
            gnsf_result[field],
            irk_result[field],
            rtol=2e-8,
            atol=2e-9,
            err_msg=f"GNSF/IRK mismatch in {field}",
        )

    assert gnsf.get("ADtime") == 0.0
    assert gnsf.get("LAtime") == 0.0
