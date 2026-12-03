#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import ctypes
import os
import tempfile

import casadi as ca
import numpy as np
from acados_template import AcadosModel, AcadosSim, AcadosSimSolver, GnsfModel


class SimIn(ctypes.Structure):
    _fields_ = [
        ("dims", ctypes.c_void_p),
        ("x", ctypes.POINTER(ctypes.c_double)),
        ("u", ctypes.POINTER(ctypes.c_double)),
        ("S_forw", ctypes.POINTER(ctypes.c_double)),
        ("S_adj", ctypes.POINTER(ctypes.c_double)),
        ("identity_seed", ctypes.c_bool),
        ("model", ctypes.c_void_p),
        ("T", ctypes.c_double),
        ("t0", ctypes.c_double),
    ]


class BlasfeoDmat(ctypes.Structure):
    _fields_ = [
        ("mem", ctypes.POINTER(ctypes.c_double)),
        ("pA", ctypes.POINTER(ctypes.c_double)),
        ("dA", ctypes.POINTER(ctypes.c_double)),
        ("m", ctypes.c_int),
        ("n", ctypes.c_int),
        ("pm", ctypes.c_int),
        ("cn", ctypes.c_int),
        ("use_dA", ctypes.c_int),
        ("memsize", ctypes.c_int),
    ]


class GnsfPreWorkspace(ctypes.Structure):
    _fields_ = [
        (name, BlasfeoDmat)
        for name in (
            "E11", "E12", "E21", "E22", "A1", "A2", "B1", "B2", "C1", "C2",
            "AA1", "AA2", "BB1", "BB2", "CC1", "CC2", "DD1", "DD2", "EE1", "EE2",
            "QQ1", "LLZ",
        )
    ]


class SimSolver(ctypes.Structure):
    _fields_ = [
        ("config", ctypes.c_void_p),
        ("dims", ctypes.c_void_p),
        ("opts", ctypes.c_void_p),
        ("mem", ctypes.c_void_p),
        ("work", ctypes.c_void_p),
    ]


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


def create_solver(model, integrator_type, export_dir, **options):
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
    for field, value in options.items():
        setattr(sim.solver_options, field, value)
    sim.code_gen_options.code_export_directory = export_dir
    return AcadosSimSolver(sim, verbose=False)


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


def test_nonlinear_gnsf_matches_irk_and_repeated_precompute(tmp_dir):
    gnsf = create_solver(make_nonlinear_dae(), "GNSF", os.path.join(tmp_dir, "nonlinear_gnsf"))
    irk = create_solver(make_nonlinear_dae(), "IRK", os.path.join(tmp_dir, "nonlinear_irk"))

    # Re-running precompute on the same workspace exposes accumulations that a fresh
    # solver allocation would hide.
    acados_lib = getattr(gnsf, "_AcadosSimSolver__acados_lib")
    acados_lib.sim_precompute.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p]
    acados_lib.sim_precompute.restype = ctypes.c_int

    blasfeo_lib = acados_lib
    blasfeo_lib.blasfeo_pack_dmat.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double), ctypes.c_int,
        ctypes.POINTER(BlasfeoDmat), ctypes.c_int, ctypes.c_int,
    ]
    blasfeo_lib.blasfeo_pack_dmat.restype = None
    sim_solver = SimSolver.from_address(ctypes.cast(gnsf.sim_solver, ctypes.c_void_p).value)
    pre_workspace = GnsfPreWorkspace.from_address(sim_solver.work)
    assert (pre_workspace.LLZ.m, pre_workspace.LLZ.n) == (2, 2)
    dirty_llz = np.array([[0.0, 7.0], [-9.0, 0.0]], order="F")
    blasfeo_lib.blasfeo_pack_dmat(
        2, 2, dirty_llz.ctypes.data_as(ctypes.POINTER(ctypes.c_double)), 2,
        ctypes.byref(pre_workspace.LLZ), 0, 0,
    )

    status = acados_lib.sim_precompute(gnsf.sim_solver, gnsf.sim_in, gnsf.sim_out)
    assert status == 0, f"repeated GNSF precompute returned {status}"

    acados_lib.sim_dims_get.argtypes = [
        ctypes.c_void_p, ctypes.c_void_p, ctypes.c_char_p, ctypes.POINTER(ctypes.c_int),
    ]
    for field, expected in (("nx1", 1), ("nz1", 1), ("ny", 1), ("nuhat", 0)):
        value = ctypes.c_int()
        acados_lib.sim_dims_get(gnsf.sim_config, gnsf.sim_dims, field.encode(), ctypes.byref(value))
        assert value.value == expected, f"sim_dims_get({field!r}) returned {value.value}"

    x0 = np.array([0.3, -0.4, 0.7])
    u0 = np.array([0.2])
    seed_adj = np.array([1.0, -0.2, 0.3])
    gnsf_result = solve(gnsf, x0, u0, seed_adj)
    irk_result = solve(irk, x0, u0, seed_adj)

    for field in ("x", "z", "S_forw", "S_adj", "S_algebraic"):
        np.testing.assert_allclose(gnsf_result[field], irk_result[field], rtol=2e-8, atol=2e-9,
                                   err_msg=f"GNSF/IRK mismatch in {field}")

    # The GNSF system has nx=3 but only ns*n_out=2 lifted nonlinear variables;
    # its adjoint must not read the smaller residual buffer as an nx-vector.
    assert np.isfinite(gnsf_result["S_adj"]).all()

    # Invalid algebraic-sensitivity settings must fail from precompute instead of
    # exiting from the first simulation step.
    acados_lib.sim_opts_set.argtypes = [
        ctypes.c_void_p, ctypes.c_void_p, ctypes.c_char_p, ctypes.POINTER(ctypes.c_bool),
    ]
    enabled = ctypes.c_bool(True)
    disabled = ctypes.c_bool(False)
    acados_lib.sim_opts_set(gnsf.sim_config, gnsf.sim_opts, b"sens_algebraic", ctypes.byref(enabled))
    acados_lib.sim_opts_set(gnsf.sim_config, gnsf.sim_opts, b"sens_forw", ctypes.byref(disabled))
    status = acados_lib.sim_precompute(gnsf.sim_solver, gnsf.sim_in, gnsf.sim_out)
    assert status != 0, "precompute accepted sens_algebraic=True with sens_forw=False"


def test_fully_linear_shortcut_with_disabled_sensitivities(tmp_dir):
    options = dict(sens_forw=False, sens_adj=False, sens_algebraic=False, output_z=True)
    gnsf = create_solver(
        make_fully_linear_dae(np.zeros(2)), "GNSF", os.path.join(tmp_dir, "linear_gnsf"), **options)
    irk = create_solver(
        make_fully_linear_dae(np.zeros(2)), "IRK", os.path.join(tmp_dir, "linear_irk"), **options)

    sim_in = SimIn.from_address(gnsf.sim_in)
    assert not sim_in.identity_seed, "precompute changed the caller's identity_seed flag"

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

    # Later non-identity seeds must be respected after the shortcut precompute.
    acados_lib = getattr(gnsf, "_AcadosSimSolver__acados_lib")
    acados_lib.sim_opts_set.argtypes = [
        ctypes.c_void_p, ctypes.c_void_p, ctypes.c_char_p, ctypes.POINTER(ctypes.c_bool),
    ]
    enabled = ctypes.c_bool(True)
    for solver in (gnsf, irk):
        acados_lib.sim_opts_set(
            solver.sim_config, solver.sim_opts, b"sens_forw", ctypes.byref(enabled)
        )
    seed = np.array([[0.4, -0.3]])
    for solver in (gnsf, irk):
        sim_in = SimIn.from_address(solver.sim_in)
        input_seed = np.ctypeslib.as_array(sim_in.S_forw, shape=(2,))
        input_seed[:] = seed.ravel(order="F")
        sim_in.identity_seed = False

    gnsf_result = solve(gnsf, x0, u0)
    irk_result = solve(irk, x0, u0)
    np.testing.assert_allclose(gnsf_result["S_forw"], irk_result["S_forw"], rtol=2e-8, atol=2e-9)


def test_fully_linear_affine_term_uses_general_path(tmp_dir):
    c_lo = np.array([0.1, -0.05])
    gnsf = create_solver(make_fully_linear_dae(c_lo), "GNSF", os.path.join(tmp_dir, "affine_gnsf"))
    irk = create_solver(make_fully_linear_dae(c_lo), "IRK", os.path.join(tmp_dir, "affine_irk"))

    x0 = np.array([0.4])
    u0 = np.array([-0.2])
    gnsf_result = solve(gnsf, x0, u0)
    irk_result = solve(irk, x0, u0)
    np.testing.assert_allclose(gnsf_result["x"], irk_result["x"], rtol=2e-8, atol=2e-9)
    np.testing.assert_allclose(gnsf_result["z"], irk_result["z"], rtol=2e-8, atol=2e-9)


def test_nontrivial_f_lo_adjoint_matches_irk_and_times_are_valid(tmp_dir):
    gnsf = create_solver(
        make_nonlinear_dae(nontrivial_f_lo=True), "GNSF", os.path.join(tmp_dir, "nontrivial_flo_gnsf")
    )
    irk = create_solver(
        make_nonlinear_dae(nontrivial_f_lo=True), "IRK", os.path.join(tmp_dir, "nontrivial_flo_irk")
    )

    seed_adj = np.array([0.6, -0.3, 0.8])
    gnsf_result = solve(gnsf, np.array([0.2, -0.5, 0.4]), np.array([0.1]), seed_adj)
    irk_result = solve(irk, np.array([0.2, -0.5, 0.4]), np.array([0.1]), seed_adj)
    for field in ("x", "z", "S_adj"):
        np.testing.assert_allclose(gnsf_result[field], irk_result[field], rtol=2e-8, atol=2e-9,
                                   err_msg=f"GNSF/IRK mismatch in {field}")

    cpu_time = gnsf.get("CPUtime")
    la_time = gnsf.get("LAtime")
    assert np.isfinite(la_time) and 0.0 <= la_time <= cpu_time + 1e-6


def main():
    with tempfile.TemporaryDirectory(prefix="acados_gnsf_regression_") as tmp_dir:
        test_nonlinear_gnsf_matches_irk_and_repeated_precompute(tmp_dir)
        test_fully_linear_shortcut_with_disabled_sensitivities(tmp_dir)
        test_fully_linear_affine_term_uses_general_path(tmp_dir)
        test_nontrivial_f_lo_adjoint_matches_irk_and_times_are_valid(tmp_dir)


if __name__ == "__main__":
    main()
