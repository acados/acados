#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.


from test_paths import add_example_paths

add_example_paths()

import pytest

from acados_template import AcadosSim, AcadosSimSolver, AcadosModel
from pendulum_model import export_augmented_pendulum_model
import numpy as np
import casadi as ca


def setup_model():
    model = AcadosModel()
    model.x = ca.SX.sym("x")
    model.xdot = ca.SX.sym("xdot")
    model.u = ca.SX.sym("u")
    model.z = ca.SX.sym("z")
    model.f_impl_expr = ca.vertcat(model.xdot - model.u, model.z - model.xdot**2)
    model.name = "dae_nonlinear_z"
    return model

def run_dae(model, x0, exact_z_output=False):
    sim = AcadosSim()

    # set model_name
    sim.model = model

    Tf = 0.1
    nx = model.x.rows()
    N = 200

    # set simulation time
    sim.solver_options.T = Tf
    # set options
    sim.solver_options.integrator_type = 'IRK'
    sim.solver_options.num_stages = 4
    sim.solver_options.num_steps = 3
    sim.solver_options.newton_iter = 3 # for implicit integrator

    sim.solver_options.sens_forw = True
    sim.solver_options.sens_adj = True
    sim.solver_options.sens_algebraic = True
    sim.solver_options.sens_hess = True
    sim.solver_options.output_z = True
    sim.solver_options.exact_z_output = exact_z_output
    sim.solver_options.sens_algebraic = True
    sim.solver_options.sim_method_jac_reuse = True
    sim.name = f"{model.name}_exact_z_{int(exact_z_output)}"

    # create
    integrator = AcadosSimSolver(sim, verbose=False)

    simX = np.zeros((N+1, nx))

    u0_val = 3.0
    u0 = np.array([u0_val])

    # test setter
    integrator.set("u", 3)
    integrator.set("u", 3.0)
    integrator.set("u", u0)

    simX[0,:] = x0

    for i in range(N):
        # set initial state
        integrator.set("x", simX[i,:])
        # solve
        status = integrator.solve()
        # get solution
        simX[i+1,:] = integrator.get("x")

    assert status == 0, f'acados returned status {status}.'

    S_algebraic = integrator.get("S_algebraic")
    print("S_algebraic (dz_dxu) = ", S_algebraic)

    z = integrator.get("z")
    print("z = ", z)
    last_x0 = simX[N-1,:]
    print(f"{last_x0 = }")

    S_forw = integrator.get("S_forw")
    print("S_forw, sensitivities of simulation result wrt x,u:\n", S_forw)

    return last_x0, u0_val, z, S_algebraic


@pytest.mark.parametrize("exact_z_output", [False, True])
def test_augmented_pendulum_dae(exact_z_output):
    model = export_augmented_pendulum_model()
    x0 = np.array([0.0, np.pi+1, 0.0, 0.0])
    last_x0, u0, z, _ = run_dae(model, x0, exact_z_output)
    z_analytic = np.array([last_x0[0], u0**2])
    tol = 1e-12 if exact_z_output else 1e-7
    np.testing.assert_allclose(z, z_analytic, rtol=0.0, atol=tol)


@pytest.mark.parametrize("exact_z_output", [False, True])
def test_nonlinear_algebraic_output(exact_z_output):
    model = setup_model()
    x0 = np.array([1.])
    _, u0, z, S_algebraic = run_dae(model, x0, exact_z_output)
    np.testing.assert_allclose(z, np.array([u0**2]), rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(
        S_algebraic,
        np.array([[0, 2 * u0]]),
        rtol=0.0,
        atol=1e-12,
    )


def _setup_coupled_semi_explicit_dae():
    model = AcadosModel()
    model.name = "semi_explicit_coupled_dae"
    model.x = ca.SX.sym("x", 2)
    model.xdot = ca.SX.sym("xdot", 2)
    model.u = ca.SX.sym("u", 1)
    model.z = ca.SX.sym("z", 2)
    model.p = ca.SX.sym("p", 2)
    model.f_impl_expr = ca.vertcat(
        model.xdot[0] - (ca.sin(model.z[0]) + 0.4 * model.x[0] * model.x[1] + 0.5 * model.p[0] * model.x[0] + 0.3 * model.u),
        model.xdot[1] - (0.8 * model.z[1] - 0.3 * model.x[0] + 0.4 * model.p[1] * model.x[1]),
        model.z[0] - (0.2 * model.x[0]**2 + 0.5 * model.x[1] + 0.6 * model.u + 0.3 * model.p[0]),
        model.z[1] - (0.3 * ca.cos(model.x[0]) + 0.4 * model.x[1] * model.u + 0.5 * model.p[1]),
    )
    return model


def _create_dae_sim_solver(model, collocation_type, num_stages, exact_z_output=False,
                           jac_reuse=True, exploit_singly_implicit=True,
                           output_z=True, sens_algebraic=True):
    sim = AcadosSim()
    sim.model = model
    sim.parameter_values = np.array([0.6, -0.4])
    sim.solver_options.T = 0.15
    sim.solver_options.integrator_type = "IRK"
    sim.solver_options.collocation_type = collocation_type
    sim.solver_options.sim_method_num_stages = num_stages
    sim.solver_options.sim_method_num_steps = 3
    sim.solver_options.newton_iter = 5
    sim.solver_options.sens_forw = True
    sim.solver_options.sens_adj = True
    sim.solver_options.sens_hess = True
    sim.code_gen_options.sens_forw_p = True
    sim.solver_options.output_z = output_z
    sim.solver_options.sens_algebraic = sens_algebraic
    sim.solver_options.exact_z_output = exact_z_output
    sim.solver_options.sim_method_jac_reuse = jac_reuse
    sim.solver_options.exploit_singly_implicit = exploit_singly_implicit
    sim.name = f"{model.name}_{collocation_type}_{num_stages}_ez{int(exact_z_output)}_jr{int(jac_reuse)}_si{int(exploit_singly_implicit)}"
    return AcadosSimSolver(sim, verbose=False)


@pytest.mark.parametrize(
    "collocation_type,num_stages,jac_reuse,exploit_si",
    [
        ("SDIRK", 3, True, True),
        ("SDIRK", 3, False, False),
        ("SDIRK", 5, True, True),
        ("DIRK", 6, True, False),
    ],
)
def test_dirk_sdirk_dae_sensitivities(collocation_type, num_stages, jac_reuse, exploit_si):
    model = _setup_coupled_semi_explicit_dae()
    solver = _create_dae_sim_solver(
        model, collocation_type, num_stages,
        exact_z_output=False, jac_reuse=jac_reuse, exploit_singly_implicit=exploit_si,
    )
    x0 = np.array([0.8, 0.5])
    u0 = np.array([1.2])
    p0 = np.array([0.6, -0.4])
    lam0 = np.array([1.3, -0.7])

    def eval_point(xv, uv, pv):
        solver.set("x", xv)
        solver.set("u", uv)
        solver.set("p", pv)
        solver.set("seed_adj", lam0)
        assert solver.solve() == 0
        return (
            solver.get("x"),
            solver.get("z"),
            solver.get("S_forw"),
            solver.get("S_p"),
            solver.get("S_adj"),
            solver.get("S_hess"),
            solver.get("S_algebraic"),
        )

    xn, zn, S_forw, S_p, S_adj, S_hess, S_alg = eval_point(x0, u0, p0)

    eps = 1e-6
    xu0 = np.concatenate([x0, u0])
    S_forw_fd = np.zeros_like(S_forw)
    S_hess_fd = np.zeros_like(S_hess)
    for j in range(3):
        dx = np.zeros(3)
        dx[j] = eps
        xp, _, _, _, sap, _, _ = eval_point(x0 + dx[:2], u0 + dx[2:], p0)
        xm, _, _, _, sam, _, _ = eval_point(x0 - dx[:2], u0 - dx[2:], p0)
        S_forw_fd[:, j] = (xp - xm) / (2.0 * eps)
        S_hess_fd[:, j] = (sap - sam) / (2.0 * eps)

    S_p_fd = np.zeros_like(S_p)
    for j in range(len(p0)):
        dp = np.zeros_like(p0)
        dp[j] = eps
        xp, *_ = eval_point(x0, u0, p0 + dp)
        xm, *_ = eval_point(x0, u0, p0 - dp)
        S_p_fd[:, j] = (xp - xm) / (2.0 * eps)

    # Reference initial-time z and S_algebraic via implicit function theorem
    ref_solver = _create_dae_sim_solver(model, "GAUSS_LEGENDRE", 3, exact_z_output=True)
    ref_solver.set("x", x0)
    ref_solver.set("u", u0)
    ref_solver.set("p", p0)
    assert ref_solver.solve() == 0
    z_ref = ref_solver.get("z")
    S_alg_ref = ref_solver.get("S_algebraic")

    np.testing.assert_allclose(S_forw, S_forw_fd, rtol=0.0, atol=1e-7)
    np.testing.assert_allclose(S_p, S_p_fd, rtol=0.0, atol=1e-7)
    np.testing.assert_allclose(S_adj, S_forw.T @ lam0, rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(S_hess, S_hess_fd, rtol=0.0, atol=1e-6)
    z_tol = 1e-3 if collocation_type == "SDIRK" else 5e-2
    np.testing.assert_allclose(zn, z_ref, rtol=0.0, atol=z_tol)
    np.testing.assert_allclose(S_alg, S_alg_ref, rtol=0.0, atol=z_tol)


@pytest.mark.parametrize("collocation_type", ["GAUSS_LEGENDRE", "GAUSS_RADAU_IIA"])
def test_exact_z_output_preserves_multi_step_and_adjoint(collocation_type):
    model = _setup_coupled_semi_explicit_dae()
    solver_poly = _create_dae_sim_solver(model, collocation_type, 3, exact_z_output=False)
    solver_exact = _create_dae_sim_solver(model, collocation_type, 3, exact_z_output=True)

    x0 = np.array([0.8, 0.5])
    u0 = np.array([1.2])
    p0 = np.array([0.6, -0.4])
    lam0 = np.array([1.3, -0.7])

    for s in (solver_poly, solver_exact):
        s.set("x", x0)
        s.set("u", u0)
        s.set("p", p0)
        s.set("seed_adj", lam0)
        assert s.solve() == 0

    # Exact z refinement must not corrupt multi-step forward, adjoint, Hessian, or parameter sensitivities
    for field in ("x", "S_forw", "S_p", "S_adj", "S_hess"):
        np.testing.assert_allclose(
            solver_exact.get(field), solver_poly.get(field), rtol=0.0, atol=1e-12,
        )

    # Initial-time algebraic values and sensitivities must satisfy f_impl_alg(x0, u0, p0, z0) = 0
    z_exact = solver_exact.get("z")
    z_expected = np.array([
        0.2 * x0[0]**2 + 0.5 * x0[1] + 0.6 * u0[0] + 0.3 * p0[0],
        0.3 * np.cos(x0[0]) + 0.4 * x0[1] * u0[0] + 0.5 * p0[1],
    ])
    S_alg_expected = np.array([
        [0.4 * x0[0], 0.5, 0.6],
        [-0.3 * np.sin(x0[0]), 0.4 * u0[0], 0.4 * x0[1]],
    ])
    np.testing.assert_allclose(z_exact, z_expected, rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(solver_exact.get("S_algebraic"), S_alg_expected, rtol=0.0, atol=1e-12)

    # Also verify exact_z_output=True with output_z=False and sens_algebraic=False does not dereference unallocated buffers
    solver_edge = _create_dae_sim_solver(
        model, collocation_type, 3, exact_z_output=True, output_z=False, sens_algebraic=False,
    )
    solver_edge.set("x", x0)
    solver_edge.set("u", u0)
    solver_edge.set("p", p0)
    solver_edge.set("seed_adj", lam0)
    assert solver_edge.solve() == 0
    np.testing.assert_allclose(solver_edge.get("S_forw"), solver_poly.get("S_forw"), rtol=0.0, atol=1e-12)

