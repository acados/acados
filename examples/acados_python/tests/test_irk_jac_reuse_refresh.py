#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.
#

"""IRK and GNSF with sim_method_jac_reuse = 1 keep the jacobian of the stage
equation from the Newton seed. Where that jacobian differs strongly from the
one at the solution, the simplified Newton iteration stalls or cycles and the
integrator returns a wrong state with status 0.
sim_method_jac_reuse_refresh_ratio evaluates the jacobian again after a step
that contracted too little.

One step of xdot = -k tanh(x) from x0 on the flat part of tanh, with the
one-stage Gauss-Legendre IRK (implicit midpoint): K = f(x0 + T/2 K),
x1 = x0 + T K. The seed K = 0 sits where f' is almost 0; at the solution
|f'| is large.

The model has no control, so the GNSF runs also check the GNSF structure
detection on a model with nu = 0.
"""

import casadi as ca
import numpy as np
import pytest
from acados_template import AcadosModel, AcadosSim, AcadosSimSolver

K_GAIN, X0, T, NEWTON_ITER = 5.0, 2.5, 1.0, 10


def tanh_decay_model(name: str) -> AcadosModel:
    model = AcadosModel()
    model.name = name
    model.x = ca.SX.sym("x")
    model.xdot = ca.SX.sym("xdot")
    model.f_impl_expr = model.xdot + K_GAIN * ca.tanh(model.x)
    return model


def integrate(integrator: str, jac_reuse: int, refresh_ratio: float) -> float:
    tag = f"{integrator.lower()}_reuse{jac_reuse}_refresh{int(100 * refresh_ratio)}"
    sim = AcadosSim()
    sim.model = tanh_decay_model(f"tanh_decay_{tag}")
    sim.solver_options.T = T
    sim.solver_options.integrator_type = integrator
    sim.solver_options.collocation_type = "GAUSS_LEGENDRE"
    sim.solver_options.num_stages = 1
    sim.solver_options.num_steps = 1
    sim.solver_options.newton_iter = NEWTON_ITER
    sim.solver_options.sim_method_jac_reuse = jac_reuse
    sim.solver_options.sim_method_jac_reuse_refresh_ratio = refresh_ratio
    sim.code_gen_options.code_export_directory = f"c_generated_code_{tag}"
    sim.code_gen_options.json_file = f"acados_sim_{tag}.json"
    solver = AcadosSimSolver(sim, verbose=False)
    solver.set("x", np.array([X0]))
    status = solver.solve()
    assert status == 0, f"status {status}"
    return float(solver.get("x")[0])


def implicit_midpoint_step() -> float:
    k = 0.0
    for _ in range(50):
        xm = X0 + 0.5 * T * k
        k -= (k + K_GAIN * np.tanh(xm)) / (1.0 + 0.5 * T * K_GAIN / np.cosh(xm) ** 2)
    return X0 + T * k


@pytest.mark.parametrize("integrator", ["IRK", "GNSF"])
def test_jac_reuse_refresh(integrator):
    x_ref = implicit_midpoint_step()
    x_full = integrate(integrator, jac_reuse=0, refresh_ratio=0.0)
    x_reuse = integrate(integrator, jac_reuse=1, refresh_ratio=0.0)
    x_refresh = integrate(integrator, jac_reuse=1, refresh_ratio=0.3)
    print(f"{integrator}")
    print(f"  implicit midpoint:    {x_ref:+.6f}")
    print(f"  full Newton:          {x_full:+.6f}")
    print(f"  jacobian reused:      {x_reuse:+.6f}")
    print(f"  reused, refreshed:    {x_refresh:+.6f}")

    assert abs(x_full - x_ref) < 1e-10
    # the simplified iteration cycles: the state is wrong, with status 0
    assert abs(x_reuse - x_ref) > 1.0
    assert abs(x_refresh - x_ref) < 1e-4


if __name__ == "__main__":
    raise SystemExit(pytest.main([__file__]))
