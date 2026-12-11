#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

from acados_template import AcadosOcp, AcadosOcpSolver, AcadosModel
import numpy as np
import casadi as ca


def create_solver(eps=1e-6, sharp=50.0, globalization="FIXED_STEP", with_oscillation_detection=False):
    ocp = AcadosOcp()

    model = AcadosModel()
    x = ca.SX.sym("x")
    model.x = x
    model.disc_dyn_expr = x
    model.name = f"asym_2cycle_{globalization.lower()}"
    ocp.model = model

    ocp.solver_options.N_horizon = 0
    ocp.solver_options.tf = 1.0

    # Smooth asymmetric convex objective:
    # ~ |x|^1.4 / 1.4 for x > 0  (step factor -1.5)
    # ~ |x|^1.6 / 1.6 for x < 0  (step factor -2/3)
    r = ca.sqrt(x * x + eps * eps)
    w = 0.5 * (1.0 + ca.tanh(sharp * x))  # smooth switch from 0 (x<0) to 1 (x>0)
    f_pos = (r ** 1.4) / 1.4
    f_neg = (r ** 1.6) / 1.6

    ocp.cost.cost_type_e = "EXTERNAL"
    ocp.model.cost_expr_ext_cost_e = w * f_pos + (1.0 - w) * f_neg

    ocp.solver_options.qp_solver = "FULL_CONDENSING_HPIPM"
    ocp.solver_options.hessian_approx = "EXACT"
    ocp.solver_options.integrator_type = "DISCRETE"
    ocp.solver_options.nlp_solver_type = "SQP"
    ocp.solver_options.globalization = globalization
    ocp.solver_options.regularize_method = "MIRROR"
    ocp.solver_options.tol = 1e-6
    ocp.solver_options.qp_tol = 1e-6
    ocp.solver_options.print_level = 0
    ocp.solver_options.with_oscillation_detection = with_oscillation_detection
    ocp.solver_options.nlp_solver_max_iter = 100
    ocp.solver_options.store_iterates = True

    # Expose exact gradient for logging
    grad_fn = ca.Function("grad_fn", [x], [ca.jacobian(ocp.model.cost_expr_ext_cost_e, x)])

    return AcadosOcpSolver(ocp, verbose=False), grad_fn


def main(with_oscillation_detection):
    solver, grad_fn = create_solver(with_oscillation_detection=with_oscillation_detection)
    solver.set(0, "x", np.array([1.0]))

    status = solver.solve()
    solver.print_statistics()

    iterates = solver.get_iterates()

    print(f"{'iter':>4} | {'x_k':>11} | {'grad_k':>11} | {'|grad_k|':>11}")
    print("-" * 46)

    for k, iterate in enumerate(iterates.iterate_list):
        xk = iterate.x[0].item()
        gk = float(grad_fn(xk))
        print(f"{k:4d} | {xk:11.6f} | {gk:11.6f} | {abs(gk):11.6f}")

    # full-step SQP cycles, the oscillation detection damps the cycle and converges
    if with_oscillation_detection:
        assert status == 0, f"expected convergence with oscillation detection, got status {status}"
    else:
        assert status == 2, f"expected max_iter status without oscillation detection, got status {status}"


if __name__ == "__main__":

    for with_oscillation_detection in [False, True]:
        print(f"Running example with {with_oscillation_detection = }")
        main(with_oscillation_detection)