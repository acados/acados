#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.


from acados_template import AcadosOcp, AcadosOcpSolver, AcadosModel
import numpy as np
import casadi as ca


def create_solver(eps=1e-6, globalization="FIXED_STEP", with_oscillation_detection=False):
    ocp = AcadosOcp()

    model = AcadosModel()
    x = ca.SX.sym("x")
    model.x = x
    model.disc_dyn_expr = x
    model.name = f"steepening_convex_{globalization}_{with_oscillation_detection}"
    ocp.model = model

    ocp.solver_options.N_horizon = 0
    ocp.solver_options.tf = 1.0

    # Strictly convex smooth approximation of |x|^(3/2): (x^2 + eps^2)^(3/4)
    ocp.cost.cost_type_e = "EXTERNAL"
    ocp.model.cost_expr_ext_cost_e = (x * x + eps * eps) ** 0.75

    ocp.solver_options.qp_solver = "FULL_CONDENSING_HPIPM"
    ocp.solver_options.hessian_approx = "EXACT"
    ocp.solver_options.integrator_type = "DISCRETE"
    ocp.solver_options.nlp_solver_type = "SQP"
    ocp.solver_options.globalization = globalization
    ocp.solver_options.nlp_solver_max_iter = 150
    # ocp.solver_options.regularize_method = "MIRROR"
    ocp.solver_options.tol = 1e-6
    ocp.solver_options.qp_tol = 1e-6
    ocp.solver_options.print_level = 0
    ocp.solver_options.store_iterates = True
    ocp.solver_options.with_oscillation_detection = with_oscillation_detection

    return AcadosOcpSolver(ocp, verbose=False)


def main(with_oscillation_detection):
    eps = 1e-6
    x0 = 1.0

    solver = create_solver(eps=eps, globalization="FIXED_STEP", with_oscillation_detection=with_oscillation_detection)
    solver.set(0, "x", np.array([x0]))

    status = solver.solve()
    solver.print_statistics()

    iterates = solver.get_iterates()

    l_grad = ca.Function("l_grad", [solver.ocp.model.x], [ca.jacobian(solver.ocp.model.cost_expr_ext_cost_e, solver.ocp.model.x)])

    for i, iterate in enumerate(iterates.iterate_list):
        x_k = iterate.x[0].item()
        print(f"{i=}: iterate  = {x_k:.5f}, grad = {l_grad(x_k).full().item():.3f}")

    # full-step SQP cycles, the oscillation detection damps the cycle and converges
    if with_oscillation_detection:
        assert status == 0, f"expected convergence with oscillation detection, got status {status}"
    else:
        assert status == 2, f"expected max_iter status without oscillation detection, got status {status}"


if __name__ == "__main__":

    for with_oscillation_detection in [False, True]:
        print(f"Running example with {with_oscillation_detection = }")
        main(with_oscillation_detection)