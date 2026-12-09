from acados_template import AcadosOcp, AcadosOcpSolver, AcadosModel
import numpy as np
import casadi as ca


def run_oscillation_test(x0=0.8, eps=1e-4, max_iter=15):
    ocp = AcadosOcp()

    model = AcadosModel()
    x = ca.SX.sym("x")
    model.x = x
    model.disc_dyn_expr = x
    model.name = "oscillating_fixed_step_sqp"
    ocp.model = model

    ocp.solver_options.N_horizon = 0
    ocp.solver_options.tf = 1.0

    # Smooth approximation of |x|^(3/2): ((x^2 + eps^2)^(1/2))^(3/2)
    r2 = x * x + eps * eps
    ocp.cost.cost_type_e = "EXTERNAL"
    ocp.model.cost_expr_ext_cost_e = r2 ** 0.75

    ocp.solver_options.qp_solver = "FULL_CONDENSING_HPIPM"
    ocp.solver_options.hessian_approx = "EXACT"
    ocp.solver_options.integrator_type = "DISCRETE"
    ocp.solver_options.nlp_solver_type = "SQP"
    ocp.solver_options.globalization = "FIXED_STEP"
    ocp.solver_options.nlp_solver_max_iter = max_iter
    # ocp.solver_options.regularize_method = "MIRROR"
    ocp.solver_options.tol = 1e-8
    ocp.solver_options.qp_tol = 1e-9
    ocp.solver_options.print_level = 0
    ocp.solver_options.store_iterates = True


    solver = AcadosOcpSolver(ocp, verbose=False)

    solver.set(0, "x", np.array([x0]))
    solver.solve()
    solver.print_statistics()

    iterates = solver.get_iterates()

    # breakpoint()
    for i, iterate in enumerate(iterates.iterate_list):
        print(f"{i=}: {iterate.x[0].item():.5f}")



if __name__ == "__main__":
    run_oscillation_test()