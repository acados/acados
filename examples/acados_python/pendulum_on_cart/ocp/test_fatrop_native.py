# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.


import numpy as np
from acados_template import AcadosOcpSolver, AcadosFatropOcpSolver
from ocp_example_cost_formulations import formulate_ocp, T_HORIZON

TEST_TOL = 5e-5


def raise_test_failure_message(msg: str):
    raise Exception(msg)


def create_ocp(cost_version, constraint_version, hessian_approx, integrator_type, name):
    ocp = formulate_ocp(cost_version=cost_version, constraint_version=constraint_version)
    ocp.solver_options.tf = T_HORIZON
    ocp.solver_options.integrator_type = integrator_type
    ocp.solver_options.hessian_approx = hessian_approx
    # formulate_ocp sets fixed_hess for LS, which is not compatible with EXACT
    ocp.solver_options.fixed_hess = False
    ocp.solver_options.nlp_solver_max_iter = 200
    for tol in ["nlp_solver_tol_stat", "nlp_solver_tol_eq", "nlp_solver_tol_ineq", "nlp_solver_tol_comp"]:
        setattr(ocp.solver_options, tol, 1e-9)
    ocp.code_gen_options.code_export_directory = f"c_generated_code_{name}"
    ocp.code_gen_options.json_file = f"acados_ocp_{name}.json"
    return ocp


def main(cost_version="LS", constraint_version="bu", hessian_approx="EXACT", integrator_type="ERK"):
    args = (cost_version, constraint_version, hessian_approx, integrator_type)
    case = f"{cost_version}_{constraint_version}_{hessian_approx}_{integrator_type}"

    ## solve using acados
    ocp = create_ocp(*args, f"fatrop_test_{case}")
    ocp.solver_options.globalization = "MERIT_BACKTRACKING"
    ocp.solver_options.regularize_method = "MIRROR"
    N = ocp.solver_options.N_horizon
    ocp_solver = AcadosOcpSolver(ocp, verbose=False)
    for k in range(N + 1):
        ocp_solver.set(k, "x", ocp.constraints.x0)
    status = ocp_solver.solve()
    if status != 0:
        raise_test_failure_message(f"acados solver returned status {status}.")

    ## solve using fatrop, from the same initial guess
    ocp_fatrop = create_ocp(*args, f"fatrop_test_{case}_fatrop")
    fatrop_solver = AcadosFatropOcpSolver(ocp_fatrop, verbose=False)
    for k in range(N + 1):
        fatrop_solver.set(k, "x", ocp_fatrop.constraints.x0)
    status = fatrop_solver.solve()
    fatrop_solver.print_statistics()
    if status != 0:
        raise_test_failure_message(f"fatrop solver returned status {status}.")

    # evaluate difference
    ref = ocp_solver.get_flat_iterate()
    sol = fatrop_solver.get_flat_iterate()
    if not ref.allclose(sol, rtol=TEST_TOL, atol=TEST_TOL):
        diff = {field: np.max(np.abs(getattr(ref, field) - getattr(sol, field)), initial=0.0)
                for field in ["x", "u", "z", "sl", "su", "pi", "lam"]}
        raise_test_failure_message(f"Test failed: acados and fatrop solution differ, max abs difference per field: {diff}")
    if abs(ocp_solver.get_cost() - fatrop_solver.get_cost()) > TEST_TOL:
        raise_test_failure_message("Test failed: cost of acados and fatrop solution differ.")

    del ocp_solver, fatrop_solver


if __name__ == "__main__":
    for cost_version in ["LS", "NLS", "EXTERNAL"]:
        for constraint_version in ["bu", "h"]:
            main(cost_version=cost_version, constraint_version=constraint_version)
    main(cost_version="NLS", constraint_version="h", hessian_approx="GAUSS_NEWTON")
    main(cost_version="NLS", constraint_version="h", integrator_type="IRK")
