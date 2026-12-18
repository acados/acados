#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import tempfile

import casadi as ca
import numpy as np
from acados_template import AcadosModel, AcadosOcp, AcadosOcpSolver, ACADOS_INFTY


MULTIPLIER_SCALE = 1e6
SOLVER_TOL = 1e-10
COMPLEMENTARITY_TOL = 1e-6
QP_SOLVERS = ["PARTIAL_CONDENSING_DAQP", "FULL_CONDENSING_DAQP", "PARTIAL_CONDENSING_HPIPM"]
QP_RESIDUAL_NAMES = ("stationarity", "dynamics", "inequality", "complementarity")
QP_RESIDUAL_FIELDS = ("qp_res_stat", "qp_res_eq", "qp_res_ineq", "qp_res_comp")
EXPECTED_QP_RESIDUALS = np.zeros(4)
QP_RESIDUAL_TOLERANCES = np.array([1e-5, 1e-8, 1e-7, COMPLEMENTARITY_TOL])


def create_high_multiplier_ocp(qp_solver: str) -> AcadosOcp:
    """One-step OCP with a high-multiplier active terminal row."""
    row = np.array([1.23456789, 0.987654321])
    model = AcadosModel()
    model.name = f"daqp_primal_refinement_{qp_solver.lower()}"
    model.x = ca.SX.sym("x", 2)
    model.u = ca.SX.sym("u", 2)
    model.disc_dyn_expr = model.u

    ocp = AcadosOcp()
    ocp.name = model.name
    ocp.model = model
    ocp.solver_options.N_horizon = 1
    ocp.solver_options.tf = 1.0
    ocp.solver_options.integrator_type = "DISCRETE"
    ocp.solver_options.nlp_solver_type = "SQP"
    ocp.solver_options.nlp_solver_max_iter = 1
    ocp.solver_options.nlp_solver_ext_qp_res = 1
    ocp.solver_options.eval_residual_at_max_iter = True
    ocp.solver_options.nlp_qp_tol_strategy = "FIXED_QP_TOL"
    ocp.solver_options.qp_solver = qp_solver
    ocp.solver_options.qp_solver_iter_max = 1000
    if "HPIPM" in qp_solver:
        ocp.solver_options.qp_solver_mu0 = 1e1
        ocp.solver_options.qp_solver_t0_init = 2
        ocp.solver_options.qp_solver_warm_start = 1
    ocp.solver_options.tol = SOLVER_TOL

    ocp.cost.cost_type = "LINEAR_LS"
    ocp.cost.W = np.eye(2)
    ocp.cost.Vx = np.zeros((2, 2))
    ocp.cost.Vu = np.eye(2)
    ocp.cost.yref = np.zeros(2)
    ocp.cost.cost_type_e = "LINEAR_LS"
    ocp.cost.W_e = np.eye(2)
    ocp.cost.Vx_e = np.eye(2)
    ocp.cost.yref_e = MULTIPLIER_SCALE * row

    ocp.constraints.x0 = np.zeros(2)
    ocp.constraints.C_e = row.reshape(1, -1)
    ocp.constraints.lg_e = np.array([-ACADOS_INFTY])
    ocp.constraints.ug_e = np.array([0.0])
    return ocp


def run_solver(qp_solver: str) -> list[str]:
    failures = []
    ocp = create_high_multiplier_ocp(qp_solver)
    try:
        with tempfile.TemporaryDirectory(prefix="acados_daqp_refinement_") as code_export_directory:
            ocp.code_gen_options.code_export_directory = code_export_directory
            solver = AcadosOcpSolver(ocp, verbose=False)

            status = solver.solve()
            solver.print_statistics()
            qp_status = solver.get_stats("qp_stat")[-1]
            qp_residuals = solver.get_stats("qp_residuals")
            individual_qp_residuals = [
                solver.get_stats(field)[-1] for field in QP_RESIDUAL_FIELDS
            ]
    except Exception as exc:
        message = f"{qp_solver} execution failed: {type(exc).__name__}: {exc}"
        print(message)
        return [message]

    print(f"{qp_solver}: NLP status={status}, QP status={qp_status}")
    print("QP residuals [stationarity, dynamics, inequality, complementarity]:")
    for field, individual, combined in zip(
        QP_RESIDUAL_FIELDS, individual_qp_residuals, qp_residuals
    ):
        if individual != combined:
            failures.append(
                f"{qp_solver} {field} residual {individual:.9g} does not match "
                f"qp_residuals value {combined:.9g}"
            )
    for name, actual, expected, tolerance in zip(
        QP_RESIDUAL_NAMES, qp_residuals, EXPECTED_QP_RESIDUALS, QP_RESIDUAL_TOLERANCES
    ):
        print(f"  {name}: actual={actual:.9g}, expected={expected:.9g}, tolerance={tolerance:.1e}")
        if not abs(actual - expected) <= tolerance:
            failures.append(
                f"{qp_solver} {name} residual {actual:.9g} exceeds expected "
                f"{expected:.9g} +/- {tolerance:.1e}"
            )

    if status not in (0, 2):
        failures.append(f"{qp_solver} returned unexpected NLP status {status}")
    if qp_status != 0:
        failures.append(f"{qp_solver} returned QP status {qp_status}")
    return failures


def main():
    failures = []
    for qp_solver in QP_SOLVERS:
        print(f"\n=== {qp_solver} ===")
        failures.extend(run_solver(qp_solver))

    if failures:
        print("\nRegression failures:")
        for failure in failures:
            print(f"  {failure}")
        raise RuntimeError(f"{len(failures)} External QP residual check(s) failed")

    print("\nExternal QP residual test passed.")


if __name__ == "__main__":
    main()
