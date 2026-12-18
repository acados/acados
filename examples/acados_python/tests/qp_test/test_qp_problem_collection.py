#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

from collections import Counter
from math import isfinite
from pathlib import Path

from acados_template import AcadosOcpQp, AcadosOcpQpOptions, AcadosOcpQpSolver

QP_DATA_DIR = Path(__file__).parent / "test_qp_data"
RESIDUAL_TOLERANCES = (1e-6, 1e-6, 1e-6, 1e-6)
QP_SOLVERS = ("PARTIAL_CONDENSING_DAQP", "PARTIAL_CONDENSING_HPIPM", "FULL_CONDENSING_HPIPM")
EASY_QP_SOLVERS = (
    "FULL_CONDENSING_DAQP",
    "PARTIAL_CONDENSING_OSQP",
    "PARTIAL_CONDENSING_CLARABEL",
    "FULL_CONDENSING_QPOASES",
)

EASY_PROBLEMS = (
    'last_qp_nonuniform_pendulum.json',
    'last_qp_one_sided_test.json'
)


def solve_dumped_qp(json_path: Path, qp_solver: str, print_info: bool = True):
    qp = AcadosOcpQp.from_json(str(json_path))
    opts = AcadosOcpQpOptions()
    opts.qp_solver = qp_solver
    opts.print_level = 0
    opts.tol_stat, opts.tol_eq, opts.tol_ineq, opts.tol_comp = RESIDUAL_TOLERANCES
    solver = AcadosOcpQpSolver(qp, opts=opts)

    status = solver.solve()

    # solver.print_statistics()
    iterations = solver.get_stats("iter")
    residuals = tuple(float(value) for value in solver.get_residuals())
    if print_info:
        print(f"  Timings in [ms]: total: {solver.get_stats('time_tot')*1e3}, QP solver:   {solver.get_stats('time_qp_solver_call')*1e3} cond:  {solver.get_stats('time_qp_xcond')*1e3}")
        print(f"  Iterations:       {iterations}")
        print(
            "  Residuals:        "
            f"stationarity={residuals[0]:.3e}, "
            f"dynamics={residuals[1]:.3e}, "
            f"inequality={residuals[2]:.3e}, "
            f"complementarity={residuals[3]:.3e}"
        )
    return status, solver.get_stats("time_tot"), iterations, residuals


def solve_qps(qp_files: list[Path], qp_solver: str, print_info=False) -> list[tuple[str, int | str, float | None, int | None, tuple[float, float, float, float] | None]]:
    results = []
    for index, json_path in enumerate(qp_files, start=1):
        print(f"[{index}/{len(qp_files)}] {json_path.name}")
        try:
            status, total_time, iterations, residuals = solve_dumped_qp(json_path, qp_solver, print_info=print_info)
            if status == 0 and residuals is not None:
                residual_failures = [
                    not isfinite(residual) or residual > tolerance
                    for residual, tolerance in zip(residuals, RESIDUAL_TOLERANCES)
                ]
                if any(residual_failures):
                    status = "RES_TOL"
        except AssertionError as exc:
            print(f"  Error: Cannot load inconsistent dumped QP: {exc}")
            status = "LOAD_ERROR"
            total_time = None
            iterations = None
            residuals = None
        results.append((json_path.name, status, total_time, iterations, residuals))
        if print_info:
            print()
    return results


def print_summary(results: list[tuple[str, int | str, float | None, int | None, tuple[float, float, float, float] | None]], qp_solver: str):
    name_width = max(24, *(len(name) for name, *_ in results)) if results else 24
    summary_width = name_width + 68

    print("\n" + "=" * summary_width)
    print(f"SUMMARY: {qp_solver}")
    print("=" * summary_width)
    print("Residual tolerances: 1.0e-06 (stationarity, dynamics, inequality, complementarity)")
    print(
        f"{'QP':<{name_width}} {'STATUS':>6} {'ITER':>6} {'TIME':>10} "
        f"{'STAT':>9} {'DYN':>9} {'INEQ':>9} {'COMP':>9}"
    )
    print("-" * summary_width)
    for name, status, total_time, iterations, residuals in results:
        time_text = "-" if total_time is None else f"{total_time * 1e3:.2f} ms"
        iter_text = "-" if iterations is None else str(iterations)
        if residuals is None:
            residual_columns = "    - " "    - " "    - " "    -"
        else:
            residual_columns = (
                f"{residuals[0]:>9.1e} {residuals[1]:>9.1e} "
                f"{residuals[2]:>9.1e} {residuals[3]:>9.1e}"
            )
        print(
            f"{name:<{name_width}} {str(status):>6} {iter_text:>6} {time_text:>10} "
            f"{residual_columns}"
        )

    successful = sum(status == 0 for _, status, _, _, _ in results)
    failed = len(results) - successful
    print("-" * summary_width)
    print(f"Total: {len(results)}  Successful: {successful}  Failed: {failed}")
    print("Status:")
    for status, count in sorted(Counter(status for _, status, _, _, _ in results).items(), key=lambda item: str(item[0])):
        print(f"  {status:>6}  {count:>3}")


def main():
    qp_files = sorted(QP_DATA_DIR.glob("*.json"))
    if not qp_files:
        raise SystemExit(f"No QP JSON files found in '{QP_DATA_DIR}'.")

    easy_qp_files = [QP_DATA_DIR / name for name in EASY_PROBLEMS]
    failures = []
    for solvers, problems in ((QP_SOLVERS, qp_files), (EASY_QP_SOLVERS, easy_qp_files)):
        for qp_solver in solvers:
            print(f"Solving {len(problems)} QPs with {qp_solver} from {QP_DATA_DIR}\n")
            results = solve_qps(problems, qp_solver, print_info=False)
            print_summary(results, qp_solver)
            failures.extend(
                f"{qp_solver}: {name} (status {status})"
                for name, status, *_ in results if status != 0
            )

    if failures:
        raise AssertionError("QP tests failed:\n" + "\n".join(failures))


if __name__ == "__main__":
    main()

