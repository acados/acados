#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.


from acados_template import AcadosOcpQp, AcadosOcpQpSolver, AcadosOcpIterate, AcadosOcpQpOptions
import numpy as np

sqp_qp_sol_pairs_single_phase = [
        ('last_qp_nonuniform_pendulum.json', 'sqp_sol_nonuniform_pendulum.json'),
        ('last_qp_one_sided_test.json', 'sqp_sol_one_sided_test.json'),
                    ]
sqp_qp_sol_pairs_multi_phase = [
        ('last_qp_mocp.json', 'sqp_sol_mocp.json')
]


# NOTE: create test cases in SQP example using:
    # id = 'xxx'
    # ocp_solver.dump_last_qp_to_json(filename=f'last_qp_{id}.json', overwrite=True)
    # ocp_solver.store_iterate(filename=f'sqp_sol_{id}.json', overwrite=True)

def solve_and_check_qp_sol(qp_file, qp_sol_file):
    # start_time = time.time()
    qp = AcadosOcpQp.from_json(qp_file)
    # end_time = time.time()
    # print(f"Loading took {end_time - start_time:.4f} seconds")


    opts = AcadosOcpQpOptions()
    opts.iter_max = 500
    # opts.print_level = 1
    # opts.hpipm_mode = "ROBUST"
    opts.qp_solver = qp_solver
    solver = AcadosOcpQpSolver(qp, opts=opts)

    status = solver.solve()

    assert status == 0, f"QP solver returned status {status} != 0"
    sol = solver.get_iterate()
    n_iter_list.append(solver.get_stats("iter"))
    timings_list.append(solver.get_stats("time_tot"))

    sqp_sol = AcadosOcpIterate.from_json(qp_sol_file)
    N_horizon = qp.N

    tol = 1e-5
    for stage in range(N_horizon+1):
        if not np.allclose(sol.lam[stage], sqp_sol.lam[stage], atol=tol):
            print(f"lam mismatch at stage {stage}: got \n{sol.lam[stage]}, expected\n {sqp_sol.lam[stage]}, diff \n{sol.lam[stage] - sqp_sol.lam[stage]}")
            raise AssertionError(
                f"lam mismatch at stage {stage}: max diff = {np.max(np.abs(sol.lam[stage] - sqp_sol.lam[stage]))}"
            )

    for stage in range(N_horizon):
        np.testing.assert_allclose(sol.pi[stage], sqp_sol.pi[stage], atol=tol), \
            f"pi mismatch at stage {stage}: max diff = {np.max(np.abs(sol.pi[stage] - sqp_sol.pi[stage]))}"
    print(f"QP solution matches SQP solution for {qp_file} and {qp_sol_file}.")

    print(f"QP solver used: {qp_solver}")
    print(f"Number of iterations for each QP: {n_iter_list}")
    print(f"Timings for each QP: {np.array(timings_list)*1e3} ms")

for qp_solver in ['PARTIAL_CONDENSING_HPIPM', 'FULL_CONDENSING_HPIPM', 'FULL_CONDENSING_DAQP', 'PARTIAL_CONDENSING_OSQP', 'PARTIAL_CONDENSING_CLARABEL', 'FULL_CONDENSING_QPOASES']:
    n_iter_list = []
    timings_list = []
    for qp_file, qp_sol_file in sqp_qp_sol_pairs_single_phase:
        solve_and_check_qp_sol(qp_file, qp_sol_file)

for qp_solver in ['PARTIAL_CONDENSING_HPIPM', 'FULL_CONDENSING_HPIPM', 'PARTIAL_CONDENSING_DAQP']:
    n_iter_list = []
    timings_list = []
    for qp_file, qp_sol_file in sqp_qp_sol_pairs_multi_phase:
        solve_and_check_qp_sol(qp_file, qp_sol_file)
