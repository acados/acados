# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

# qpOASES_e uses statically sized arrays (QPOASES_NVMAX, QPOASES_NCMAX).
# QPs exceeding these limits must lead to a QP solver failure instead of a segfault,
# see https://github.com/acados/acados/issues/2002

import sys
import os
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'pendulum_on_cart', 'ocp'))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'pendulum_on_cart', 'common'))
from acados_template import AcadosOcpOptions, AcadosOcpSolver
from time_optimal_swing_up import formulate_ocp

ACADOS_QP_FAILURE = 4


def main():
    # time optimal swing up from issue #2002: the fully condensed QP has more variables than QPOASES_NVMAX
    opts = AcadosOcpOptions()
    opts.qp_solver = 'FULL_CONDENSING_QPOASES'
    opts.hessian_approx = 'EXACT'
    opts.regularize_method = 'MIRROR'
    opts.integrator_type = 'ERK'
    opts.nlp_solver_type = 'SQP_WITH_FEASIBLE_QP'
    opts.nlp_solver_max_iter = 5
    opts.globalization = 'FUNNEL_L1PEN_LINESEARCH'
    opts.globalization_full_step_dual = True
    opts.globalization_funnel_use_merit_fun_only = False

    ocp = formulate_ocp(opts)
    ocp.model.name = 'time_optimal_swing_up_qpoases'
    ocp.code_gen_options.code_export_directory = 'c_generated_code_time_optimal_swing_up_qpoases'
    ocp.code_gen_options.json_file = 'time_optimal_swing_up_qpoases.json'
    N = ocp.solver_options.N_horizon

    solver = AcadosOcpSolver(ocp, verbose=False)
    for i in range(N):
        solver.set(i, "x", np.array([0.0, np.pi, 0.0, 0.0, 1.0]))
        solver.set(i, "u", np.array([0.0]))
    solver.set(N, "x", np.array([0.0, np.pi, 0.0, 0.0, 1.0]))

    status = solver.solve()
    assert status == ACADOS_QP_FAILURE, \
        f"expected status {ACADOS_QP_FAILURE} (QP failure) for nv > QPOASES_NVMAX, got {status}"
    print("test_qpoases_max_dims: OK")


if __name__ == '__main__':
    main()
