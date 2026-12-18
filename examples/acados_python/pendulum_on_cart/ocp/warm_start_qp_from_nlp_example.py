#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# The 2-Clause BSD License
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice,
# this list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
# this list of conditions and the following disclaimer in the documentation
# and/or other materials provided with the distribution.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.;
#

# Closed-loop swing-up of the pendulum on a cart, solved with SQP and PARTIAL_CONDENSING_HPIPM:
# every QP is solved cold (reference), or every QP after the first one is warm started from the NLP iterate
# (nlp_solver_warm_start_qp_from_nlp) with the uniform or the row-scaled shift of lam and t.
# The example checks that the warm-started solvers give the same closed-loop trajectory and fewer
# interior-point iterations in total.

import sys
sys.path.insert(0, '../common')

import casadi as ca
import numpy as np
from acados_template import AcadosOcp, AcadosOcpSolver, AcadosSim, AcadosSimSolver
from pendulum_model import export_pendulum_ode_model


def formulate_ocp(x0: np.ndarray, Tf: float = 1.0, N: int = 20) -> AcadosOcp:
    ocp = AcadosOcp()
    model = export_pendulum_ode_model()
    ocp.model = model

    nx = model.x.rows()
    nu = model.u.rows()

    # cost
    Q_mat = 2*np.diag([1e3, 1e3, 1e-2, 1e-2])
    R_mat = 2*np.diag([1e-2])
    ocp.cost.cost_type = 'NONLINEAR_LS'
    ocp.model.cost_y_expr = ca.vertcat(model.x, model.u)
    ocp.cost.yref = np.zeros((nx+nu,))
    ocp.cost.W = ca.diagcat(Q_mat, R_mat).full()
    ocp.cost.cost_type_e = 'NONLINEAR_LS'
    ocp.model.cost_y_expr_e = model.x
    ocp.cost.yref_e = np.zeros((nx,))
    ocp.cost.W_e = Q_mat

    # hard input bounds
    Fmax = 80
    ocp.constraints.lbu = np.array([-Fmax])
    ocp.constraints.ubu = np.array([+Fmax])
    ocp.constraints.idxbu = np.array([0])
    ocp.constraints.x0 = x0

    # soft nonlinear constraint on the cart position and velocity: |p + 0.1 v| <= 1
    ocp.model.con_h_expr = model.x[0] + 0.1 * model.x[2]
    ocp.constraints.lh = np.array([-1.0])
    ocp.constraints.uh = np.array([1.0])
    ocp.constraints.idxsh = np.array([0])
    ocp.cost.zl = 1e2 * np.ones((1,))
    ocp.cost.zu = 1e2 * np.ones((1,))
    ocp.cost.Zl = 1e1 * np.ones((1,))
    ocp.cost.Zu = 1e1 * np.ones((1,))

    # options
    ocp.solver_options.tf = Tf
    ocp.solver_options.N_horizon = N
    ocp.solver_options.integrator_type = 'ERK'
    ocp.solver_options.nlp_solver_type = 'SQP'
    ocp.solver_options.hessian_approx = 'GAUSS_NEWTON'
    ocp.solver_options.qp_solver = 'PARTIAL_CONDENSING_HPIPM'
    ocp.solver_options.qp_solver_cond_N = N
    ocp.solver_options.nlp_solver_max_iter = 100
    ocp.solver_options.tol = 1e-8
    ocp.solver_options.qp_tol = 1e-10
    ocp.solver_options.qp_solver_iter_max = 200
    return ocp


def closed_loop(warm_start: str, Nsim: int = 60):
    x0 = np.array([0.0, np.pi, 0.0, 0.0])
    ocp = formulate_ocp(x0)
    if warm_start != 'COLD':
        ocp.solver_options.nlp_solver_warm_start_qp_from_nlp = True
        ocp.solver_options.nlp_solver_warm_start_qp_shift_type = warm_start
    ocp.code_gen_options.code_export_directory = f'c_generated_code_warm_start_{warm_start.lower()}'
    ocp.code_gen_options.json_file = f'acados_ocp_warm_start_{warm_start.lower()}.json'
    solver = AcadosOcpSolver(ocp, verbose=False)

    sim = AcadosSim.from_ocp(ocp)
    sim.code_gen_options.code_export_directory = 'c_generated_code_warm_start_sim'
    sim.code_gen_options.json_file = 'acados_sim_warm_start.json'
    integrator = AcadosSimSolver(sim, verbose=False)

    x_traj = [x0]
    u_traj = []
    sqp_iter = 0
    qp_iter = 0
    fallbacks = 0
    for _ in range(Nsim):
        # raises if the solver does not converge
        u = solver.solve_for_x0(x_traj[-1])
        n_sqp = solver.get_stats('sqp_iter')
        sqp_iter += n_sqp
        qp_iter += int(np.sum(solver.get_stats('qp_iter')[1:n_sqp+1]))
        fallbacks += solver.get_stats('qp_warm_start_fallbacks')
        u_traj.append(u)
        x_traj.append(integrator.simulate(x=x_traj[-1], u=u))
    return np.array(x_traj), np.array(u_traj), sqp_iter, qp_iter, fallbacks


def main():
    results = {}
    for warm_start in ['COLD', 'UNIFORM', 'ROW_SCALED']:
        results[warm_start] = closed_loop(warm_start)
        _, _, sqp_iter, qp_iter, fallbacks = results[warm_start]
        print(f'{warm_start:>10}: SQP iterations {sqp_iter}, QP (IPM) iterations {qp_iter}, warm-start fallbacks {fallbacks}')

    x_ref, u_ref, _, qp_iter_cold, _ = results['COLD']
    for warm_start in ['UNIFORM', 'ROW_SCALED']:
        x, u, _, qp_iter, _ = results[warm_start]
        dx = np.max(np.abs(x - x_ref))
        du = np.max(np.abs(u - u_ref))
        print(f'{warm_start:>10}: max closed-loop deviation from cold: x {dx:.2e}, u {du:.2e}')
        if dx > 1e-5 or du > 1e-3:
            raise AssertionError(f'{warm_start}: closed-loop trajectory differs from the cold-started solver.')
        if qp_iter >= qp_iter_cold:
            raise AssertionError(f'{warm_start}: expected fewer QP iterations than with cold QP solves ({qp_iter} >= {qp_iter_cold}).')


if __name__ == '__main__':
    main()
