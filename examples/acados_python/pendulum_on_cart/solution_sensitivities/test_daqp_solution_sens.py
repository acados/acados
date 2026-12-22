# Solution sensitivities with PARTIAL_CONDENSING_DAQP: du_0/dp_global (adjoint and forward) at the solution of a
# Gauss-Newton SQP, against PARTIAL_CONDENSING_HPIPM. At the input bound, DAQP gives the exact (zero) derivative; with
# tau_min > 0 it smooths the derivative (not the solution).
import numpy as np
from acados_template import AcadosOcpSolver
from sensitivity_utils import export_parametric_ocp

FMAX, TAU_MIN = 80.0, 1e-2


def create_solver(qp_solver: str, hessian_approx: str, tau_min: float = 0.0):
    ocp = export_parametric_ocp(N_horizon=20, T_horizon=0.8, Fmax=FMAX, hessian_approx=hessian_approx, qp_solver_ric_alg=0)
    ocp.solver_options.qp_solver = qp_solver
    ocp.solver_options.tau_min = tau_min
    ocp.model.name = f"pendulum_{qp_solver.split('_')[-1]}_{hessian_approx}_{int(tau_min > 0)}".lower()
    ocp.code_gen_options.code_export_directory = f'c_generated_code_{ocp.model.name}'
    ocp.code_gen_options.json_file = f'{ocp.model.name}.json'
    return AcadosOcpSolver(ocp, verbose=False)


def gradients(nominal, sens_solvers, x0: np.ndarray, p: float):
    """u_0 and du_0/dp per sensitivity solver"""
    nominal.reset()
    for s in [nominal] + sens_solvers:
        s.set_p_global_and_precompute_dependencies(np.array([p]))
        s.set(0, "lbx", x0)
        s.set(0, "ubx", x0)
    assert nominal.solve() == 0
    grads = []
    for sens in sens_solvers:
        sens.set_iterate(nominal.get_iterate(-1))
        assert sens.setup_qp_matrices_and_factorize() in (0, 2)
        adj = sens.eval_adjoint_solution_sensitivity([], [(0, np.ones((1, 1)))]).item()
        forw = sens.eval_solution_sensitivity(0, "p_global")['sens_u'].item()
        assert abs(adj - forw) <= 1e-8*(1 + abs(adj)), f"adjoint {adj}, forward {forw} ({sens.ocp.model.name})"
        grads.append(adj)
    return nominal.get(0, 'u').item(), grads


def main():
    DAQP, HPIPM = 'PARTIAL_CONDENSING_DAQP', 'PARTIAL_CONDENSING_HPIPM'
    daqp = create_solver(DAQP, 'GAUSS_NEWTON'), [create_solver(DAQP, 'EXACT'), create_solver(DAQP, 'EXACT', TAU_MIN)]
    hpipm = create_solver(HPIPM, 'GAUSS_NEWTON'), [create_solver(HPIPM, 'EXACT')]
    rng = np.random.default_rng(0)
    saturated = 0
    for _ in range(20):
        x0 = np.array([0.0, np.pi / 12, 0.0, 0.0]) + 0.1*rng.uniform(-1, 1, 4)
        p = rng.uniform(0.8, 1.5)
        u, (g, g_smooth) = gradients(*daqp, x0, p)
        u_h, (g_h,) = gradients(*hpipm, x0, p)
        print(f"u0 {u: .6f}, du0/dp DAQP {g: .8e} (smoothed {g_smooth: .8e}), HPIPM {g_h: .8e}")
        assert abs(u - u_h) <= 1e-5*(1 + abs(u_h))
        if abs(u) > FMAX - 1e-6:
            saturated += 1
            assert abs(g) <= 1e-8
        else:
            assert abs(g - g_h) <= 1e-5*(1 + abs(g_h))
            assert abs(g_smooth - g) <= 2e-2*(1 + abs(g))
    assert 0 < saturated < 10


if __name__ == "__main__":
    main()
