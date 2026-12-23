"""Test qp_diagnostics on a linear-quadratic OCP whose QP data is known as numpy matrices.

Linear discrete dynamics  x_{k+1} = A x_k + B u_k,
stage cost                0.5 x^T Q x + u^T S x + 0.5 u^T R u   (R indefinite),
terminal cost             0.5 x^T Q_e x,
box constraints           -1 <= u <= 1.
"""
import os
import numpy as np
import casadi as ca
from acados_template import AcadosOcp, AcadosOcpSolver, AcadosModel

HERE = os.path.dirname(os.path.abspath(__file__))

# LQ problem data
A = np.array([[1.0, 0.1],
              [0.0, 1.0]])
B = np.array([[0.005, 0.1],
              [0.1,   0.0]])
Q = np.diag([1.0, 0.5])
R = np.array([[-0.2, 0.05],
              [0.05, 0.5]])
S = np.array([[0.1, 0.0],
              [0.0, 0.05]])
Q_e = np.diag([2.0, 1.0])
X0 = np.array([0.5, -0.3])
U_MAX = 1.0


def set_ocp(N: int = 5) -> AcadosOcp:
    nx, nu = B.shape
    model = AcadosModel()
    model.name = 'qp_diag_test'
    model.x = ca.SX.sym('x', nx)
    model.u = ca.SX.sym('u', nu)
    x, u = model.x, model.u
    model.disc_dyn_expr = ca.mtimes(ca.DM(A), x) + ca.mtimes(ca.DM(B), u)

    ocp = AcadosOcp()
    ocp.model = model
    ocp.cost.cost_type = 'EXTERNAL'
    ocp.cost.cost_type_e = 'EXTERNAL'
    ocp.model.cost_expr_ext_cost = 0.5 * ca.mtimes([x.T, ca.DM(Q), x]) + ca.mtimes([u.T, ca.DM(S), x]) + 0.5 * ca.mtimes([u.T, ca.DM(R), u])
    ocp.model.cost_expr_ext_cost_e = 0.5 * ca.mtimes([x.T, ca.DM(Q_e), x])
    ocp.constraints.x0 = X0
    ocp.constraints.lbu = -U_MAX * np.ones(nu)
    ocp.constraints.ubu = U_MAX * np.ones(nu)
    ocp.constraints.idxbu = np.arange(nu)

    opts = ocp.solver_options
    opts.N_horizon = N
    opts.tf = float(N)
    opts.cost_scaling = np.ones(N + 1)
    opts.integrator_type = 'DISCRETE'
    opts.qp_solver = 'PARTIAL_CONDENSING_HPIPM'
    opts.hessian_approx = 'EXACT'
    opts.regularize_method = 'NO_REGULARIZE'
    opts.nlp_solver_type = 'SQP'
    opts.nlp_solver_max_iter = 1
    return ocp


def eig_stats(blocks):
    eigs = [np.linalg.eigvalsh(b) for b in blocks]
    return np.array([e.min() for e in eigs]), np.array([e.max() for e in eigs])


def riccati_reference(N: int):
    """Riccati recursion on the numpy matrices: returns M_0..M_{N-1} and P_1..P_N."""
    P = Q_e
    M_list, P_list = [None] * N, [None] * (N + 1)
    P_list[N] = P
    for k in reversed(range(N)):
        M = R + B.T @ P @ B
        G = S + B.T @ P @ A
        M_list[k] = M
        P = Q + A.T @ P @ A - G.T @ np.linalg.solve(M, G)
        P_list[k] = 0.5 * (P + P.T)
    return M_list, P_list[1:]


def test_qp_diagnostics():
    ocp = set_ocp()
    N = ocp.solver_options.N_horizon
    nu = B.shape[1]

    solver = AcadosOcpSolver(ocp, verbose=False)
    for k in range(N):
        solver.set(k, 'u', 0.5 * np.ones(nu))
    status = solver.solve()
    print(f'acados status {status}')

    # FULL_HESSIAN
    H = np.block([[R, S], [S.T, Q]])
    ref_min, ref_max = eig_stats([H] * N + [Q_e])
    full = solver.qp_diagnostics('FULL_HESSIAN')
    assert np.allclose(full.min_eigv_stage, ref_min) and np.allclose(full.max_eigv_stage, ref_max)

    # PROJECTED_HESSIAN, with_barrier=False
    ref_M, ref_P = riccati_reference(N)
    ref_min, ref_max = eig_stats(ref_M)
    ref_min_P = min(np.linalg.eigvalsh(p).min() for p in ref_P)
    acados_no_barrier = solver.qp_diagnostics('PROJECTED_HESSIAN', with_barrier=False)
    assert len(acados_no_barrier.min_eigv_stage) == N
    assert np.allclose(acados_no_barrier.min_eigv_stage, ref_min, atol=1e-10)
    assert np.allclose(acados_no_barrier.max_eigv_stage, ref_max, atol=1e-10)
    assert np.isclose(acados_no_barrier.min_eigv_P_global, ref_min_P)
    assert acados_no_barrier.min_eigv_global < 0, 'Riccati reduced Hessian should be indefinite'

    # PROJECTED_HESSIAN, with_barrier=True
    acados_barrier = solver.qp_diagnostics('PROJECTED_HESSIAN', with_barrier=True)
    P_hpipm = [solver.get_from_qp_in(k, 'P') for k in range(1, N + 1)]
    for k in range(N):
        Lr = np.tril(solver.get_from_qp_in(k, 'Lr'))
        M_bar = Lr @ Lr.T
        P_next = P_hpipm[k]
        if k > 0:
            G = S + B.T @ P_next @ A
            P_k = Q + A.T @ P_next @ A - G.T @ np.linalg.solve(M_bar, G)
            assert np.allclose(P_k, P_hpipm[k - 1], rtol=1e-6, atol=1e-8), f'HPIPM P inconsistent at stage {k}'

    print(f'{"stage":>5} | {"no barrier":>11} | {"np ref":>11} | {"barrier":>13}')
    for k in range(N):
        print(f'{k:5d} | {acados_no_barrier.min_eigv_stage[k]:+11.6f} | {ref_min[k]:+11.6f} | '
              f'{acados_barrier.min_eigv_stage[k]:+13.6f}')

if __name__ == '__main__':
    test_qp_diagnostics()
