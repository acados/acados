#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

"""
Mixed-integer OCP with one binary and one continuous input and dwell-time constraints on the binary input.

Model: two coupled thermal masses (deviations from ambient), x = [T1, T2],
    T1+ = T1 + dt * (-k12 (T1 - T2) + P_HEAT * s + G_TRIM * c)
    T2+ = T2 + dt * ( k12 (T1 - T2) - k2 T2)
with inputs u = [c, s]:
    c in [0, 1]    continuous trim heating (index 0)
    s in {0, 1}    on/off heater (index 1, binary), min uptime 3, min downtime 2 (in time steps)

The solver (AcadosMixedIntegerOcpSolver) augments the state with the history of s only: nx_aug = 2 + 3.

Checks:
  1. structure: the history only contains the binary input,
  2. MIQP solution == best of all binary sequences that satisfy the dwell times (brute force, independent check),
     for several initial states and control histories,
  3. relaxed problem is a lower bound; binary horizon,
  4. closed loop: the applied heater signal respects the dwell times,
  5. multiphase formulation (N_horizon_binary at creation): same solution as the single-phase formulation with the
     binary horizon set at solve time, with and without switching penalty; closed loop with shift_solution,
  6. solver options: DDP is rejected, SQP_RTI requires FIXED_STEP with step length 1; SQP forces the full MIQP
     step (force_full_step) with any globalization, which stays active in the other solves,
  7. l1 switching penalty w_lin |b_{k-1} - b_k| via soft linear constraints: slack layout next to soft constraints of
     the user, slacks equal |b_{k-1} - b_k|, MIQP solution == brute force including the penalty; same solution with
     the multiphase formulation,
  8. every switch is penalized equally, for any cost_scaling and cost type,
  9. options set at runtime are kept by the MIQP solve.
"""

import itertools

import casadi as ca
import numpy as np
import pytest

from acados_template import AcadosModel, AcadosOcp, AcadosOcpSolver
from acados_template import AcadosMixedIntegerOcpSolver, DwellTime, SwitchingPenalty

N = 8
N_BIN = 3  # binary horizon of the multiphase formulation
DT = 1.0
MIN_UP, MIN_DOWN = 3, 2
K12, K2 = 0.3, 0.15
P_HEAT, G_TRIM = 0.6, 0.05
T_REF = 1.0
DWELL_TIMES = {1: DwellTime(min_uptime=MIN_UP, min_downtime=MIN_DOWN)}  # the heater s = u[1]
A = np.array([[1 - DT * K12, DT * K12], [DT * K12, 1 - DT * (K12 + K2)]])
B = DT * np.array([[G_TRIM, P_HEAT], [0.0, 0.0]])  # u = [c, s]


def create_ocp(name: str, mixed_integer: bool, nlp_solver_type: str = "SQP_RTI",
               globalization: str = "FIXED_STEP", fixed_step_length: float = 1.0) -> AcadosOcp:
    model = AcadosModel()
    model.name = name
    x = ca.SX.sym("x", 2)
    u = ca.SX.sym("u", 2)  # [c (continuous), s (binary)]
    model.x, model.u = x, u
    model.disc_dyn_expr = ca.DM(A) @ x + ca.DM(B) @ u

    ocp = AcadosOcp()
    ocp.model = model
    ocp.name = name
    ocp.code_gen_options.code_export_directory = f"c_generated_code_{name}"
    ocp.code_gen_options.json_file = f"{name}.json"

    opts = ocp.solver_options
    opts.N_horizon = N
    opts.tf = N * DT
    opts.integrator_type = "DISCRETE"
    opts.nlp_solver_type = nlp_solver_type  # the problem is a QP, one RTI iteration solves it
    opts.globalization = globalization
    opts.globalization_fixed_step_length = fixed_step_length
    opts.hessian_approx = "GAUSS_NEWTON"
    opts.qp_solver = "PARTIAL_CONDENSING_DAQP" if mixed_integer else "FULL_CONDENSING_DAQP"

    # LINEAR_LS cost on y = [T1, c, s]: tests the lifting of Vx to the augmented state
    cost = ocp.cost
    cost.cost_type = cost.cost_type_e = "LINEAR_LS"
    cost.Vx = np.array([[1.0, 0.0], [0.0, 0.0], [0.0, 0.0]])
    cost.Vu = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    cost.W = np.diag([10.0, 0.5, 0.05])
    cost.yref = np.array([T_REF, 0.0, 0.0])
    cost.Vx_e = np.array([[1.0, 0.0]])
    cost.W_e = np.array([[10.0]])
    cost.yref_e = np.array([T_REF])

    con = ocp.constraints
    con.x0 = np.zeros(2)  # original size: the history is initialized "off" or passed to solve_for_x0
    # input bounds; the binary input s is u[1]
    con.idxbu = np.array([0, 1])
    con.lbu = np.array([0.0, 0.0])
    con.ubu = np.array([1.0, 1.0])
    # state bound on T1 (tests the shift of idxbx) and a linear constraint on T2 (tests the lifting of C)
    con.idxbx, con.lbx, con.ubx = np.array([0]), np.array([-5.0]), np.array([1.8])
    con.C, con.D = np.array([[0.0, 1.0]]), np.zeros((1, 2))
    con.lg, con.ug = np.array([-5.0]), np.array([1.4])
    if mixed_integer:
        con.idxbinu = np.array([1])
    return ocp


def dwell_ok(hist_newest_first, s_seq) -> bool:
    """Independent check: every run of the heater signal that is completed inside the horizon lasts long enough.
    A run that starts at index i (with a known predecessor) and is ended by a switch at index j < len(history + s)
    needs j - i >= min_uptime (ones) or min_downtime (zeros)."""
    seq = list(reversed(hist_newest_first)) + list(s_seq)
    n_hist = len(hist_newest_first)
    for start in range(1, len(seq)):
        if seq[start] == seq[start - 1]:
            continue
        need = MIN_UP if seq[start] == 1 else MIN_DOWN
        for j in range(start + 1, len(seq)):
            if seq[j] != seq[start]:
                if j >= n_hist and j - start < need:  # the switch happens at a decision stage
                    return False
                break
    return True


def make_solvers():
    mi = AcadosMixedIntegerOcpSolver(
        create_ocp("mi_dwell", mixed_integer=True),
        dwell_times=DWELL_TIMES,
    )
    # note: the brute force below also tries binary sequences that make the QP infeasible, the solver reports these
    reference = AcadosOcpSolver(create_ocp("ref_dwell", mixed_integer=False), verbose=False)
    return mi, reference


def solve_fixed_binary(reference: AcadosOcpSolver, x0, s_seq):
    """Reference: fix the binary input at every stage and solve the remaining convex QP."""
    for k, s in enumerate(s_seq):
        reference.constraints_set(k, "lbu", np.array([0.0, s]))
        reference.constraints_set(k, "ubu", np.array([1.0, s]))
    reference.reset()
    reference.set(0, "lbx", x0)
    reference.set(0, "ubx", x0)
    status = reference.solve()
    return status, reference.get_cost()


def n_switches(hist_newest_first, s_seq) -> int:
    seq = [hist_newest_first[0]] + list(s_seq)  # b_{-1}, b_0, ..., b_{N-1}
    return int(np.sum(np.abs(np.diff(seq))))


def brute_force(reference: AcadosOcpSolver, x0, hist, w_lin: float = 0.0):
    """Best cost, including the l1 switching penalty, and sequence among all that satisfy the dwell times."""
    best, best_seq = np.inf, None
    for s_seq in itertools.product([0, 1], repeat=N):
        if not dwell_ok(hist, s_seq):
            continue
        status, cost = solve_fixed_binary(reference, x0, s_seq)
        cost += w_lin * n_switches(hist, s_seq)
        if status == 0 and cost < best:
            best, best_seq = cost, s_seq
    return best, best_seq


def binary_sequence(solver: AcadosMixedIntegerOcpSolver, n: int = N) -> np.ndarray:
    """Heater signal at the first n stages, checked to be binary."""
    s = np.array([solver.get(k, "u")[1] for k in range(n)])
    assert np.all(np.minimum(np.abs(s), np.abs(s - 1)) < 1e-8), f"not binary: {s}"
    return np.round(s).astype(int)


def test_structure(mi: AcadosMixedIntegerOcpSolver):
    assert list(mi.history_inputs) == [1], "history only for the binary input"
    assert mi.N_u_history == max(MIN_UP, MIN_DOWN)
    assert mi.get(0, "x").shape == (2,)
    assert mi.get(0, "x", full_iterate=True).shape == (2 + 3,)
    assert mi.get(0, "u").shape == (2,)  # binary and continuous input, nothing else
    assert mi.get_u_history().shape == (3, 1)
    # unchanged by the augmentation: the ocp keeps its linear constraint on T2 and the bound on T1
    assert mi.ocp.dims.nx == 5 and mi.ocp.dims.nu == 2
    assert mi.ocp.constraints.C.shape[1] == 5 and np.all(mi.ocp.constraints.idxbx == 3)
    print("structure ok")


def test_against_brute_force(mi: AcadosMixedIntegerOcpSolver, reference: AcadosOcpSolver):
    cases = [
        (np.array([0.0, 0.0]), [0, 0, 0]),  # off for a long time
        (np.array([0.2, 0.1]), [1, 0, 0]),  # just switched on: must stay on for two more steps
        (np.array([0.4, 0.3]), [0, 1, 1]),  # just switched off: must stay off for one more step
        (np.array([0.1, 0.0]), [1, 1, 0]),  # on for two steps: may switch off after one more
        (np.array([0.7, 0.5]), [1, 1, 1]),  # on long enough
    ]
    for x0, hist in cases:
        u_history = np.array(hist, dtype=float).reshape(3, 1)  # row i = u_{k-1-i}[binary inputs]
        mi.solve_for_x0(x0, u_history=u_history)
        s_mi = binary_sequence(mi)
        cost_mi = mi.get_cost()
        assert dwell_ok(hist, s_mi), f"{x0}, {hist}: dwell times violated by {s_mi}"
        assert np.allclose(mi.get_u_history(0), u_history)  # history at stage 0 is what we passed

        best, best_seq = brute_force(reference, x0, hist)
        assert abs(cost_mi - best) <= 1e-6 * max(1.0, abs(best)), \
            f"{x0}, {hist}: MIQP cost {cost_mi} (s = {s_mi}) vs brute force {best} (s = {best_seq})"
        print(f"x0 = {x0}, hist = {hist}: s = {s_mi}, cost = {cost_mi:.6f} == brute force {best:.6f}")

        # relaxed problem: lower bound, dwell times and binary constraints are dropped
        mi.solve_for_x0_relaxed(x0, u_history=u_history)
        cost_relaxed = mi.get_cost()
        assert cost_relaxed <= cost_mi + 1e-8

        # binary horizon: binary + dwell constraints at the first stages only
        mi.solve_for_x0(x0, u_history=u_history, N_horizon_binary=3)
        assert dwell_ok(hist, binary_sequence(mi, 3))
        assert cost_relaxed - 1e-8 <= mi.get_cost() <= cost_mi + 1e-8  # between relaxed and fully binary
    print("brute force comparison ok")


def test_fixed_binaries(mi: AcadosMixedIntegerOcpSolver, reference: AcadosOcpSolver):
    """solve_fixed_binaries keeps the binaries of the current trajectory and optimizes the rest."""
    x0, u_history = np.array([0.2, 0.1]), np.array([1, 0, 0], dtype=float).reshape(3, 1)

    def check_bounds_restored():
        for k in range(N):
            assert np.allclose(mi.constraints_get(k, "lbu"), [0.0, 0.0])
            assert np.allclose(mi.constraints_get(k, "ubu"), [1.0, 1.0])

    mi.solve_for_x0(x0, u_history=u_history)
    s_seq = np.round([mi.get(k, "u")[1] for k in range(N)]).astype(int)
    cost_mi = mi.get_cost()

    # perturb the continuous input, the binaries stay as they are
    for k in range(N):
        mi.set(k, "u", np.array([0.5, s_seq[k]]))
    mi.solve_for_x0_fixed_binaries(x0, u_history=u_history)
    s_fixed = np.array([mi.get(k, "u")[1] for k in range(N)])
    assert np.allclose(s_fixed, s_seq, atol=1e-10), f"binaries changed: {s_fixed} vs {s_seq}"
    # the binaries are optimal, so the continuous optimum for them is the MIQP optimum
    assert abs(mi.get_cost() - cost_mi) <= 1e-6 * max(1.0, abs(cost_mi))
    _, cost_ref = solve_fixed_binary(reference, x0, s_seq)
    assert abs(mi.get_cost() - cost_ref) <= 1e-6 * max(1.0, abs(cost_ref))
    check_bounds_restored()

    # binary horizon: only the stages < N_bin are fixed, a fractional binary at a later stage is fine
    N_bin = 3
    for k in range(N):
        mi.set(k, "u", np.array([0.5, s_seq[k] if k < N_bin else 0.5]))
    mi.solve_for_x0_fixed_binaries(x0, u_history=u_history, N_horizon_binary=N_bin)
    s_h = np.array([mi.get(k, "u")[1] for k in range(N)])
    assert np.allclose(s_h[:N_bin], s_seq[:N_bin], atol=1e-10), f"binaries in the horizon changed: {s_h}"
    # later binaries are relaxed: lower bound on the fully fixed cost
    assert mi.get_cost() <= cost_mi + 1e-8
    check_bounds_restored()

    # a trajectory that violates the binary constraints cannot be fixed; no bounds are changed
    mi.set(N // 2, "u", np.array([0.0, 0.5]))
    with pytest.raises(ValueError, match=f"stage {N // 2}"):
        mi.solve_fixed_binaries()
    check_bounds_restored()
    print("fixed binaries ok")


def test_closed_loop(mi: AcadosMixedIntegerOcpSolver, n_steps: int = 50):
    """Regulate T1 to a reference that changes in time; the applied heater signal must respect the dwell times."""
    x = np.zeros(2)
    u_history = np.zeros((mi.N_u_history, 1))
    applied, traj = [], [x.copy()]
    for step in range(n_steps):
        t_ref = T_REF if step < 35 else 0.3
        for k in range(N):
            mi.cost_set(k, "yref", np.array([t_ref, 0.0, 0.0]))
        mi.cost_set(N, "yref", np.array([t_ref]))
        u0 = mi.solve_for_x0(x, u_history=u_history)
        s = int(round(u0[1]))
        assert abs(u0[1] - s) < 1e-8
        applied.append(s)
        u_history = mi.update_u_history(u_history, u0)
        x = A @ x + B @ u0
        traj.append(x.copy())
    applied = np.array(applied)
    assert dwell_ok([0] * mi.N_u_history, applied), f"dwell times violated: {applied}"
    n_switches = int(np.sum(np.abs(np.diff(applied))))
    assert n_switches >= 2, "the example should actually switch"
    # the explicit run-length check on the closed-loop signal
    runs = [(v, len(list(g))) for v, g in itertools.groupby(applied)]
    for v, length in runs[1:-1]:  # first run depends on the initial history, last run may continue
        assert length >= (MIN_UP if v == 1 else MIN_DOWN), f"run of {v} with length {length}"
    print("closed loop heater signal:", "".join(map(str, applied)))
    print("closed loop ok; max T1 =", max(t[0] for t in traj))


def test_solver_option_checks(mi: AcadosMixedIntegerOcpSolver):
    """DDP is not supported. SQP_RTI does not support force_full_step: only FIXED_STEP globalization with step
    length 1 is allowed."""
    # the checks raise before any code is generated
    invalid = [
        ("mi_ddp", dict(nlp_solver_type="DDP"), "DDP"),
        ("mi_rti_merit", dict(globalization="MERIT_BACKTRACKING"), "FIXED_STEP"),
        ("mi_rti_half_step", dict(fixed_step_length=0.5), "globalization_fixed_step_length"),
    ]
    for name, options, match in invalid:
        with pytest.raises(ValueError, match=match):
            AcadosMixedIntegerOcpSolver(create_ocp(name, True, **options), dwell_times=DWELL_TIMES)
    with pytest.raises(ValueError, match="globalization_fixed_step_length"):
        mi.options_set("globalization_fixed_step_length", 0.5)
    print("solver option checks ok")


def make_sqp_solvers():
    """SQP solvers with globalizations that shorten the step: MERIT_BACKTRACKING and FIXED_STEP with length 0.5."""
    merit = AcadosMixedIntegerOcpSolver(
        create_ocp("mi_sqp_merit", True, nlp_solver_type="SQP", globalization="MERIT_BACKTRACKING"),
        dwell_times=DWELL_TIMES)
    half_step = AcadosMixedIntegerOcpSolver(
        create_ocp("mi_sqp_half_step", True, nlp_solver_type="SQP", fixed_step_length=0.5), dwell_times=DWELL_TIMES)
    return merit, half_step


def test_force_full_step(half_step: AcadosMixedIntegerOcpSolver):
    """With step length 0.5, the MIQP step is still taken in full, and force_full_step is restored afterwards."""
    x0, u_history = np.array([0.2, 0.1]), np.array([1, 0, 0], dtype=float).reshape(3, 1)
    # step length changes at runtime are allowed for SQP
    half_step.options_set("globalization_fixed_step_length", 0.5)

    for user_force_full_step in [False, True]:
        half_step.options_set("force_full_step", user_force_full_step)
        half_step.reset()
        half_step.solve_for_x0(x0, u_history=u_history)
        s = binary_sequence(half_step)
        assert dwell_ok(u_history[:, 0], s), f"dwell times violated by {s}"

        # relaxed solve from scratch: the user setting of force_full_step applies again
        half_step.reset()
        half_step.solve_for_x0_relaxed(x0, u_history=u_history)
        sqp_iter = half_step.get_stats("sqp_iter")
        if user_force_full_step:
            assert sqp_iter <= 2, f"full steps solve the QP in one iteration, got {sqp_iter}"
        else:
            assert sqp_iter > 2, f"half steps need several iterations, got {sqp_iter}"
    half_step.options_set("force_full_step", False)
    print("force full step ok")


def make_multiphase_solvers(switching_penalty: bool):
    """Single-phase solver (binary horizon set at solve time) and multiphase solver (binary horizon N_BIN)."""
    kwargs = dict(dwell_times=DWELL_TIMES)
    if switching_penalty:
        kwargs["switching_penalties"] = {1: SwitchingPenalty(w_lin=0.01, w_quad=0.2)}
    tag = "_sw" if switching_penalty else ""
    single = AcadosMixedIntegerOcpSolver(create_ocp(f"mi_single{tag}", mixed_integer=True), **kwargs)
    multi = AcadosMixedIntegerOcpSolver(create_ocp(f"mi_multi{tag}", mixed_integer=True),
                                        N_horizon_binary=N_BIN, **kwargs)
    return single, multi


def test_multiphase_structure(multi: AcadosMixedIntegerOcpSolver, switching_penalty: bool):
    n_tail = 1 if switching_penalty else 0
    # extra transition stage N_BIN without inputs: the solver has N + 1 stages
    assert multi.is_multiphase and multi.N_horizon_binary == N_BIN and multi.N == N + 1
    assert multi.N_horizon_original == N and multi.transition_stage == N_BIN
    assert multi.ocp.N_list == [N_BIN, 1, N - N_BIN]
    assert multi.ocp.mocp_opts.integrator_type == ["DISCRETE"] * 3
    assert [multi.stage_index(k) for k in range(N + 1)] == list(range(N_BIN)) + list(range(N_BIN + 1, N + 2))
    assert [multi.n_history_at(k) for k in range(N + 2)] == [3] * (N_BIN + 1) + [n_tail] * (N + 1 - N_BIN)
    assert multi.get(N_BIN, "u").shape == (0,)
    for k in range(N + 2):
        assert multi.get(k, "x").shape == (2,)
        assert multi.get(k, "x", full_iterate=True).shape == (2 + multi.n_history_at(k),)
    assert multi.get_flat("x").shape == (2 * (N + 2),)
    assert multi.get_u_history(N_BIN).shape == (3, 1)
    # beyond the binary horizon
    with pytest.raises(ValueError):
        multi.get_u_history(N_BIN + 1)
    with pytest.raises(ValueError):
        multi.solve(N_horizon_binary=N_BIN + 1)
    print(f"multiphase structure ok (switching penalty: {switching_penalty})")


def test_multiphase_matches_single_phase(single: AcadosMixedIntegerOcpSolver, multi: AcadosMixedIntegerOcpSolver):
    """The history after the binary horizon is not needed: both formulations have the same solution."""
    cases = [(np.array([0.0, 0.0]), [0, 0, 0]), (np.array([0.2, 0.1]), [1, 0, 0]), (np.array([0.4, 0.3]), [0, 1, 1])]
    for x0, hist in cases:
        u_history = np.array(hist, dtype=float).reshape(3, 1)
        for N_bin in [N_BIN, 1]:  # binary horizon of the multiphase solver, and a shorter one at solve time
            single.reset()
            multi.reset()
            single.solve_for_x0(x0, u_history=u_history, N_horizon_binary=N_bin)
            multi.solve_for_x0(x0, u_history=u_history, N_horizon_binary=None if N_bin == N_BIN else N_bin)
            assert abs(single.get_cost() - multi.get_cost()) <= 1e-8 * max(1.0, abs(single.get_cost()))
            assert np.allclose(single.get_flat("u"), multi.get_flat("u"), atol=1e-7)  # transition: no inputs
            x_multi = np.concatenate([multi.get(multi.stage_index(k), "x") for k in range(N + 1)])
            assert np.allclose(single.get_flat("x"), x_multi, atol=1e-7)
            # the transition only drops the history: nodes N_BIN and N_BIN + 1 hold the same original state
            assert np.allclose(multi.get(N_BIN, "x"), multi.get(N_BIN + 1, "x"), atol=1e-10)
            assert dwell_ok(hist, binary_sequence(multi, N_bin))

        # relaxed and fixed-binaries solves
        single.solve_for_x0_relaxed(x0, u_history=u_history)
        multi.solve_for_x0_relaxed(x0, u_history=u_history)
        assert abs(single.get_cost() - multi.get_cost()) <= 1e-8 * max(1.0, abs(single.get_cost()))
        multi.solve_for_x0(x0, u_history=u_history)
        cost_mi = multi.get_cost()
        multi.solve_for_x0_fixed_binaries(x0, u_history=u_history)
        assert abs(multi.get_cost() - cost_mi) <= 1e-6 * max(1.0, abs(cost_mi))
    print("multiphase == single phase ok")


def test_multiphase_closed_loop(single: AcadosMixedIntegerOcpSolver, multi: AcadosMixedIntegerOcpSolver,
                                n_steps: int = 50):
    """Closed loop with warm start by shift_solution: the history states of the shifted iterate are consistent and
    the applied inputs are the ones of the single-phase formulation with the same binary horizon."""
    x = np.zeros(2)
    u_history = np.zeros((multi.N_u_history, 1))
    applied = []
    for step in range(n_steps):
        t_ref = T_REF if step < 35 else 0.3
        for k in range(N):  # stages of the original OCP, multi has the extra transition stage
            for solver in (single, multi):
                solver.cost_set(solver.stage_index(k), "yref",
                                np.concatenate(([t_ref, 0.0, 0.0], solver.switching_yref)))
        for solver in (single, multi):
            solver.cost_set(solver.stage_index(N), "yref", np.array([t_ref]))
        u0 = multi.solve_for_x0(x, u_history=u_history)
        u0_single = single.solve_for_x0(x, u_history=u_history, N_horizon_binary=N_BIN)
        assert np.allclose(u0, u0_single, atol=1e-7), f"step {step}: {u0} vs {u0_single}"
        applied.append(int(round(u0[1])))
        u_history = multi.update_u_history(u_history, u0)
        x = A @ x + B @ u0
        multi.shift_solution()
        # shifted iterate: the history at stage 0 is the one of the next step, the history dynamics hold
        assert np.allclose(multi.get_u_history(0), u_history)
        histories = [multi.get_u_history(0)]
        for k in range(N):
            histories.append(multi.update_u_history(histories[-1], multi.get(multi.stage_index(k), "u")))
        for stage in range(multi.N + 1):
            n_hist = multi.n_history_at(stage)
            assert np.allclose(multi.get(stage, "x", full_iterate=True)[:n_hist],
                               multi._history_states(stage, histories[multi._original_node(stage)]))
    applied = np.array(applied)
    assert dwell_ok([0] * multi.N_u_history, applied), f"dwell times violated: {applied}"
    print("multiphase closed loop heater signal:", "".join(map(str, applied)))


W_L1 = 0.05  # weight of the l1 switching penalty


def create_ocp_with_user_slacks(name: str) -> AcadosOcp:
    """create_ocp with an inactive soft bound on T2 and an inactive soft linear constraint, to test that the slacks
    of the l1 switching penalty are placed after those of the user (path: [sbx, sg], initial stage: [sg])."""
    ocp = create_ocp(name, mixed_integer=True)
    con, cost = ocp.constraints, ocp.cost
    con.idxbx, con.lbx, con.ubx = np.array([0, 1]), np.array([-5.0, -100.0]), np.array([1.8, 100.0])
    con.idxsbx = np.array([1])
    con.C = np.vstack((con.C, [[1.0, 1.0]]))
    con.D = np.vstack((con.D, np.zeros((1, 2))))
    con.lg, con.ug = np.append(con.lg, -100.0), np.append(con.ug, 100.0)
    con.idxsg = np.array([1])
    cost.zl, cost.zu, cost.Zl, cost.Zu = [np.array(v) for v in ([5.0, 6.0], [5.0, 6.0], [1.0, 2.0], [1.0, 2.0])]
    cost.zl_0, cost.zu_0, cost.Zl_0, cost.Zu_0 = [np.array(v) for v in ([6.0], [6.0], [2.0], [2.0])]
    return ocp


def test_l1_switching_penalty(reference: AcadosOcpSolver):
    for bad in (dict(w_lin=-1.0), dict(w_quad=-1.0), dict(), dict(w_lin=0.0, w_quad=0.0)):
        with pytest.raises(ValueError):
            SwitchingPenalty(**bad)

    # LINEAR_LS cost with w_quad = 0: the l1 term needs no least-squares residual
    mi = AcadosMixedIntegerOcpSolver(create_ocp_with_user_slacks("mi_l1"), dwell_times=DWELL_TIMES,
                                     switching_penalties={1: SwitchingPenalty(w_lin=W_L1)})
    ocp = mi.ocp
    assert ocp.dims.ny == 3 and mi.switching_yref.size == 0, "no quadratic residual for w_quad = 0"
    assert list(mi.switching_slack_idx) == [2], "l1 row appended after the linear constraints of the user"
    assert list(ocp.constraints.idxsg) == [1, 2]
    assert np.allclose(ocp.cost.zl, [5.0, 6.0, W_L1]) and np.allclose(ocp.cost.zu, [5.0, 6.0, W_L1])
    assert np.allclose(ocp.cost.Zl, [1.0, 2.0, 0.0]) and np.allclose(ocp.cost.Zu, [1.0, 2.0, 0.0])
    assert np.allclose(ocp.cost.zl_0, [6.0, W_L1]) and np.allclose(ocp.cost.Zl_0, [2.0, 0.0])
    assert ocp.dims.ns == 3 and ocp.dims.ns_0 == 2

    cases = [(np.array([0.0, 0.0]), [0, 0, 0]), (np.array([0.2, 0.1]), [1, 0, 0]),
             (np.array([0.7, 0.5]), [1, 1, 1])]
    for x0, hist in cases:
        u_history = np.array(hist, dtype=float).reshape(3, 1)
        mi.reset()
        mi.solve_for_x0(x0, u_history=u_history)
        s_mi = binary_sequence(mi)
        assert dwell_ok(hist, s_mi)

        # the slacks of the l1 rows are |b_{k-1} - b_k| (stage 0: after the soft g row of the user, else after
        # the soft bx and g rows); the slacks of the user are inactive
        b = [hist[0]] + list(s_mi)
        for k in range(N):
            sl, su = mi.get(k, "sl"), mi.get(k, "su")
            j = 1 if k == 0 else 2
            assert abs(sl[j] + su[j] - abs(b[k] - b[k + 1])) < 1e-7, f"stage {k}: sl = {sl}, su = {su}, b = {b}"
            assert np.all(np.abs(np.delete(sl + su, j)) < 1e-7)
        cost_mi = mi.get_cost()

        best, best_seq = brute_force(reference, x0, hist, W_L1)
        assert abs(cost_mi - best) <= 1e-6 * max(1.0, abs(best)), \
            f"{x0}, {hist}: MIQP cost {cost_mi} (s = {s_mi}) vs brute force {best} (s = {best_seq})"
        print(f"x0 = {x0}, hist = {hist}: s = {s_mi}, {n_switches(hist, s_mi)} switches, "
              f"cost = {cost_mi:.6f} == brute force {best:.6f}")

        # fixed binaries: same cost, the l1 term is part of it
        mi.solve_for_x0_fixed_binaries(x0, u_history=u_history)
        assert abs(mi.get_cost() - cost_mi) <= 1e-6 * max(1.0, abs(cost_mi))
    print("l1 switching penalty ok")


def test_l1_switching_penalty_multiphase_with_user_slacks():
    """The slack penalties of the user, including the ones of the initial stage, are consistent in all phases."""
    x0, u_history = np.array([0.2, 0.1]), np.array([1, 0, 0], dtype=float).reshape(3, 1)
    kwargs = dict(dwell_times=DWELL_TIMES, switching_penalties={1: SwitchingPenalty(w_lin=W_L1)})
    single = AcadosMixedIntegerOcpSolver(create_ocp_with_user_slacks("mi_l1_single"), **kwargs)
    multi = AcadosMixedIntegerOcpSolver(create_ocp_with_user_slacks("mi_l1_multi"), N_horizon_binary=N_BIN, **kwargs)
    single.solve_for_x0(x0, u_history=u_history, N_horizon_binary=N_BIN)
    multi.solve_for_x0(x0, u_history=u_history)
    assert abs(single.get_cost() - multi.get_cost()) <= 1e-8 * max(1.0, abs(single.get_cost()))
    assert np.allclose(single.get_flat("u"), multi.get_flat("u"), atol=1e-7)


# cost_scaling at the stages 0, ..., N; None: default, i.e. the time steps
COST_SCALINGS = {"time_steps": None, "non_uniform": np.append(np.linspace(0.5, 2.0, N), 1.0)}


def create_scaled_ocp(name: str, mixed_integer: bool, scaling, cost_type: str = "LINEAR_LS") -> AcadosOcp:
    """create_ocp with time step 0.5, the given cost_scaling, and an equivalent path cost of type cost_type."""
    ocp = create_ocp(name, mixed_integer)
    ocp.solver_options.tf = 0.5 * N  # the dynamics are discrete, only the default cost_scaling changes
    if scaling is not None:
        ocp.solver_options.cost_scaling = scaling
    model, cost = ocp.model, ocp.cost
    y, W = ca.vertcat(model.x[0], model.u), ca.DM(cost.W)
    cost.cost_type = cost_type
    if cost_type == "NONLINEAR_LS":
        model.cost_y_expr = y
    elif cost_type == "CONVEX_OVER_NONLINEAR":
        r = ca.SX.sym("r", 3)
        model.cost_y_expr, model.cost_r_in_psi_expr, model.cost_psi_expr = y, r, 0.5 * r.T @ W @ r
    elif cost_type == "EXTERNAL":
        res = y - ca.DM(cost.yref)
        model.cost_expr_ext_cost = 0.5 * res.T @ W @ res
        ocp.solver_options.hessian_approx = "EXACT"
    return ocp


@pytest.mark.parametrize("scaling", COST_SCALINGS)
def test_switches_are_penalized_equally(scaling):
    """The switching penalty per switch is w_lin + 0.5 w_quad, whatever the cost_scaling of its stage."""
    x0, hist = np.array([0.2, 0.1]), [1, 0, 0]
    u_history = np.array(hist, dtype=float).reshape(3, 1)
    w_lin, w_quad = 0.03, 0.08
    reference = AcadosOcpSolver(create_scaled_ocp(f"ref_{scaling}", False, COST_SCALINGS[scaling]), verbose=False)
    best, _ = brute_force(reference, x0, hist, w_lin + 0.5 * w_quad)

    for cost_type in ("LINEAR_LS", "NONLINEAR_LS", "CONVEX_OVER_NONLINEAR", "EXTERNAL"):
        mi = AcadosMixedIntegerOcpSolver(
            create_scaled_ocp(f"mi_{scaling}_{cost_type}", True, COST_SCALINGS[scaling], cost_type),
            dwell_times=DWELL_TIMES, switching_penalties={1: SwitchingPenalty(w_lin=w_lin, w_quad=w_quad)})
        assert mi.switching_yref.size == (1 if scaling == "time_steps" else 0)
        for reset_numerical_values in (False, True):
            mi.reset(reset_numerical_values=reset_numerical_values)
            mi.solve_for_x0(x0, u_history=u_history)
            assert n_switches(hist, binary_sequence(mi)) > 0, "the penalty should be active"
            assert abs(mi.get_cost() - best) <= 1e-6 * max(1.0, abs(best)), cost_type

        # the penalty is the same for a switch at any stage
        for k_switch in range(2, N):
            s_seq = [1] * k_switch + [0] * (N - k_switch)
            for k in range(N):
                mi.set(k, "u", np.array([0.5, s_seq[k]]))
            mi.solve_for_x0_fixed_binaries(x0, u_history=u_history, fail_on_nonzero_status=False,
                                           print_stats_on_failure=False)
            status, cost = solve_fixed_binary(reference, x0, s_seq)
            assert mi.status == status
            if status == 0:
                assert abs(mi.get_cost() - cost - (w_lin + 0.5 * w_quad)) <= 1e-6, f"{cost_type}, {k_switch}"


@pytest.mark.parametrize("penalty", [dict(w_quad=0.2), dict(w_lin=0.01, w_quad=0.2)], ids=["quad", "lin_quad"])
def test_non_uniform_scaling_multiphase(penalty):
    """Stagewise slack penalties next to slacks of the user: single-phase and multiphase formulation agree."""
    x0, u_history = np.array([0.2, 0.1]), np.array([1, 0, 0], dtype=float).reshape(3, 1)
    scaling = COST_SCALINGS["non_uniform"]
    tag = "_".join(penalty)
    solvers = []
    for name, kwargs in (("single", {}), ("multi", dict(N_horizon_binary=N_BIN))):
        ocp = create_ocp_with_user_slacks(f"mi_nonuni_{name}_{tag}")
        ocp.solver_options.cost_scaling = scaling
        solvers.append(AcadosMixedIntegerOcpSolver(ocp, dwell_times=DWELL_TIMES,
                                                   switching_penalties={1: SwitchingPenalty(**penalty)}, **kwargs))
    single, multi = solvers
    for solver in solvers:
        for k in range(N):
            stage = solver.stage_index(k)
            user_zl, user_Zl = ([6.0], [2.0]) if k == 0 else ([5.0, 6.0], [1.0, 2.0])
            for name, user, weight in (("zl", user_zl, penalty.get("w_lin", 0.0)), ("Zl", user_Zl, penalty["w_quad"])):
                expected = np.append(user, weight / scaling[k])
                assert np.allclose(solver.cost_get(stage, name), expected)
                assert np.allclose(solver.cost_get(stage, name.replace("l", "u")), expected)
        solver.solve_for_x0(x0, u_history=u_history, N_horizon_binary=N_BIN)
    assert abs(single.get_cost() - multi.get_cost()) <= 1e-7 * max(1.0, abs(single.get_cost()))
    assert np.allclose(single.get_flat("u"), multi.get_flat("u"), atol=1e-6)


def test_switching_penalty_needs_positive_scaling():
    scaling = np.ones(N + 1)
    scaling[2] = 0.0
    with pytest.raises(ValueError, match="positive"):
        AcadosMixedIntegerOcpSolver(create_scaled_ocp("mi_zero_scaling", True, scaling),
                                    switching_penalties={1: SwitchingPenalty(w_lin=1.0)})


@pytest.mark.parametrize("option, value", [("max_iter", 3), ("nlp_solver_max_iter", 3), ("tol_stat", 1e-1)])
def test_runtime_options_are_kept(half_step, option, value):
    """The MIQP solve changes these options temporarily and restores the values set by the user."""
    x0, u_history = np.array([0.2, 0.1]), np.array([1, 0, 0], dtype=float).reshape(3, 1)

    def relaxed_iterations():
        half_step.reset()
        half_step.solve_for_x0_relaxed(x0, u_history=u_history, fail_on_nonzero_status=False,
                                       print_stats_on_failure=False)
        return half_step.get_stats("sqp_iter")

    half_step.reset(reset_solver_options=True)
    default_iterations = relaxed_iterations()
    half_step.options_set(option, value)
    iterations = relaxed_iterations()
    assert iterations < default_iterations
    half_step.solve_for_x0(x0, u_history=u_history)
    assert relaxed_iterations() == iterations

    # resetting the options restores the initial values, also after a MIQP solve
    half_step.reset(reset_solver_options=True)
    half_step.solve_for_x0(x0, u_history=u_history)
    assert relaxed_iterations() == default_iterations


@pytest.fixture(scope="module")
def solvers():
    return make_solvers()


@pytest.fixture
def mi(solvers):
    solvers[0].reset()
    return solvers[0]


@pytest.fixture
def reference(solvers):
    return solvers[1]


@pytest.fixture(scope="module")
def sqp_solvers():
    return make_sqp_solvers()


@pytest.fixture
def merit(sqp_solvers):
    sqp_solvers[0].reset()
    return sqp_solvers[0]


@pytest.fixture
def half_step(sqp_solvers):
    sqp_solvers[1].reset()
    return sqp_solvers[1]


def test_sqp_merit_against_brute_force(merit, reference):
    test_against_brute_force(merit, reference)


def test_sqp_merit_fixed_binaries(merit, reference):
    test_fixed_binaries(merit, reference)


@pytest.fixture(scope="module", params=[False, True], ids=["no_switching", "switching"])
def multiphase_solvers(request):
    return (*make_multiphase_solvers(request.param), request.param)


@pytest.fixture
def switching_penalty(multiphase_solvers):
    return multiphase_solvers[2]


@pytest.fixture
def single(multiphase_solvers):
    multiphase_solvers[0].reset()
    return multiphase_solvers[0]


@pytest.fixture
def multi(multiphase_solvers):
    multiphase_solvers[1].reset()
    return multiphase_solvers[1]
