#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

"""
Check of the dwell-time rows without compiling anything: every binary sequence and every history is evaluated
against the generated linear constraints and compared with a direct run-length definition of the dwell times.

Covers uniform and non-uniform time grids (time steps that are integer multiples of time_steps[0]), several
binary inputs with different dwell times next to a continuous input, and rejection of invalid grids.
"""

import itertools
import warnings

import casadi as ca
import numpy as np
import pytest

from acados_template import ACADOS_INFTY, AcadosModel, AcadosOcp
from acados_template.acados_miocp_solver import (DwellTime, formulate_mixed_integer_problem,
                                                  reformulate_ocp_with_dwell_times)


def make_ocp(time_steps, nb: int = 1) -> AcadosOcp:
    """x = [x1, x2], u = [c, b_0, ..., b_{nb-1}]: one continuous input, nb binary inputs (indices 1..nb)."""
    time_steps = np.asarray(time_steps, dtype=float)
    model = AcadosModel()
    model.name = "dwell_test"
    x = ca.SX.sym("x", 2)
    c = ca.SX.sym("c")
    b = ca.SX.sym("b", nb)
    model.x, model.u = x, ca.vertcat(c, b)
    model.disc_dyn_expr = x + ca.vertcat(c, 0)

    ocp = AcadosOcp()
    ocp.model = model
    opts = ocp.solver_options
    opts.N_horizon = len(time_steps)
    opts.time_steps = time_steps
    opts.tf = float(np.sum(time_steps))
    opts.integrator_type = "DISCRETE"
    opts.qp_solver = "PARTIAL_CONDENSING_DAQP"

    con = ocp.constraints
    con.x0 = np.zeros(2)
    con.idxbu = np.arange(1 + nb)
    con.lbu = np.concatenate(([-1.0], np.zeros(nb)))
    con.ubu = np.ones(1 + nb)
    con.idxbinu = np.arange(1, 1 + nb)
    # data that has to be lifted to the augmented state
    con.idxbx, con.lbx, con.ubx = np.array([1]), np.array([-5.0]), np.array([5.0])
    con.C, con.D = np.array([[0.0, 1.0]]), np.zeros((1, 1 + nb))
    con.lg, con.ug = np.array([-3.0]), np.array([3.0])
    return ocp


def reformulate(time_steps, specs):
    ocp = make_ocp(time_steps, nb=len(specs))
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="ocp.constraints.x0 has the original size")
        info = reformulate_ocp_with_dwell_times(ocp, specs)
    return ocp, info


def truth(hist, b, q, spec: DwellTime) -> bool:
    """Direct definition. hist: past values, newest first. b: values at the nodes of the horizon.
    q: duration of every node in multiples of dt0; past samples last dt0 each.
    - after a switch, the new value must be kept for min_uptime / min_downtime
      (a switch that happens at a node of the horizon must not come too early),
    - no run of ones (zeros) that ends at a node of the horizon lasts longer than max_uptime (max_downtime)."""
    n_hist = len(hist)
    vals = list(reversed(hist)) + list(b)
    durs = [1] * n_hist + [int(v) for v in q]
    for n in range(len(b)):
        t = n_hist + n
        for s in range(1, t + 1):
            elapsed = sum(durs[s:t])
            if vals[s] == 1 and vals[s - 1] == 0 and elapsed < spec.min_uptime and vals[t] != 1:
                return False
            if vals[s] == 0 and vals[s - 1] == 1 and elapsed < spec.min_downtime and vals[t] != 0:
                return False
        for limit, value in [(spec.max_uptime, 1), (spec.max_downtime, 0)]:
            if limit is None:
                continue
            run, i = 0, t
            while i >= 0 and vals[i] == value:
                run += durs[i]
                i -= 1
            if run > limit:
                return False
    return True


def rows_feasible(info, ocp, hist_by_input, b_by_input, tol: float = 1e-9) -> bool:
    """Evaluate C x_aug + D u at every stage for the dwell rows. hist_by_input[m] is newest first and belongs to
    info.history_inputs[m]; the history blocks of the state are [u_{k-1}[hist inputs], u_{k-2}[...], ..., x]."""
    con = ocp.constraints
    nb, H = len(info.history_inputs), info.N_u_history
    N = len(b_by_input[0])
    nu = ocp.model.u.shape[0]
    vals = [list(reversed(h)) + list(b) for h, b in zip(hist_by_input, b_by_input)]
    for k in range(N):
        x_aug = np.zeros(info.n_history + info.nx_original)
        for j in range(H):
            for m in range(nb):
                x_aug[j * nb + m] = vals[m][H + k - 1 - j]
        u = np.zeros(nu)
        for m, i in enumerate(info.history_inputs):
            u[i] = vals[m][H + k]
        g = (con.C @ x_aug + con.D @ u)[info.dwell_idx]
        if np.any(g < info.dwell_lg[k] - tol) or np.any(g > info.dwell_ug[k] + tol):
            return False
    return True


UNIFORM = [1] * 6
NON_UNIFORM = [1, 1, 1, 2, 2, 4]
MIN_UP_DOWN = DwellTime(min_uptime=2, min_downtime=3)
ALL_LIMITS = DwellTime(min_uptime=2, min_downtime=2, max_uptime=3, max_downtime=4)
# (time steps in multiples of dt0, spec); the non-uniform grids make the time elapsed between nodes differ from the
# number of nodes, and some grids have single nodes that last longer than the limits.
# The specs with several limits also cover the single-limit cases.
CASES = [
    (UNIFORM, MIN_UP_DOWN),
    (UNIFORM, ALL_LIMITS),
    (NON_UNIFORM, MIN_UP_DOWN),
    (NON_UNIFORM, DwellTime(max_uptime=2)),
    (NON_UNIFORM, ALL_LIMITS),
    ([1, 1, 2, 2, 3, 3], DwellTime(min_uptime=4, min_downtime=2, max_uptime=5, max_downtime=3)),
    ([1, 2, 6, 6], DwellTime(max_uptime=3, max_downtime=2)),
]


def _case_id(case) -> str:
    ts, spec = case
    return f"{ts}-{spec}"


def check_exhaustive(time_steps, spec: DwellTime, dt0: float = 1.0) -> None:
    """Compare rows and definition for all histories and all binary sequences."""
    ocp, info = reformulate(dt0 * np.asarray(time_steps, dtype=float), {1: spec})
    H, N = info.N_u_history, len(time_steps)
    assert H == spec.history_length
    for hist in itertools.product([0, 1], repeat=H):
        for b in itertools.product([0, 1], repeat=N):
            got = rows_feasible(info, ocp, [list(hist)], [list(b)])
            expected = truth(list(hist), list(b), time_steps, spec)
            assert got == expected, (
                f"time steps {time_steps}, {spec}, history {hist}, b {b}: rows say {got}, definition says {expected}"
            )


# one pytest case per grid and dwell time, so that a failure names the configuration
@pytest.mark.parametrize("case", CASES, ids=_case_id)
def test_exhaustive_single_input(case):
    time_steps, spec = case
    check_exhaustive(time_steps, spec)


def test_dt0_is_not_one():
    """Durations are multiples of time_steps[0], whatever its value."""
    check_exhaustive(NON_UNIFORM, DwellTime(min_uptime=3, max_uptime=3, min_downtime=2), dt0=0.05)


def test_non_uniform_grid_needs_several_max_windows():
    """On a non-uniform grid, the max uptime / downtime window changes along the horizon: more than one row."""
    _, info_uniform = reformulate(UNIFORM, {1: DwellTime(max_uptime=3)})
    _, info_non_uniform = reformulate(NON_UNIFORM, {1: DwellTime(max_uptime=3)})
    assert len(info_uniform.dwell_idx) == 1
    assert len(info_non_uniform.dwell_idx) > 1


@pytest.mark.parametrize("time_steps", [UNIFORM, NON_UNIFORM], ids=["uniform", "non_uniform"])
def test_registered_bounds(time_steps):
    """Direct use of formulate_up_down_time_constraints: rows with the same bounds at all stages are active without
    any further call, rows with varying bounds are registered inactive."""
    ocp = make_ocp(time_steps)
    _, u_blocks = ocp.reformulate_with_history(N_u_history=4, idxu=np.array([1]))
    idx, lg, ug = ocp.formulate_up_down_time_constraints(
        ocp.model.u[1], [block[0] for block in u_blocks], min_uptime=2, min_downtime=3, max_uptime=3, max_downtime=4)
    con = ocp.constraints
    assert lg.shape == ug.shape == (len(time_steps), len(idx))
    constant = np.all((lg == lg[0]) & (ug == ug[0]), axis=0)
    assert np.all(constant) == (time_steps is UNIFORM) and np.any(constant)
    assert np.array_equal(con.lg[idx], np.where(constant, lg[0], -ACADOS_INFTY))
    assert np.array_equal(con.ug[idx], np.where(constant, ug[0], ACADOS_INFTY))
    assert np.all((np.abs(con.lg[idx]) < ACADOS_INFTY) | (np.abs(con.ug[idx]) < ACADOS_INFTY) == constant)
    assert con.lg[0] == -3.0 and con.ug[0] == 3.0  # row of the user


def test_two_binary_inputs_random():
    """Two binary inputs with different dwell times on a non-uniform grid, next to a continuous input."""
    rng = np.random.default_rng(1)
    ts = [1, 1, 1, 1, 2, 2, 2]
    specs = {1: DwellTime(min_uptime=3, max_downtime=4), 2: DwellTime(min_downtime=2, max_uptime=3)}
    ocp, info = reformulate(ts, specs)
    assert list(info.history_inputs) == [1, 2] and info.N_u_history == 4
    n_feasible = 0
    n_samples = 2000  # the rows of each input are covered exhaustively above
    for _ in range(n_samples):
        hist = [list(rng.integers(0, 2, info.N_u_history)) for _ in range(2)]
        b = []
        for _m in range(2):  # sticky random sequences, so that runs occur
            seq, value = [], rng.integers(0, 2)
            for _k in range(len(ts)):
                if rng.random() < 0.3:
                    value = 1 - value
                seq.append(int(value))
            b.append(seq)
        got = rows_feasible(info, ocp, hist, b)
        expected = truth(hist[0], b[0], ts, specs[1]) and truth(hist[1], b[1], ts, specs[2])
        assert got == expected, (hist, b, got, expected)
        n_feasible += got
    assert 0 < n_feasible < n_samples  # both outcomes are tested


def test_history_only_for_inputs_with_requirements():
    ocp, info = reformulate([1] * 5, {1: DwellTime(), 2: DwellTime(min_uptime=3)})
    assert list(info.history_inputs) == [2]
    assert info.n_history == 3 and ocp.model.x.shape[0] == 2 + 3
    assert np.all(ocp.constraints.idxbx == 1 + 3) and ocp.constraints.C.shape[1] == 5  # lifted


@pytest.mark.parametrize("dt0", [0.05, 0.1])
def test_grid_from_shooting_nodes(dt0):
    """Time steps computed from shooting nodes have rounding errors, which must not be taken for decreasing steps."""
    multiples = [1] * 5 + [2] * 5
    ocp = make_ocp(dt0 * np.array(multiples))
    opts = ocp.solver_options
    opts.shooting_nodes = np.concatenate(([0.0], np.cumsum(opts.time_steps)))
    opts.time_steps = np.array([])
    opts.tf = float(opts.shooting_nodes[-1])
    assert np.any(np.diff(np.diff(opts.shooting_nodes)) < 0), "the test needs a grid with rounding errors"
    spec = {1: DwellTime(min_uptime=3, max_uptime=4)}
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="ocp.constraints.x0 has the original size")
        info = reformulate_ocp_with_dwell_times(ocp, spec)
    _, expected = reformulate(multiples, spec)
    assert np.array_equal(info.dwell_lg, expected.dwell_lg) and np.array_equal(info.dwell_ug, expected.dwell_ug)


def test_invalid_grids_are_rejected():
    spec = {1: DwellTime(min_uptime=3)}
    with pytest.raises(ValueError, match="integer multiple"):
        reformulate([1.0, 1.5, 2.0], spec)
    with pytest.raises(ValueError, match="non-decreasing"):
        reformulate([2, 1, 1], spec)


@pytest.mark.parametrize("tail", [[1.5, 2.5], [0.5, 0.5], [2, 6]], ids=["non_multiple", "decreasing", "coarse"])
def test_grid_after_binary_horizon_is_arbitrary(tail):
    """Multiphase formulation: the dwell-time rows only depend on the time steps of the binary horizon."""
    binary_grid = [1, 1, 1, 2]
    spec = {1: DwellTime(min_uptime=2, max_uptime=3)}
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="ocp.constraints.x0 has the original size")
        mocp, info = formulate_mixed_integer_problem(make_ocp(binary_grid + tail), len(binary_grid), spec)
    _, expected = reformulate(binary_grid, spec)
    assert info.is_multiphase and info.n_dwell_stages == len(binary_grid)
    assert np.array_equal(info.dwell_idx, expected.dwell_idx)
    assert np.array_equal(info.dwell_lg, expected.dwell_lg) and np.array_equal(info.dwell_ug, expected.dwell_ug)
    assert np.allclose(mocp.solver_options.time_steps, binary_grid + [0.0] + tail)
