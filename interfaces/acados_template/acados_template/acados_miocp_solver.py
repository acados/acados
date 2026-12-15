#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import copy
import warnings
from dataclasses import dataclass, field
from typing import Dict, List, Mapping, Optional, Tuple, Union

import casadi as ca
import numpy as np

from .acados_ocp import AcadosOcp
from .acados_multiphase_ocp import AcadosMultiphaseOcp
from .acados_ocp_iterate import AcadosOcpFlattenedIterate, AcadosOcpIterate, AcadosOcpIterates
from .acados_ocp_solver import AcadosOcpSolver
from .utils import ACADOS_INFTY, check_up_down_times, status_to_str, up_down_time_history_length


# Dwell-time specification
@dataclass(frozen=True)
class DwellTime:
    """
    Dwell-time requirements of one binary input, in multiples of dt0 = solver_options.time_steps[0].

    :param min_uptime: minimum time the input stays 1 after switching on (<= 1: no constraint).
    :param min_downtime: minimum time the input stays 0 after switching off (<= 1: no constraint).
    :param max_uptime: maximum time the input may stay 1 (None: no constraint).
    :param max_downtime: maximum time the input may stay 0 (None: no constraint).
    """
    min_uptime: int = 0
    min_downtime: int = 0
    max_uptime: Optional[int] = None
    max_downtime: Optional[int] = None

    def __post_init__(self):
        checked = check_up_down_times(self.min_uptime, self.min_downtime, self.max_uptime, self.max_downtime)
        for name, value in zip(("min_uptime", "min_downtime", "max_uptime", "max_downtime"), checked):
            object.__setattr__(self, name, value)

    @property
    def history_length(self) -> int:
        """Number of past samples of the input that the constraints need."""
        return up_down_time_history_length(self.min_uptime, self.min_downtime, self.max_uptime, self.max_downtime)


# Switching-penalty specification
@dataclass(frozen=True)
class SwitchingPenalty:
    """
    Switching penalty of one binary input b. At every stage k = 0, ..., N-1 the cost

        w_lin * |b_{k-1} - b_k| + 0.5 * w_quad * (b_{k-1} - b_k)^2

    is added, where b_{-1} is the previous input given by the control history (see ``u_history``).
    There is no term at the terminal stage, since there is no input b_N.

    The l1 term is implemented exactly via a soft linear constraint 0 <= b_{k-1} - b_k <= 0 with slack penalty
    w_lin on both slacks, see ``AcadosMixedIntegerOcpSolver``.

    :param w_lin: weight of the l1 penalty (>= 0).
    :param w_quad: weight of the quadratic penalty (>= 0, keeps the QP convex).
    """
    w_lin: float = 0.0
    w_quad: float = 0.0

    def __post_init__(self):
        for name in ("w_lin", "w_quad"):
            value = getattr(self, name)
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)):
                raise TypeError(f"{name} must be a real number, got {value!r}.")
            value = float(value)
            if not np.isfinite(value):
                raise ValueError(f"{name} must be finite, got {value}.")
            object.__setattr__(self, name, value)
        if self.w_lin < 0.0:
            raise ValueError(f"w_lin is the weight of an l1 penalty and must be >= 0, got {self.w_lin}.")
        if self.w_quad < 0.0:
            raise ValueError(f"w_quad must be >= 0 to keep the QP convex, got {self.w_quad}.")

    @property
    def is_active(self) -> bool:
        return self.w_lin != 0.0 or self.w_quad != 0.0


# Reformulation of the OCP (no solver needed, can be tested on its own)
@dataclass
class DwellTimeReformulation:
    """Result of :py:func:`reformulate_ocp_with_dwell_times`."""
    nx_original: int
    binary_inputs: np.ndarray  # indices of binary inputs in u (ocp.constraints.idxbinu)
    dwell_times: Dict[int, DwellTime]  # dwell times per binary input
    history_inputs: np.ndarray  # binary inputs with history in the state, in the order of the history blocks
    N_u_history: int  # number of past samples stored for each of the history_inputs
    has_x0: bool
    dwell_idx: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))  # rows of g of the dwell constraints
    dwell_lg: Optional[np.ndarray] = None  # (N, len(dwell_idx)) stagewise lower bounds when the constraints are active
    dwell_ug: Optional[np.ndarray] = None  # (N, len(dwell_idx)) stagewise upper bounds when the constraints are active
    switching_penalties: Dict[int, SwitchingPenalty] = field(default_factory=dict)  # penalty per binary input
    switching_inputs: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))  # inputs with active penalty
    # Reference entries appended to yref for the quadratic switching residuals of LINEAR_LS / NONLINEAR_LS stages
    switching_yref: np.ndarray = field(default_factory=lambda: np.array([], dtype=float))
    # rows of g (soft, idxsg) of the l1 switching penalty, one per input with w_lin > 0 (same in every phase)
    switching_l1_idx: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))
    idxbu: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))  # constraints.idxbu of the original OCP
    N_horizon: int = 0
    # Binary and dwell-time constraints are formulated at the stages 0, ..., N_horizon_binary - 1 (N_horizon: all)
    N_horizon_binary: int = 0
    # Multiphase formulation: phase 0 (stages 0, ..., N_horizon_binary - 1) has the full history and the dwell-time
    # constraints, the transition stage N_horizon_binary has the full history and drops it in its dynamics, the
    # remaining stages only keep the previous value of the inputs with switching penalty (tail_history_inputs).
    is_multiphase: bool = False
    N_list: List[int] = field(default_factory=list)  # phases of the multiphase OCP
    tail_history_inputs: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))

    @property
    def n_history(self) -> int:
        """Number of history states at the stages with the full history."""
        return self.N_u_history * len(self.history_inputs)

    @property
    def n_dwell_stages(self) -> int:
        """Number of stages (from stage 0) that carry the dwell-time rows."""
        return self.N_horizon_binary if self.is_multiphase else self.N_horizon

    def has_full_history(self, stage: int) -> bool:
        """True if the state at ``stage`` contains the full history of ``history_inputs``."""
        return not self.is_multiphase or stage <= self.N_horizon_binary

    def n_history_at(self, stage: int) -> int:
        """Number of history states at ``stage``."""
        return self.n_history if self.has_full_history(stage) else len(self.tail_history_inputs)


# Switching cost, for every cost type
_LS_COST_TYPES = ("LINEAR_LS", "NONLINEAR_LS")
_SWITCHING_COST_TYPES = _LS_COST_TYPES + ("CONVEX_OVER_NONLINEAR", "EXTERNAL")


def _is_set(value) -> bool:
    """True if a (numpy or casadi) value is given and non-empty."""
    if value is None:
        return False
    numel = getattr(value, "numel", None)
    return (numel() if callable(numel) else np.size(value)) > 0


def _symbolic_size(sym) -> int:
    return int(sym.shape[0]) if _is_set(sym) else 0


def _switching_cost_stages(cost) -> List[str]:
    """
    Attribute suffixes of the cost definitions the penalty has to be added to: '' for the path cost and '_0' for
    the initial cost. If cost_type_0 is None the initial stage shares the path cost, so '' covers it.
    """
    return [""] if cost.cost_type_0 is None else ["", "_0"]


def _stage_cost_type(cost, suffix: str) -> str:
    return cost.cost_type_0 if suffix == "_0" else cost.cost_type


def _check_switching_cost_supported(ocp: AcadosOcp, penalties: Mapping[int, SwitchingPenalty]) -> None:
    """Fail early, before the OCP is modified."""
    cost, model = ocp.cost, ocp.model
    for suffix in _switching_cost_stages(cost):
        cost_type = _stage_cost_type(cost, suffix)
        where = "initial cost (cost_type_0)" if suffix == "_0" else "path cost (cost_type)"
        if cost_type not in _SWITCHING_COST_TYPES:
            raise NotImplementedError(f"Switching penalties are not supported for the {where} of type {cost_type!r}.")
        if cost_type == "EXTERNAL" and _is_set(getattr(model, f"cost_expr_ext_cost_custom_hess{suffix}", None)):
            raise NotImplementedError(
                f"Switching penalties are not supported together with cost_expr_ext_cost_custom_hess{suffix}: "
                "the custom Hessian would miss the Hessian of the penalty."
            )
        if cost_type == "CONVEX_OVER_NONLINEAR" and _is_set(getattr(model, f"cost_conl_custom_outer_hess{suffix}", None)):
            raise NotImplementedError(
                f"Switching penalties are not supported together with cost_conl_custom_outer_hess{suffix}: "
                "the outer Hessian would have the wrong dimension."
            )
    if any(p.w_lin > 0.0 for p in penalties.values()):
        for suffix in ("", "_0"):
            if any(_is_set(getattr(model, f"cost_{name}_expr{suffix}", None)) for name in ("zl", "zu", "Zl", "Zu")):
                raise NotImplementedError(
                    f"The l1 switching penalty (w_lin > 0) adds soft constraints, which is not supported together "
                    f"with slack penalties given as expressions (model.cost_zl_expr{suffix}, ...). "
                    f"Use cost.zl{suffix}, ... instead."
                )


def _ls_ny(cost, suffix: str) -> int:
    W = np.asarray(getattr(cost, f"W{suffix}"))
    return int(W.shape[0]) if W.ndim == 2 else 0


def _stack_rows(old, new: np.ndarray, ny_old: int, name: str) -> np.ndarray:
    old = np.asarray(old, dtype=float)
    if old.size == 0:
        old = np.zeros((ny_old, new.shape[1]))
    if old.ndim != 2 or old.shape != (ny_old, new.shape[1]):
        raise ValueError(f"{name} must have shape ({ny_old}, {new.shape[1]}), got {old.shape}.")
    return np.vstack((old, new))


def _append_linear_ls_rows(cost, suffix: str, Cx: np.ndarray, Cu: np.ndarray, nz: int, ny_old: int) -> None:
    """Append the rows of the switching residuals to y = Vx x + Vu u + Vz z."""
    for name, rows in [("Vx", Cx), ("Vu", Cu)] + ([("Vz", np.zeros((Cx.shape[0], nz)))] if nz > 0 else []):
        attr = f"{name}{suffix}"
        setattr(cost, attr, _stack_rows(getattr(cost, attr), rows, ny_old, f"cost.{attr}"))


def _append_ls_weights(cost, suffix: str, w_quad: np.ndarray, y_shift: np.ndarray, ny_old: int) -> None:
    """
    Append the switching residuals d to the least-squares cost 0.5 ||y - yref||_W^2, with W = diag(w_quad) and
    the reference entries y_shift (zeros) for the new rows.
    """
    n = w_quad.size
    W_old = np.asarray(getattr(cost, f"W{suffix}"), dtype=float)
    W_new = np.zeros((ny_old + n, ny_old + n))
    if ny_old > 0:
        W_new[:ny_old, :ny_old] = W_old
    W_new[ny_old:, ny_old:] = np.diag(w_quad)
    setattr(cost, f"W{suffix}", W_new)

    yref_old = np.asarray(getattr(cost, f"yref{suffix}"), dtype=float).reshape(-1)
    if yref_old.size == 0:
        yref_old = np.zeros(ny_old)
    elif yref_old.size != ny_old:
        raise ValueError(f"cost.yref{suffix} must have length {ny_old}, got {yref_old.size}.")
    setattr(cost, f"yref{suffix}", np.concatenate((yref_old, y_shift)))


def _as_vector(value) -> np.ndarray:
    """1D float array; None (default of e.g. cost.zl_0) is empty."""
    return np.zeros(0) if value is None else np.asarray(value, dtype=float).reshape(-1)


def _insert_slack_penalties(cost, suffix: str, ns_old: int, pos: int, w_lin: np.ndarray,
                            base: Optional[Tuple[np.ndarray, ...]] = None) -> None:
    """Insert the slack penalties zl = zu = w_lin, Zl = Zu = 0 of new soft constraints at position ``pos``."""
    names = [f"{name}{suffix}" for name in ("zl", "zu", "Zl", "Zu")]
    values = base if base is not None else tuple(_as_vector(getattr(cost, name)) for name in names)
    n = w_lin.size
    for name, value, new in zip(names, values, (w_lin, w_lin, np.zeros(n), np.zeros(n))):
        value = _as_vector(value)
        if value.size != ns_old:
            raise ValueError(f"cost.{name} must have length {ns_old} (number of slacks), got {value.size}.")
        setattr(cost, name, np.insert(value, pos, new))


def _add_l1_switching_rows(ocp: AcadosOcp, Cx: np.ndarray, Cu: np.ndarray, w_lin: np.ndarray,
                           initial: bool) -> np.ndarray:
    """
    l1 penalty w_lin |d| with d = Cx x + Cu u = b_{k-1} - b_k: a soft linear constraint 0 <= d <= 0 at the
    stages 0, ..., N-1 with slack penalties zl = zu = w_lin and Zl = Zu = 0, such that at the optimum
    sl + su = |d|. The slacks of the general linear constraints come after those of bu and bx (path) and after
    those of bu (initial stage), see ocp_nlp_constraints_bgh.

    :param initial: the OCP contains the initial stage, whose slack penalties (cost.zl_0, ...) are extended too.
    :return: indices of the new rows within g.
    """
    constraints, cost = ocp.constraints, ocp.cost
    nsbu, nsbx, nsg = (np.size(constraints.idxsbu), np.size(constraints.idxsbx), np.size(constraints.idxsg))
    ns = nsbu + nsbx + nsg + np.size(constraints.idxsh) + np.size(constraints.idxsphi)
    ns_0 = nsbu + nsg + np.size(constraints.idxsh_0) + np.size(constraints.idxsphi_0)  # bx is not slacked at stage 0
    n = w_lin.size

    # initial-stage slack penalties: acados uses the path ones if none are given and ns_0 == ns
    base_0 = None
    if initial:
        values_0 = tuple(_as_vector(getattr(cost, f"{name}_0")) for name in ("zl", "zu", "Zl", "Zu"))
        if not any(v.size for v in values_0) and ns_0 > 0:
            if ns_0 != ns:
                raise ValueError(f"At the initial stage, detected {ns_0} slack variables but no slack penalties "
                                 "(cost.zl_0, zu_0, Zl_0, Zu_0) are defined.")
            values_0 = tuple(_as_vector(getattr(cost, name)) for name in ("zl", "zu", "Zl", "Zu"))
        base_0 = values_0

    idx = ocp.add_linear_constraint(Cx, Cu, np.zeros(n), np.zeros(n))
    constraints.idxsg = np.concatenate((np.asarray(constraints.idxsg, dtype=int).reshape(-1), idx))
    for name in ("lsg", "usg"):  # slack lower bounds are 0 (default)
        value = _as_vector(getattr(constraints, name))
        if value.size > 0:
            setattr(constraints, name, np.concatenate((value, np.zeros(n))))

    _insert_slack_penalties(cost, "", ns, nsbu + nsbx + nsg, w_lin)
    if initial:
        _insert_slack_penalties(cost, "_0", ns_0, nsbu + nsg, w_lin, base=base_0)
    return idx


def _add_switching_cost(ocp: AcadosOcp, info: DwellTimeReformulation, u_blocks, history_inputs: np.ndarray,
                        initial: bool) -> None:
    """
    Add sum_i  w_lin_i |b_{k-1,i} - b_{k,i}| + 0.5 w_quad_i (b_{k-1,i} - b_{k,i})^2  to the cost of stages 0..N-1.
    Must be called after the state was augmented with the history of ``history_inputs`` and the numerical data was
    lifted (Vx, Vx_0 are padded).

    The l1 term (inputs with w_lin > 0) is a soft linear constraint 0 <= b_{k-1} - b_k <= 0 with slack penalty
    w_lin, see :py:func:`_add_l1_switching_rows`; it is independent of the cost type.

    The quadratic term (inputs with w_quad > 0) preserves the structure of each cost type:
      - LINEAR_LS:  rows are appended to Vx, Vu, Vz, W, yref (extra rows of ny).
      - NONLINEAR_LS: d is appended to cost_y_expr; W and yref are extended.
      - CONVEX_OVER_NONLINEAR: d is appended to the inner expression, psi gets a convex quadratic in a new variable.
      - EXTERNAL: the penalty is added to cost_expr_ext_cost.
    """
    cost, model = ocp.cost, ocp.model
    inputs = [int(i) for i in info.switching_inputs]
    if not inputs:
        return

    pos = {int(i): m for m, i in enumerate(history_inputs)}  # u_{k-1}[i] is x_aug[pos[i]]
    nx, nu, nz = _symbolic_size(model.x), _symbolic_size(model.u), _symbolic_size(model.z)

    def difference(selected: List[int]):
        """d = b_{k-1} - b_k of the selected inputs, symbolic and as d = Cx x + Cu u."""
        d_sym = ca.vertcat(*[u_blocks[0][pos[i]] - model.u[i] for i in selected])
        Cx, Cu = np.zeros((len(selected), nx)), np.zeros((len(selected), nu))
        for r, i in enumerate(selected):
            Cx[r, pos[i]] = 1.0
            Cu[r, i] = -1.0
        return d_sym, Cx, Cu

    # --- l1 term: soft linear constraints
    l1_inputs = [i for i in inputs if info.switching_penalties[i].w_lin > 0.0]
    if l1_inputs:
        _, Cx, Cu = difference(l1_inputs)
        w_lin = np.array([info.switching_penalties[i].w_lin for i in l1_inputs], dtype=float)
        info.switching_l1_idx = _add_l1_switching_rows(ocp, Cx, Cu, w_lin, initial)

    # --- quadratic term: in the cost
    quad_inputs = [i for i in inputs if info.switching_penalties[i].w_quad > 0.0]
    n = len(quad_inputs)
    info.switching_yref = np.zeros(n)
    if n == 0:
        return
    w_quad = np.array([info.switching_penalties[i].w_quad for i in quad_inputs], dtype=float)
    d_sym, Cx, Cu = difference(quad_inputs)

    for suffix in _switching_cost_stages(cost):
        cost_type = _stage_cost_type(cost, suffix)

        if cost_type == "LINEAR_LS":
            ny_old = _ls_ny(cost, suffix)
            _append_linear_ls_rows(cost, suffix, Cx, Cu, nz, ny_old)
            _append_ls_weights(cost, suffix, w_quad, info.switching_yref, ny_old)

        elif cost_type == "NONLINEAR_LS":
            y_expr = getattr(model, f"cost_y_expr{suffix}")
            if not _is_set(y_expr):
                raise ValueError(f"model.cost_y_expr{suffix} must be set for a NONLINEAR_LS cost.")
            ny_old = _ls_ny(cost, suffix)
            setattr(model, f"cost_y_expr{suffix}", ca.vertcat(y_expr, d_sym))
            _append_ls_weights(cost, suffix, w_quad, info.switching_yref, ny_old)

        elif cost_type == "CONVEX_OVER_NONLINEAR":
            # cost = psi(r), r = cost_y_expr(x, u, z, p), r symbolic in cost_r_in_psi_expr
            y_expr = getattr(model, f"cost_y_expr{suffix}")
            r_in_psi = getattr(model, f"cost_r_in_psi_expr{suffix}")
            psi = getattr(model, f"cost_psi_expr{suffix}")
            if not (_is_set(y_expr) and _is_set(r_in_psi) and _is_set(psi)):
                raise ValueError(
                    f"model.cost_y_expr{suffix}, cost_r_in_psi_expr{suffix} and cost_psi_expr{suffix} "
                    "must be set for a CONVEX_OVER_NONLINEAR cost."
                )
            r_sw = type(model.x).sym(f"r_switching{suffix}", n)
            wq = ca.DM(w_quad)
            setattr(model, f"cost_y_expr{suffix}", ca.vertcat(y_expr, d_sym))
            setattr(model, f"cost_r_in_psi_expr{suffix}", ca.vertcat(r_in_psi, r_sw))
            setattr(model, f"cost_psi_expr{suffix}", psi + 0.5 * ca.dot(r_sw, wq * r_sw))

        else:  # EXTERNAL
            ext = getattr(model, f"cost_expr_ext_cost{suffix}")
            if not _is_set(ext):
                raise ValueError(f"model.cost_expr_ext_cost{suffix} must be set for an EXTERNAL cost.")
            wq = ca.DM(w_quad)
            setattr(model, f"cost_expr_ext_cost{suffix}", ext + 0.5 * ca.dot(d_sym, wq * d_sym))


def _collect_specification(ocp: AcadosOcp,
                           dwell_times: Optional[Mapping[int, Union[DwellTime, dict]]],
                           default: Optional[DwellTime],
                           switching_penalties: Optional[Mapping[int, Union[SwitchingPenalty, dict]]],
                           default_switching_penalty: Optional[SwitchingPenalty]) -> DwellTimeReformulation:
    """Collect dwell times and switching penalties per binary input and decide which inputs need a history.
    Does not modify ``ocp``."""
    constraints = ocp.constraints
    nx_original = ocp.model.x.shape[0]
    binary_inputs = np.unique(np.asarray(constraints.idxbinu, dtype=int))

    specs: Dict[int, DwellTime] = {}
    for key, spec in (dwell_times or {}).items():
        i = int(key)
        if i not in binary_inputs:
            raise ValueError(
                f"Dwell time given for input {i}, which is not a binary input. "
                f"Binary inputs are declared via ocp.constraints.idxbinu (currently {binary_inputs.tolist()})."
            )
        specs[i] = spec if isinstance(spec, DwellTime) else DwellTime(**spec)
    default = default if default is not None else DwellTime()
    if binary_inputs.size == 0 and default.history_length > 0:
        raise ValueError("Default dwell times given, but ocp.constraints.idxbinu is empty.")
    for i in binary_inputs:
        specs.setdefault(int(i), default)

    penalties: Dict[int, SwitchingPenalty] = {}
    for key, pen in (switching_penalties or {}).items():
        i = int(key)
        if i not in binary_inputs:
            raise ValueError(
                f"Switching penalty given for input {i}, which is not a binary input. "
                f"Binary inputs are declared via ocp.constraints.idxbinu (currently {binary_inputs.tolist()})."
            )
        penalties[i] = pen if isinstance(pen, SwitchingPenalty) else SwitchingPenalty(**pen)
    default_penalty = default_switching_penalty if default_switching_penalty is not None else SwitchingPenalty()
    if binary_inputs.size == 0 and default_penalty.is_active:
        raise ValueError("Default switching penalty given, but ocp.constraints.idxbinu is empty.")
    for i in binary_inputs:
        penalties.setdefault(int(i), default_penalty)
    active_penalties = {i: p for i, p in penalties.items() if p.is_active}
    switching_inputs = np.array(sorted(active_penalties), dtype=int)

    # an active switching penalty needs at least the previous input b_{k-1}
    def required_history(i: int) -> int:
        return max(specs[i].history_length, 1 if i in active_penalties else 0)

    history_inputs = np.array(sorted(int(i) for i in binary_inputs if required_history(int(i)) > 0), dtype=int)
    N_u_history = max((required_history(int(i)) for i in history_inputs), default=0)
    N = int(ocp.solver_options.N_horizon or 0)
    return DwellTimeReformulation(nx_original=nx_original, binary_inputs=binary_inputs, dwell_times=specs,
                                  history_inputs=history_inputs, N_u_history=N_u_history,
                                  has_x0=constraints.has_x0,
                                  switching_penalties=penalties, switching_inputs=switching_inputs,
                                  idxbu=np.asarray(constraints.idxbu, dtype=int).copy(),
                                  N_horizon=N, N_horizon_binary=N,
                                  tail_history_inputs=history_inputs)


def _check_history_formulation(ocp: AcadosOcp, info: DwellTimeReformulation) -> None:
    """Checks before the OCP is augmented with a history; sets solver_options.time_steps."""
    constraints, opts = ocp.constraints, ocp.solver_options
    if opts.qp_solver != "PARTIAL_CONDENSING_DAQP":
        raise ValueError("Binary inputs require solver_options.qp_solver = 'PARTIAL_CONDENSING_DAQP'.")
    if not opts.N_horizon:
        raise ValueError("Dwell-time constraints and switching penalties require N_horizon > 0.")
    if np.size(constraints.idxs_rev) or np.size(constraints.idxs_rev_0):
        raise NotImplementedError("Dwell-time constraints are not supported together with the idxs_rev slack formulation.")
    for i in info.history_inputs:
        pos = np.flatnonzero(np.asarray(constraints.idxbu) == i)
        if pos.size == 0:
            raise ValueError(f"Binary input {i} needs bounds [0, 1]: add it to constraints.idxbu, lbu, ubu.")
        if not (np.isclose(constraints.lbu[pos[0]], 0.0) and np.isclose(constraints.ubu[pos[0]], 1.0)):
            raise ValueError(
                f"Dwell-time constraints assume binary inputs in {{0, 1}}, but input {i} has bounds "
                f"[{constraints.lbu[pos[0]]}, {constraints.ubu[pos[0]]}]."
            )
    active_penalties = {int(i): info.switching_penalties[int(i)] for i in info.switching_inputs}
    if active_penalties:
        _check_switching_cost_supported(ocp, active_penalties)
    ocp._make_consistent_discretization()  # sets time_steps; honours shooting_nodes if those were given


def _strip_x0_history(ocp: AcadosOcp, nx_original: int) -> None:
    """Reduce constraints.x0 to the original state (the last nx_original entries), if it contains a history."""
    constraints = ocp.constraints
    if constraints.has_x0:
        x0 = np.asarray(constraints.x0, dtype=float).reshape(-1)
        if x0.size != nx_original:
            constraints.x0 = x0[-nx_original:]


def _augment_with_history(ocp: AcadosOcp, info: DwellTimeReformulation, history_inputs: np.ndarray,
                          N_u_history: int, with_dwell_times: bool, initial: bool) -> None:
    """
    Augment ``ocp`` with the history of ``history_inputs`` (N_u_history samples each), add the switching cost and,
    if ``with_dwell_times``, the dwell-time rows (whose indices and bounds are stored in ``info``).

    :param initial: the OCP contains the initial stage: the size of constraints.x0 is checked and a history in x0 is
        kept. Otherwise x0 is irrelevant and reduced to the original state.
    """
    constraints = ocp.constraints
    nx_original = info.nx_original
    n_history = N_u_history * len(history_inputs)
    if n_history == 0:
        _strip_x0_history(ocp, nx_original)
        return

    # --- initial state: original size is padded with a zero history (all history inputs off)
    x0_augmented = None
    if not initial:
        _strip_x0_history(ocp, nx_original)
    elif constraints.has_x0:
        x0 = np.asarray(constraints.x0, dtype=float).reshape(-1)
        if x0.size == nx_original + n_history:
            # reformulate_with_history expects the original state, the given history is restored afterwards
            x0_augmented = x0
            constraints.x0 = x0[n_history:]
        elif x0.size == nx_original:
            if with_dwell_times and any(info.dwell_times[int(i)].max_downtime is not None for i in history_inputs):
                warnings.warn(
                    "ocp.constraints.x0 has the original size, so the control history is initialized as 'off'. "
                    "With max_downtime this forces the input on at the first stages. Pass the history in x0 "
                    "or in solve_for_x0(..., u_history=...) to avoid this.", UserWarning, stacklevel=4)
            if info.switching_inputs.size:
                warnings.warn(
                    "ocp.constraints.x0 has the original size, so the previous input b_{-1} of the switching "
                    "penalty is initialized as 0. Pass the history in x0 or in "
                    "solve_for_x0(..., u_history=...) for the actual previous input.", UserWarning, stacklevel=4)
        else:
            raise ValueError(
                f"ocp.constraints.x0 must have length {nx_original} (original state, zero control history is assumed) "
                f"or {nx_original + n_history} (including the {n_history} control-history states), got {x0.size}."
            )

    # --- augment the state with the history of the selected inputs only, and map the state-dependent numerical
    # data to the augmented state; must happen before the dwell-time rows are appended to C and D, and before the
    # switching cost is added
    _, u_blocks = ocp.reformulate_with_history(N_u_history=N_u_history, idxu=history_inputs)
    if x0_augmented is not None:
        constraints.x0 = x0_augmented

    # --- switching penalties in the cost (any cost type)
    _add_switching_cost(ocp, info, u_blocks, history_inputs, initial)

    if not with_dwell_times:
        return

    # --- one set of rows per binary input; u_blocks[j][m] = u_{k-1-j}[history_inputs[m]]
    all_idx, all_lg, all_ug = [], [], []
    for m, i in enumerate(history_inputs):
        spec = info.dwell_times[int(i)]
        if spec.history_length == 0:
            continue  # history only needed for the switching penalty
        b_hist = [u_blocks[j][m] for j in range(spec.history_length)]
        idx, lg, ug = ocp.formulate_up_down_time_constraints(
            ocp.model.u[int(i)], b_hist,
            min_uptime=spec.min_uptime, min_downtime=spec.min_downtime,
            max_uptime=spec.max_uptime, max_downtime=spec.max_downtime,
        )
        if len(idx) > 0:
            all_idx.append(np.asarray(idx, dtype=int))
            all_lg.append(np.asarray(lg, dtype=float))
            all_ug.append(np.asarray(ug, dtype=float))

    if all_idx:
        info.dwell_idx = np.concatenate(all_idx)
        info.dwell_lg = np.hstack(all_lg)
        info.dwell_ug = np.hstack(all_ug)


def reformulate_ocp_with_dwell_times(ocp: AcadosOcp,
                                     dwell_times: Optional[Mapping[int, Union[DwellTime, dict]]] = None,
                                     default: Optional[DwellTime] = None,
                                     switching_penalties: Optional[Mapping[int, Union[SwitchingPenalty, dict]]] = None,
                                     default_switching_penalty: Optional[SwitchingPenalty] = None,
                                     ) -> DwellTimeReformulation:
    """
    Add dwell-time constraints and switching penalties for binary inputs to ``ocp`` (modified in place; call only
    once per OCP). The history and the dwell-time rows are part of every stage, see
    :py:func:`formulate_mixed_integer_problem` for a formulation with the binary constraints at the first stages only.

    The binary inputs are ``ocp.constraints.idxbinu``. Each of them gets the dwell time given in ``dwell_times``
    (dict: index in u -> DwellTime or dict of DwellTime arguments), or ``default`` if it is not listed. Likewise,
    each gets the switching penalty given in ``switching_penalties`` (index in u -> SwitchingPenalty or dict), or
    ``default_switching_penalty`` if it is not listed.
    Only binary inputs that need past values (dwell times, or an active switching penalty) get history states;
    continuous inputs never do. The history has the length of the longest requirement among the inputs.
    """
    info = _collect_specification(ocp, dwell_times, default, switching_penalties, default_switching_penalty)
    if info.history_inputs.size == 0:
        return info  # nothing to do
    _check_history_formulation(ocp, info)
    _augment_with_history(ocp, info, info.history_inputs, info.N_u_history, with_dwell_times=True, initial=True)
    return info


def _insert_stage_value(value, N: int, stage: int, fill):
    """Insert ``fill`` at ``stage`` into a per-stage option array of length N (scalars are kept)."""
    if value is None or np.ndim(value) == 0 or np.size(value) != N:
        return value
    arr = np.asarray(value).reshape(-1)
    return np.insert(arr, stage, np.asarray(fill, dtype=arr.dtype))


def _create_transition_phase(info: DwellTimeReformulation, x_aug, p_global, name: str) -> AcadosOcp:
    """
    Transition stage without inputs, cost or constraints: x+ = S x with a selection matrix S that keeps the
    previous value of the tail history inputs, u_{k-1}[tail_history_inputs] (first history block), and the original
    state (last nx_original entries), and drops all other history states.
    """
    n_full = info.n_history + info.nx_original
    pos = {int(i): m for m, i in enumerate(info.history_inputs)}
    columns = [pos[int(i)] for i in info.tail_history_inputs] + list(range(info.n_history, n_full))
    S = np.zeros((len(columns), n_full))
    S[np.arange(len(columns)), columns] = 1.0

    sym = type(x_aug)
    transition = AcadosOcp()
    model = transition.model
    model.name = name
    model.x = sym.sym("x_transition", n_full)
    model.u = sym.sym("u_transition", 0, 0)
    model.disc_dyn_expr = ca.mtimes(ca.DM(S), model.x)
    if _is_set(p_global):
        model.p_global = p_global
    model.cost_expr_ext_cost = sym(0)
    transition.cost.cost_type = "EXTERNAL"
    transition.solver_options.integrator_type = "DISCRETE"
    return transition


def _parse_binary_horizon(N_horizon_binary: Optional[int], N_default: int, N_max: int) -> int:
    """Number of stages with binary constraints: ``N_default`` for None or -1, otherwise the given non-negative
    value, capped at ``N_max``."""
    if N_horizon_binary is None or int(N_horizon_binary) == -1:
        return N_default
    value = int(N_horizon_binary)
    if value < 0:
        raise ValueError(f"N_horizon_binary must be None, -1 or non-negative, got {N_horizon_binary}.")
    return min(value, N_max)


def _assemble_multiphase_ocp(ocp: AcadosOcp, phases: List[Tuple[AcadosOcp, int]], N_bin: int) -> AcadosMultiphaseOcp:
    """
    Multiphase OCP from ``phases`` [(phase OCP, number of stages)], with the solver options of ``ocp``; per-stage
    options get an entry for the transition stage at ``N_bin``.
    """
    N = int(ocp.solver_options.N_horizon)
    mocp = AcadosMultiphaseOcp(N_list=[n for _, n in phases])
    for i, (phase, _) in enumerate(phases):
        # assigned directly instead of set_phase: the phases are copies of ocp and carry its solver options
        mocp.model[i] = phase.model
        mocp.cost[i] = phase.cost
        mocp.constraints[i] = phase.constraints
        mocp.parameter_values[i] = phase.parameter_values
    mocp.p_global_values = ocp.p_global_values

    # shared solver options; per-stage values get an entry for the transition stage
    opts = copy.deepcopy(ocp.solver_options)
    time_steps = np.asarray(ocp.solver_options.time_steps, dtype=float)
    cost_scaling = opts.cost_scaling if opts.cost_scaling is not None else np.append(time_steps, 1.0)
    opts.cost_scaling = np.insert(np.asarray(cost_scaling, dtype=float).reshape(-1), N_bin, 1.0)  # no cost anyway
    opts.time_steps = np.insert(time_steps, N_bin, 0.0)
    opts.shooting_nodes = np.concatenate(([0.0], np.cumsum(opts.time_steps)))
    for field_name in ("sim_method_num_steps", "sim_method_num_stages", "sim_method_jac_reuse",
                       "sim_method_exploit_singly_implicit"):
        value = getattr(opts, field_name)
        setattr(opts, field_name, _insert_stage_value(value, N, N_bin, np.asarray(value).reshape(-1)[0]
                                                      if np.size(value) else 0))
    if opts.qp_solver_cond_N == N:  # binary constraints need qp_solver_cond_N == N_horizon
        opts.qp_solver_cond_N = N + 1
    mocp.solver_options = opts
    mocp.mocp_opts.integrator_type = [phase.solver_options.integrator_type for phase, _ in phases]
    mocp.code_gen_options = copy.deepcopy(ocp.code_gen_options)
    mocp.simulink_opts = ocp.simulink_opts
    name = ocp.name if ocp.name is not None else ocp.model.name
    mocp.name = f"{name}_mi"
    return mocp


def formulate_mixed_integer_problem(ocp: AcadosOcp,
                                    N_horizon_binary: Optional[int] = None,
                                    dwell_times: Optional[Mapping[int, Union[DwellTime, dict]]] = None,
                                    default: Optional[DwellTime] = None,
                                    switching_penalties: Optional[Mapping[int, Union[SwitchingPenalty, dict]]] = None,
                                    default_switching_penalty: Optional[SwitchingPenalty] = None,
                                    ) -> Tuple[Union[AcadosOcp, "AcadosMultiphaseOcp"], DwellTimeReformulation]:
    """
    Formulate the mixed-integer problem with binary and dwell-time constraints at the stages
    0, ..., N_horizon_binary - 1 only.

    If ``N_horizon_binary`` is None, 0 or >= N, or if the stages after the binary horizon would need the same
    history as the first ones, ``ocp`` is reformulated in place, see :py:func:`reformulate_ocp_with_dwell_times`.

    Otherwise, a multiphase OCP with N + 1 stages is created from copies of ``ocp`` (``ocp`` itself is not
    modified)::

        phase 0,     stages 0, ..., N_bin - 1:      x = [history of history_inputs, x], binary and dwell-time
                                                     constraints, switching penalties
        transition,  stage N_bin:                   no inputs, no cost, no constraints, time step 0, DISCRETE
                                                     dynamics x+ = S x that drop the history states
        phase 2,     stages N_bin + 1, ..., N + 1:  x = [u_{k-1}[switching_inputs], x] (only x without switching
                                                     penalties), continuous inputs, switching penalties,
                                                     the integrator of ``ocp``

    Stage k >= N_bin of ``ocp`` is stage k + 1 of the multiphase OCP; the nodes N_bin and N_bin + 1 of the
    multiphase OCP both hold the original node N_bin.

    :return: (problem, info): the AcadosOcp or AcadosMultiphaseOcp to create the solver from, and the
        :py:class:`DwellTimeReformulation`.
    """
    N = int(ocp.solver_options.N_horizon or 0)
    N_bin = _parse_binary_horizon(N_horizon_binary, N_default=N, N_max=N)

    info = _collect_specification(ocp, dwell_times, default, switching_penalties, default_switching_penalty)
    info.N_horizon_binary = N_bin
    tail_history_inputs = info.switching_inputs
    reduces_history = info.n_history > len(tail_history_inputs)

    if N_bin == 0 or N_bin >= N or not reduces_history:
        # single phase: the history is needed at all stages anyway, or there is no stage without binaries
        if info.history_inputs.size > 0:
            _check_history_formulation(ocp, info)
            _augment_with_history(ocp, info, info.history_inputs, info.N_u_history, with_dwell_times=True, initial=True)
        return ocp, info

    _check_history_formulation(ocp, info)  # sets ocp.solver_options.time_steps
    info.is_multiphase = True
    info.tail_history_inputs = tail_history_inputs

    # phase 0: full history, binary and dwell-time constraints
    phase_0 = copy.deepcopy(ocp)
    _augment_with_history(phase_0, info, info.history_inputs, info.N_u_history, with_dwell_times=True, initial=True)
    phase_0.model.name = f"{ocp.model.name}_binary"

    # transition: drops all history states but the previous switching inputs
    transition = _create_transition_phase(info, phase_0.model.x, ocp.model.p_global,
                                          f"{ocp.model.name}_transition")

    # phase 2: history of the switching inputs only, integrator of the original OCP
    tail = copy.deepcopy(ocp)
    _augment_with_history(tail, info, tail_history_inputs, 1 if tail_history_inputs.size else 0,
                          with_dwell_times=False, initial=False)
    tail.constraints.idxbinu = np.array([], dtype=int)
    tail.model.name = f"{ocp.model.name}_continuous"

    phases = [(phase_0, N_bin), (transition, 1), (tail, N - N_bin)]
    info.N_list = [n for _, n in phases]
    return _assemble_multiphase_ocp(ocp, phases, N_bin), info


# Solver
class AcadosMixedIntegerOcpSolver(AcadosOcpSolver):
    """OCP solver with binary inputs, individual dwell-time constraints and switching penalties per binary input.

    The OCP is formulated on the *original* model. Binary inputs are declared as usual, via
    ``constraints.idxbinu`` (bounds [0, 1] in ``idxbu``, ``lbu``, ``ubu``), and the solver needs
    ``qp_solver = 'PARTIAL_CONDENSING_DAQP'``. The MIQP step must be taken in full, since a shortened step makes the
    binaries fractional: with ``nlp_solver_type`` ``SQP`` or ``SQP_WITH_FEASIBLE_QP``, ``solve`` sets
    ``force_full_step`` for the MIQP iteration, so any globalization can be used (it applies to ``solve_relaxed`` and
    ``solve_fixed_binaries``). ``SQP_RTI`` does not support ``force_full_step`` and needs
    ``globalization = 'FIXED_STEP'`` with step length 1. ``DDP`` is not supported. Dwell times and switching
    penalties are given per binary input::

        solver = AcadosMixedIntegerOcpSolver(
            ocp,
            dwell_times={1: DwellTime(min_uptime=3, min_downtime=2),
                         2: DwellTime(max_uptime=5)},
            switching_penalties={1: SwitchingPenalty(w_lin=1.0, w_quad=2.0),
                                 2: SwitchingPenalty(w_quad=0.5)},
        )

    Durations are multiples of ``time_steps[0]``. Binary inputs that are not listed get the defaults given by the
    keyword arguments ``min_uptime``, ``min_downtime``, ``max_uptime``, ``max_downtime`` (default: none) and
    ``default_switching_penalty`` (default: none).

    **Switching penalty.** For each binary input b with an active ``SwitchingPenalty``, the cost
    ``w_lin |b_{k-1} - b_k| + 0.5 w_quad (b_{k-1} - b_k)^2`` (``w_lin, w_quad >= 0``) is added at the stages
    k = 0, ..., N-1 (b_{-1} comes from the control history, there is no term at the terminal stage).

    The l1 term (``w_lin > 0``) is an exact penalty via slacks: the row ``0 <= b_{k-1} - b_k <= 0`` is appended to the
    general linear constraints (``C``, ``D``, ``lg``, ``ug``, see ``switching_l1_idx``) and softened (``idxsg``)
    with slack penalties ``zl = zu = w_lin``, ``Zl = Zu = 0`` (also in ``zl_0``, ...). Hence **ng and ns grow by the
    number of inputs with w_lin > 0**; the new slacks come after the existing soft rows of g. Remember this when
    setting ``zl``, ``zu``, ``Zl``, ``Zu`` or ``lg``, ``ug`` at runtime. Slack penalties given as expressions
    (``model.cost_zl_expr``, ...) are not supported together with the l1 term.

    The quadratic term (``w_quad > 0``) is part of the cost and keeps the structure of each cost type:

    * ``EXTERNAL``: added to ``cost_expr_ext_cost`` (and ``_0``).
    * ``CONVEX_OVER_NONLINEAR``: appended to the inner expression, with a convex quadratic added to psi.
    * ``LINEAR_LS`` / ``NONLINEAR_LS``: appended as extra residuals, so **ny grows by the number of inputs with
      w_quad > 0** and ``W`` and ``yref`` get extra entries at the end (``yref`` entries 0, see
      ``switching_yref``). Remember this when setting ``yref`` at runtime.

    Custom Hessians (``cost_expr_ext_cost_custom_hess*``, ``cost_conl_custom_outer_hess*``) are not supported
    together with switching penalties.

    The constructor augments the state with the history of those binary inputs that have dwell-time or
    switching-penalty requirements (and only those, never continuous inputs), see
    ``AcadosOcp.reformulate_with_history``::

        x_aug = [u_{k-1}[history_inputs], ..., u_{k-N_u_history}[history_inputs], x_k]

    and maps all state-dependent numerical data to the augmented state: ``constraints.x0`` (original size, or
    augmented size including the history), ``idxbx_0``, ``idxbx``, ``idxbx_e``, ``idxbinx``, linear constraints
    ``C`` and ``C_e``, and ``cost.Vx_0``, ``cost.Vx``, ``cost.Vx_e`` (LINEAR_LS costs). Symbolic cost and constraint
    expressions that use the original state stay valid. Not remapped: custom Hessians
    (``cost_expr_ext_cost_custom_hess*``) and the ``idxs_rev`` slack formulation (not supported).

    **Binary horizon.** With ``N_horizon_binary = N_bin`` (given at creation), binary and dwell-time constraints
    are formulated at the stages 0, ..., N_bin - 1 only, and the solver is created from a multiphase OCP with
    N + 1 stages (see ``formulate_mixed_integer_problem``):

    * phase 0, stages 0, ..., N_bin - 1: augmented state with the full history, binary and dwell-time constraints,
    * transition, stage N_bin: no inputs, no cost, time step 0, DISCRETE dynamics x+ = S x, where the selection
      matrix S drops the history states,
    * phase 2, stages N_bin + 1, ..., N + 1: original model and integrator, augmented only by
      ``u_{k-1}[switching_inputs]`` if there are switching penalties.

    The solver uses the stage indices of the multiphase OCP (``solver.N = N + 1``): stage k >= N_bin of the
    original OCP is stage k + 1, see ``stage_index`` and ``transition_stage``. At ``solve`` time, the binary
    horizon can be shortened further, but not extended beyond N_bin. Without ``N_horizon_binary``, or with
    N_bin = 0 or N_bin >= N, the history is part of every stage (single-phase OCP with N stages).

    NOTE: In the single-phase case ``ocp`` is modified in place, create the solver only once for an OCP object.
    In the multiphase case ``ocp`` is copied, and ``solver.ocp`` is the ``AcadosMultiphaseOcp``.
    Use ``DISCRETE`` dynamics (or IRK/GNSF, which become the mixed variants).

    State accessors expose only the original state by default. Pass ``full_iterate=True`` to access the augmented
    history states as well; their number depends on the stage in the multiphase case (``n_history_at``). Other
    fields (pi, lam, ...) always have the dimensions of the augmented problem.

    The history is initialized with zeros ("all inputs were off") when ``x0`` has the original size. Pass the real
    one to ``solve_for_x0`` as ``u_history`` with shape ``(N_u_history, len(history_inputs))``, row ``i`` being
    ``u_{k-1-i}[history_inputs]``; see ``update_u_history`` for closed-loop use. The history also defines b_{-1} of
    the switching penalty at stage 0.
    """

    SUPPORTED_NLP_SOLVERS = ("SQP", "SQP_WITH_FEASIBLE_QP", "SQP_RTI")

    # absolute tolerance for a binary input to count as being at one of its bounds, see solve_fixed_binaries
    BINARY_TOL = 1e-6

    def __init__(self, ocp: AcadosOcp,
                 dwell_times: Optional[Mapping[int, Union[DwellTime, dict]]] = None,
                 *,
                 min_uptime: int = 0,
                 min_downtime: int = 0,
                 max_uptime: Optional[int] = None,
                 max_downtime: Optional[int] = None,
                 switching_penalties: Optional[Mapping[int, Union[SwitchingPenalty, dict]]] = None,
                 default_switching_penalty: Optional[SwitchingPenalty] = None,
                 N_horizon_binary: Optional[int] = None,
                 verbose: bool = False,
                 **solver_kwargs):
        self.solver_created = False  # for __del__ if a check below raises
        opts = ocp.solver_options
        if opts.nlp_solver_type not in self.SUPPORTED_NLP_SOLVERS:
            raise ValueError(f"AcadosMixedIntegerOcpSolver does not support nlp_solver_type = "
                             f"'{opts.nlp_solver_type}', use one of {', '.join(self.SUPPORTED_NLP_SOLVERS)}.")
        self._check_full_step(opts.nlp_solver_type, opts.globalization, opts.globalization_fixed_step_length)
        # value of force_full_step outside the MIQP solve, changed by options_set
        self._force_full_step = bool(opts.force_full_step)
        default = DwellTime(min_uptime=min_uptime, min_downtime=min_downtime,
                            max_uptime=max_uptime, max_downtime=max_downtime)
        problem, self._dwell = formulate_mixed_integer_problem(ocp, N_horizon_binary, dwell_times, default,
                                                               switching_penalties, default_switching_penalty)
        self._nx_original = self._dwell.nx_original
        self._n_history = self._dwell.n_history
        self._dwell_applied_horizon = None  # binary horizon for which the dwell bounds are currently set
        super().__init__(problem, verbose=verbose, **solver_kwargs)

    @property
    def N_u_history(self) -> int:
        """Number of past samples stored for each input in ``history_inputs``."""
        return self._dwell.N_u_history

    @property
    def binary_inputs(self) -> np.ndarray:
        return self._dwell.binary_inputs

    @property
    def history_inputs(self) -> np.ndarray:
        """Binary inputs that are part of the history, in the order used by ``u_history``."""
        return self._dwell.history_inputs

    @property
    def dwell_times(self) -> Dict[int, DwellTime]:
        return dict(self._dwell.dwell_times)

    @property
    def switching_penalties(self) -> Dict[int, SwitchingPenalty]:
        """Switching penalty of every binary input (inactive ones have zero weights)."""
        return dict(self._dwell.switching_penalties)

    @property
    def switching_inputs(self) -> np.ndarray:
        """Binary inputs with an active switching penalty (w_lin > 0 or w_quad > 0), in increasing order."""
        return self._dwell.switching_inputs

    @property
    def switching_yref(self) -> np.ndarray:
        """Entries appended to ``yref`` for the quadratic switching residuals, one per input with w_quad > 0
        (LINEAR_LS / NONLINEAR_LS costs only)."""
        return self._dwell.switching_yref

    @property
    def switching_l1_idx(self) -> np.ndarray:
        """Indices of the soft rows of the l1 switching penalty within the general linear constraints g, one per
        input with w_lin > 0, in the order of ``switching_inputs``."""
        return self._dwell.switching_l1_idx

    @property
    def idx_dwell_time_constraints(self) -> np.ndarray:
        """Indices of the dwell-time rows within the general linear constraints g (of the stages
        0, ..., N_horizon_binary - 1 in the multiphase case)."""
        return self._dwell.dwell_idx

    @property
    def N_horizon_binary(self) -> int:
        """Number of stages (from stage 0) at which binary and dwell-time constraints are formulated."""
        return self._dwell.N_horizon_binary

    @property
    def is_multiphase(self) -> bool:
        """True if the solver was created from the multiphase formulation, see ``N_horizon_binary``."""
        return self._dwell.is_multiphase

    @property
    def tail_history_inputs(self) -> np.ndarray:
        """Inputs whose previous value is part of the state after the transition stage (multiphase case)."""
        return self._dwell.tail_history_inputs

    def n_history_at(self, stage: int) -> int:
        """Number of history states in the augmented state at ``stage``."""
        return self._dwell.n_history_at(stage)

    @property
    def N_horizon_original(self) -> int:
        """Number of stages of the original OCP (``solver.N - 1`` in the multiphase case)."""
        return self._dwell.N_horizon

    @property
    def transition_stage(self) -> Optional[int]:
        """Index of the transition stage (no inputs) in the multiphase case, None otherwise."""
        return self._dwell.N_horizon_binary if self.is_multiphase else None

    def stage_index(self, stage: int) -> int:
        """Solver stage of the stage (or node) ``stage`` of the original OCP: stages >= N_horizon_binary are shifted
        by the transition stage in the multiphase case. The original node N_horizon_binary is also held by the
        solver node N_horizon_binary (the transition node, with the full history)."""
        if not 0 <= stage <= self.N_horizon_original:
            raise ValueError(f"stage must be in [0, {self.N_horizon_original}], got {stage}.")
        return stage + 1 if self.is_multiphase and stage >= self._dwell.N_horizon_binary else stage

    def _original_node(self, stage: int) -> int:
        """Node of the original OCP held by the solver node ``stage``."""
        return stage - 1 if self.is_multiphase and stage > self._dwell.N_horizon_binary else stage

    # ---------------------------------------------------------------- history helpers
    def _history_vector(self, u_history) -> np.ndarray:
        history = np.asarray(u_history, dtype=float)
        if history.size != self._n_history:
            raise ValueError(
                f"Expected a control history with {self.N_u_history} x {len(self.history_inputs)} entries "
                f"(newest first, inputs {self.history_inputs.tolist()}), got shape {history.shape}."
            )
        return history.reshape(-1)  # row-major: [u_{k-1}[history_inputs], u_{k-2}[history_inputs], ...]

    def update_u_history(self, u_history, u_applied) -> np.ndarray:
        """History for the next time step: put the applied input (full vector u) in front, drop the oldest one."""
        history = self._history_vector(u_history).reshape(self.N_u_history, len(self.history_inputs))
        if self.N_u_history == 0:
            return history
        u_applied = np.asarray(u_applied, dtype=float).reshape(-1)
        return np.vstack((u_applied[self.history_inputs], history[:-1]))

    def get_u_history(self, stage: int = 0) -> np.ndarray:
        """Control history at ``stage`` of the current iterate, shape (N_u_history, len(history_inputs)).
        In the multiphase case only available at the stages 0, ..., N_horizon_binary."""
        if not self._dwell.has_full_history(stage):
            raise ValueError(f"The state at stage {stage} does not contain the full control history, which is only "
                             f"part of the stages 0, ..., {self.N_horizon_binary}.")
        x_aug = super().get(stage, "x")
        return x_aug[:self._n_history].reshape(self.N_u_history, len(self.history_inputs))

    def _full_state(self, stage: int, value: np.ndarray, full_iterate: bool,
                    u_history: Optional[np.ndarray] = None) -> np.ndarray:
        value = np.asarray(value, dtype=float).reshape(-1)
        n_history = self.n_history_at(stage)
        n_full = self._nx_original + n_history
        if full_iterate:
            if value.size != n_full:
                raise ValueError(f"Expected an augmented state of length {n_full}, got {value.size}.")
            augmented = value.copy()
        else:
            if value.size != self._nx_original:
                raise ValueError(
                    f"Expected an original state of length {self._nx_original}, got {value.size}. "
                    "Pass full_iterate=True to set the augmented state."
                )
            augmented = super().get(stage, "x")
            augmented[n_history:] = value
        if u_history is not None:
            if not self._dwell.has_full_history(stage):
                raise ValueError(f"u_history can only be set at the stages 0, ..., {self.N_horizon_binary}.")
            augmented[:n_history] = self._history_vector(u_history)
        return augmented

    def _set_dwell_time_constraints(self, active_horizon: int) -> None:
        """Activate the dwell-time rows at the stages < active_horizon, deactivate them at all others."""
        dwell = self._dwell
        if dwell.dwell_idx.size == 0 or self._dwell_applied_horizon == active_horizon:
            return
        for stage in range(dwell.n_dwell_stages):
            lg = self.constraints_get(stage, "lg")
            ug = self.constraints_get(stage, "ug")
            if stage < active_horizon:
                lg[dwell.dwell_idx] = dwell.dwell_lg[stage]
                ug[dwell.dwell_idx] = dwell.dwell_ug[stage]
            else:
                lg[dwell.dwell_idx] = -ACADOS_INFTY
                ug[dwell.dwell_idx] = ACADOS_INFTY
            self.constraints_set(stage, "lg", lg)
            self.constraints_set(stage, "ug", ug)
        self._dwell_applied_horizon = active_horizon

    def _history_trajectory(self, u_history_0: np.ndarray, us: List[np.ndarray]) -> List[np.ndarray]:
        """Histories at the stages 0, ..., N obtained from the history at stage 0 and the inputs u_0, ..., u_{N-1}."""
        histories = [np.asarray(u_history_0, dtype=float).reshape(self.N_u_history, len(self.history_inputs))]
        for u in us:
            histories.append(self.update_u_history(histories[-1], u))
        return histories

    def _history_states(self, stage: int, history: np.ndarray) -> np.ndarray:
        """History states at ``stage`` from the full history (N_u_history, len(history_inputs)) at that stage."""
        if self._dwell.has_full_history(stage):
            return history.reshape(-1)
        pos = [int(np.flatnonzero(self.history_inputs == i)[0]) for i in self.tail_history_inputs]
        return history[0, pos] if self.N_u_history > 0 else np.zeros(0)

    def shift_solution(self,):
        """Warm start: shift the previous solution by one stage of the original OCP and repeat the last one.

        The original states and the inputs are shifted in time (the transition stage takes no time), the history
        states are computed from the shifted inputs, starting with the history at stage 1 of the previous
        solution."""
        N = self.N_horizon_original
        xs = [self.get(self.stage_index(k), "x") for k in range(N + 1)]  # original nodes
        us = [super(AcadosMixedIntegerOcpSolver, self).get(self.stage_index(k), "u") for k in range(N)]
        xs_shifted = xs[1:] + [xs[-1]]
        us_shifted = us[1:] + [us[-1]]

        # full history at stage 1 of the previous solution: the history at stage 0 updated with u_0
        histories = self._history_trajectory(self.update_u_history(self.get_u_history(0), us[0]), us_shifted)
        for stage in range(self.N + 1):
            k = self._original_node(stage)
            augmented = np.concatenate((self._history_states(stage, histories[k]), xs_shifted[k]))
            super().set(stage, "x", augmented)
        for k in range(N):
            super().set(self.stage_index(k), "u", us_shifted[k])

    @staticmethod
    def _check_full_step(nlp_solver_type: str, globalization: str, fixed_step_length: float) -> None:
        """The MIQP step must be taken in full: a shortened step moves the binary inputs back to fractional
        values. SQP and SQP_WITH_FEASIBLE_QP force the full step in ``solve`` (force_full_step); SQP_RTI does not
        support force_full_step and needs FIXED_STEP globalization with step length 1."""
        if nlp_solver_type != "SQP_RTI":
            return
        if globalization != "FIXED_STEP":
            raise ValueError("AcadosMixedIntegerOcpSolver with nlp_solver_type = 'SQP_RTI' requires "
                             f"globalization = 'FIXED_STEP', got '{globalization}': a line search can shorten the "
                             "step and make the binary inputs fractional, and SQP_RTI does not support "
                             "force_full_step.")
        if fixed_step_length != 1.0:
            raise ValueError("AcadosMixedIntegerOcpSolver with nlp_solver_type = 'SQP_RTI' requires "
                             f"globalization_fixed_step_length = 1.0, got {fixed_step_length}: a shortened step "
                             "makes the binary inputs fractional.")

    def options_set(self, field_, value_):
        if field_ == "globalization_fixed_step_length":
            self._check_full_step(self.ocp.solver_options.nlp_solver_type, "FIXED_STEP", value_)
        status = super().options_set(field_, value_)
        if field_ == "force_full_step":
            self._force_full_step = bool(value_)
        return status

    def reset(self, *args, **kwargs) -> None:
        """Reset the solver. A reset may restore the original constraint bounds, so the dwell bounds are set again."""
        self._dwell_applied_horizon = None
        return super().reset(*args, **kwargs)

    def _binary_horizon(self, N_horizon_binary: Optional[int]) -> Tuple[int, int]:
        """Return (binary_horizon, active_horizon): the option value (-1: all stages) and the number of stages.
        None and -1 mean the binary horizon given at creation (all stages by default)."""
        N_max = self._dwell.N_horizon_binary
        active_horizon = _parse_binary_horizon(N_horizon_binary, N_default=N_max, N_max=self.N)
        if N_horizon_binary is not None and int(N_horizon_binary) > N_max and N_max < self.N:
            raise ValueError(f"N_horizon_binary = {N_horizon_binary} exceeds the binary horizon {N_max} the solver "
                             "was created with: binary and dwell-time constraints are not formulated beyond it.")
        binary_horizon = -1 if active_horizon == self.N else active_horizon
        return binary_horizon, active_horizon

    def solve(self, N_horizon_binary: Optional[int] = None) -> int:
        """Solve an MI-QP arising from linearization at the current initial guess.

        :param N_horizon_binary: binary constraints and dwell-time constraints are enforced at the stages
            0, ..., N_horizon_binary - 1 only (later stages are relaxed). None or -1: the binary horizon given at
            creation (all stages by default); larger values are not allowed.
            The switching penalty is part of the cost and stays active at all stages.
        """
        binary_horizon, active_horizon = self._binary_horizon(N_horizon_binary)
        self.options_set("qp_binary_horizon", binary_horizon)
        self._set_dwell_time_constraints(active_horizon)

        # One SQP iteration = one MIQP. SQP checks convergence *before* solving the QP, so an iterate that already
        # satisfies the NLP tolerances (e.g. a converged relaxed or fixed-binaries solution) would be returned
        # unchanged, possibly with fractional binaries, and status success. tol_stat = 0 cannot be met, so the QP is
        # always solved. Only tol_stat is changed: options_set also forwards it to the QP solver, which DAQP
        # ignores, whereas tol_ineq sets DAQP's primal feasibility tolerance.
        # SQP_RTI performs exactly one QP and has no such check.
        # SQP and SQP_WITH_FEASIBLE_QP take the MIQP step in full via force_full_step, independent of the
        # globalization; SQP_RTI has FIXED_STEP globalization with step length 1, see _check_full_step.
        if self.ocp.solver_options.nlp_solver_type == "SQP_RTI":
            status = super().solve()
        else:
            super().options_set("nlp_solver_max_iter", 1)
            super().options_set("tol_stat", 0.0)
            super().options_set("force_full_step", True)
            try:
                status = super().solve()
            finally:
                super().options_set("force_full_step", self._force_full_step)
                super().options_set("tol_stat", float(self.ocp.solver_options.nlp_solver_tol_stat))
                super().options_set("nlp_solver_max_iter", self.ocp.solver_options.nlp_solver_max_iter)

        # with max_iter = 1, MAXITER (2) means that the MIQP step was taken
        self._status = status if status != 2 else 0

        return self.status

    def _fix_binary_inputs(self, active_horizon: int) -> Dict[int, Tuple[np.ndarray, np.ndarray]]:
        """
        Fix every binary input to its value in the current u trajectory by setting lbu = ubu at the stages
        0, ..., active_horizon - 1.
        Raise a ValueError, without changing any bounds, if the trajectory violates the binary constraints, i.e.
        a binary input is not at its lower or upper bound.

        :return: the original bounds per stage, {stage: (lbu, ubu)}, to be restored with _restore_input_bounds.
        """
        binary_inputs = self._dwell.binary_inputs
        if binary_inputs.size == 0:
            return {}
        idxbu = self._dwell.idxbu
        pos = np.array([np.flatnonzero(idxbu == i)[0] for i in binary_inputs], dtype=int)  # positions in lbu, ubu

        # check the whole trajectory first, such that no bounds are changed if it is infeasible
        original, fixed = {}, {}
        for stage in range(active_horizon):
            u_bin = np.asarray(self.get(stage, "u"), dtype=float).reshape(-1)[binary_inputs]
            lbu = np.asarray(self.constraints_get(stage, "lbu"), dtype=float).reshape(-1)
            ubu = np.asarray(self.constraints_get(stage, "ubu"), dtype=float).reshape(-1)
            at_lower = np.abs(u_bin - lbu[pos]) <= self.BINARY_TOL
            at_upper = np.abs(u_bin - ubu[pos]) <= self.BINARY_TOL
            violated = ~(at_lower | at_upper)
            if np.any(violated):
                details = ", ".join(f"u[{i}] = {u_bin[m]:.6g} not in {{{lbu[pos[m]]:.6g}, {ubu[pos[m]]:.6g}}}"
                                    for m, i in enumerate(binary_inputs) if violated[m])
                raise ValueError(f"Cannot fix binary inputs: the current u trajectory violates the binary "
                                 f"constraints at stage {stage}: {details}.")
            value = np.where(at_lower, lbu[pos], ubu[pos])  # snap to the exact bound
            lbu_fixed, ubu_fixed = lbu.copy(), ubu.copy()
            lbu_fixed[pos] = value
            ubu_fixed[pos] = value
            original[stage] = (lbu, ubu)
            fixed[stage] = (lbu_fixed, ubu_fixed)

        for stage, (lbu_fixed, ubu_fixed) in fixed.items():
            self.constraints_set(stage, "lbu", lbu_fixed)
            self.constraints_set(stage, "ubu", ubu_fixed)
        return original

    def _restore_input_bounds(self, original: Dict[int, Tuple[np.ndarray, np.ndarray]]) -> None:
        for stage, (lbu, ubu) in original.items():
            self.constraints_set(stage, "lbu", lbu)
            self.constraints_set(stage, "ubu", ubu)

    def _disable_binary_constraints(self) -> None:
        """Disable binary and dwell-time constraints for the next solve."""
        self.options_set("qp_binary_horizon", 0)
        self._set_dwell_time_constraints(active_horizon=0)

    def solve_relaxed(self) -> int:
        """Solve the relaxed QP with binary and dwell-time constraints disabled."""
        self._disable_binary_constraints()
        return super().solve()

    def solve_fixed_binaries(self, N_horizon_binary: Optional[int] = None) -> int:
        """Solve with the binary inputs fixed to their values in the current u trajectory.

        The binary inputs are fixed via lbu = ubu at the stages 0, ..., N_horizon_binary - 1 during the solve,
        such that only the continuous variables, and the binary inputs at later stages, are optimized; binary and
        dwell-time constraints are disabled, and the bounds are restored afterwards. Within the binary horizon, the
        current trajectory must satisfy the binary constraints, i.e. every binary input is at its lower or upper
        bound (tolerance ``BINARY_TOL``), otherwise a ValueError is raised.

        :param N_horizon_binary: number of stages at which the binaries are fixed, see ``solve``.
            None or -1: all stages.
        """
        _, active_horizon = self._binary_horizon(N_horizon_binary)
        original_bounds = self._fix_binary_inputs(active_horizon)  # raises before anything is changed
        self._disable_binary_constraints()
        try:
            return super().solve()
        finally:
            self._restore_input_bounds(original_bounds)

    def _check_status(self, status: int, fail_on_nonzero_status: bool, print_stats_on_failure: bool) -> None:
        if status == 0:
            return
        if print_stats_on_failure:
            self.print_statistics()
        message = f"AcadosOcpSolver returned status {status} ({status_to_str(status)})"
        if fail_on_nonzero_status:
            raise RuntimeError(message)
        if print_stats_on_failure:
            warnings.warn(message)

    def _set_x0(self, x0_bar, full_iterate: bool, u_history) -> None:
        if not self._dwell.has_x0:
            raise ValueError("solve_for_x0 requires an initial state constraint set via ocp.constraints.x0.")
        x0_bar = self._full_state(0, x0_bar, full_iterate, u_history)
        self.set(0, "lbx", x0_bar)
        self.set(0, "ubx", x0_bar)

    def solve_for_x0(self, x0_bar, fail_on_nonzero_status=True,
                     print_stats_on_failure=True, full_iterate: bool = False,
                     N_horizon_binary: Optional[int] = None,
                     u_history: Optional[np.ndarray] = None) -> np.ndarray:
        """Solve from x0_bar and return u0. ``u_history`` (newest first) overrides the stored control history."""
        self._set_x0(x0_bar, full_iterate, u_history)
        status = self.solve(N_horizon_binary)
        self._check_status(status, fail_on_nonzero_status, print_stats_on_failure)
        return self.get(0, "u")

    def solve_for_x0_relaxed(self, x0_bar, fail_on_nonzero_status=True,
                             print_stats_on_failure=True, full_iterate: bool = False,
                             u_history: Optional[np.ndarray] = None) -> np.ndarray:
        """Solve the relaxed problem from x0_bar and return u0."""
        self._set_x0(x0_bar, full_iterate, u_history)
        status = self.solve_relaxed()
        self._check_status(status, fail_on_nonzero_status, print_stats_on_failure)
        return self.get(0, "u")

    def solve_for_x0_fixed_binaries(self, x0_bar, fail_on_nonzero_status=True,
                                    print_stats_on_failure=True, full_iterate: bool = False,
                                    u_history: Optional[np.ndarray] = None,
                                    N_horizon_binary: Optional[int] = None) -> np.ndarray:
        """Solve from x0_bar with the binary inputs fixed to their values in the current u trajectory and return u0.
        See ``solve_fixed_binaries``."""
        self._set_x0(x0_bar, full_iterate, u_history)
        status = self.solve_fixed_binaries(N_horizon_binary)
        self._check_status(status, fail_on_nonzero_status, print_stats_on_failure)
        return self.get(0, "u")

    # ---------------------------------------------------------------- accessors
    def get(self, stage_: int, field_: str, full_iterate: bool = False):
        value = super().get(stage_, field_)
        if field_ == "x" and not full_iterate:
            return value[self.n_history_at(stage_):]
        return value

    def set(self, stage_: int, field_: str, value_: np.ndarray, full_iterate: bool = False):
        if field_ == "x":
            value_ = self._full_state(stage_, value_, full_iterate)
        return super().set(stage_, field_, value_)

    def _split_augmented_states(self, flat: np.ndarray) -> List[np.ndarray]:
        """Split a flattened augmented state trajectory into the states of the stages 0, ..., N."""
        sizes = [self.n_history_at(stage) + self._nx_original for stage in range(self.N + 1)]
        if flat.size != sum(sizes):
            raise ValueError(f"Expected a flattened augmented-state trajectory of length {sum(sizes)}, got {flat.size}.")
        return np.split(flat, np.cumsum(sizes)[:-1])

    def get_flat(self, field_: str, full_iterate: bool = False) -> np.ndarray:
        value = super().get_flat(field_)
        if field_ == "x" and not full_iterate:
            states = self._split_augmented_states(np.asarray(value).reshape(-1))
            return np.concatenate([x[self.n_history_at(stage):] for stage, x in enumerate(states)])
        return value

    def set_flat(self, field_: str, value_: np.ndarray, full_iterate: bool = False) -> None:
        value_ = np.asarray(value_).reshape(-1)
        if field_ == "x" and not full_iterate:
            nx = self._nx_original
            if value_.size == (self.N + 1) * nx:  # all solver nodes
                original = value_.reshape(self.N + 1, nx)
            elif value_.size == (self.N_horizon_original + 1) * nx:  # nodes of the original OCP
                nodes = value_.reshape(self.N_horizon_original + 1, nx)
                original = nodes[[self._original_node(stage) for stage in range(self.N + 1)]]
            else:
                raise ValueError(
                    f"Expected a flattened original-state trajectory of length {(self.N + 1) * nx} (solver nodes) "
                    f"or {(self.N_horizon_original + 1) * nx} (nodes of the original OCP), got {value_.size}."
                )
            states = self._split_augmented_states(np.asarray(super().get_flat("x"), dtype=float).reshape(-1))
            for stage, x in enumerate(states):
                x[self.n_history_at(stage):] = original[stage]
            value_ = np.concatenate(states)
        return super().set_flat(field_, value_)

    def get_flat_iterate(self, full_iterate: bool = False) -> AcadosOcpFlattenedIterate:
        return AcadosOcpFlattenedIterate(
            x=self.get_flat("x", full_iterate),
            u=self.get_flat("u", full_iterate),
            z=self.get_flat("z", full_iterate),
            sl=self.get_flat("sl", full_iterate),
            su=self.get_flat("su", full_iterate),
            pi=self.get_flat("pi", full_iterate),
            lam=self.get_flat("lam", full_iterate),
        )

    def get_iterate(self, iteration: int = -1, full_iterate: bool = False) -> AcadosOcpIterate:
        nlp_iter = self.get_stats("nlp_iter")
        get_final_iterate = iteration == -1 or iteration == nlp_iter
        if not get_final_iterate and (iteration > nlp_iter or iteration < 0):
            raise ValueError("get_iterate: iteration needs to be nonnegative and <= nlp_iter or -1.")
        if not get_final_iterate and not self.ocp.solver_options.store_iterates:
            raise ValueError("get_iterate: the solver option store_iterates needs to be true in order to get intermediate iterates.")
        if not get_final_iterate and self.ocp.solver_options.nlp_solver_type == "SQP_RTI":
            raise NotImplementedError("get_iterate: SQP_RTI not supported.")

        result = {}
        for field_name in ["x", "u", "z", "sl", "su", "pi", "lam"]:
            trajectory = []
            for stage in range(self.N + 1):
                if stage < self.N or field_name not in ["u", "pi", "z"]:
                    if get_final_iterate:
                        value = self.get(stage, field_name, full_iterate=full_iterate)
                    else:
                        value = self._AcadosOcpSolver__ocp_nlp_get_from_iterate(iteration, stage, field_name)
                        if field_name == "x" and not full_iterate:
                            value = value[self.n_history_at(stage):]
                    trajectory.append(value)
            result[field_name] = trajectory
        return AcadosOcpIterate(**result)

    def get_iterates(self, full_iterate: bool = False) -> AcadosOcpIterates:
        return AcadosOcpIterates(
            iterate_list=[
                self.get_iterate(iteration, full_iterate=full_iterate)
                for iteration in range(self.get_stats("nlp_iter") + 1)
            ]
        )

    def set_iterate(self, iterate: Union[AcadosOcpIterate, AcadosOcpFlattenedIterate],
                    full_iterate: bool = False) -> None:
        """Load ``iterate`` into the solver. Its states are original states, or augmented ones if ``full_iterate``;
        all other fields have the dimensions of the augmented problem."""
        if isinstance(iterate, AcadosOcpFlattenedIterate):
            for field_name, value in iterate.__dict__.items():
                self.set_flat(field_name, value, full_iterate=full_iterate)
        elif isinstance(iterate, AcadosOcpIterate):
            for field_name, trajectory in iterate.__dict__.items():
                for stage, value in enumerate(trajectory):
                    self.set(stage, field_name, value, full_iterate=full_iterate)
        else:
            raise TypeError(f"Expected AcadosOcpIterate or AcadosOcpFlattenedIterate, got {type(iterate)}.")
