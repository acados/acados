#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import json
import os
import warnings
from dataclasses import dataclass, field
from datetime import datetime
from typing import Dict, List, Mapping, Optional, Union

import casadi as ca
import numpy as np

from .acados_ocp import AcadosOcp
from .acados_ocp_iterate import AcadosOcpFlattenedIterate, AcadosOcpIterate, AcadosOcpIterates
from .acados_ocp_solver import AcadosOcpSolver
from .utils import (ACADOS_INFTY, check_up_down_times, make_object_json_dumpable, status_to_str,
                    up_down_time_history_length)


# ----------------------------------------------------------------------------------------------------------------------
# Dwell-time specification
# ----------------------------------------------------------------------------------------------------------------------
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


# ----------------------------------------------------------------------------------------------------------------------
# Switching-penalty specification
# ----------------------------------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class SwitchingPenalty:
    """
    Switching penalty of one binary input b. At every stage k = 0, ..., N-1 the cost

        w_lin * (b_{k-1} - b_k) + 0.5 * w_quad * (b_{k-1} - b_k)^2

    is added, where b_{-1} is the previous input given by the control history (see ``u_history``).
    There is no term at the terminal stage, since there is no input b_N.

    :param w_lin: linear weight (any sign).
    :param w_quad: quadratic weight (>= 0, keeps the QP convex). Must be > 0 for LINEAR_LS / NONLINEAR_LS costs
        when ``w_lin != 0``, see ``AcadosMixedIntegerOcpSolver``.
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
        if self.w_quad < 0.0:
            raise ValueError(f"w_quad must be >= 0 to keep the QP convex, got {self.w_quad}.")

    @property
    def is_active(self) -> bool:
        return self.w_lin != 0.0 or self.w_quad != 0.0


# ----------------------------------------------------------------------------------------------------------------------
# Reformulation of the OCP (no solver needed, can be tested on its own)
# ----------------------------------------------------------------------------------------------------------------------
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
    dwell_lg: np.ndarray = None  # (N, len(dwell_idx)) stagewise lower bounds when the constraints are active
    dwell_ug: np.ndarray = None  # (N, len(dwell_idx)) stagewise upper bounds when the constraints are active
    switching_penalties: Dict[int, SwitchingPenalty] = field(default_factory=dict)  # penalty per binary input
    switching_inputs: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))  # inputs with active penalty
    # Reference entries appended to yref for the switching residuals of LINEAR_LS / NONLINEAR_LS stages
    switching_yref: np.ndarray = field(default_factory=lambda: np.array([], dtype=float))

    @property
    def n_history(self) -> int:
        return self.N_u_history * len(self.history_inputs)


# ----------------------------------------------------------------------------------------------------------------------
# Switching cost, for every cost type
# ----------------------------------------------------------------------------------------------------------------------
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
        if cost_type in _LS_COST_TYPES:
            bad = [i for i, p in penalties.items() if p.w_quad == 0.0]
            if bad:
                raise ValueError(
                    f"The {where} is a least-squares cost ({cost_type}). Switching penalties of binary inputs {bad} "
                    "have w_quad = 0, which cannot be written as a least-squares term. Use w_quad > 0 or an "
                    "EXTERNAL / CONVEX_OVER_NONLINEAR cost."
                )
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
    Append the switching residuals d to the least-squares cost 0.5 ||y - yref||_W^2.
    0.5 w (d - r)^2 = 0.5 w d^2 - w r d + const, so r = -w_lin / w_quad yields the linear weight.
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


def _add_switching_cost(ocp: AcadosOcp, info: DwellTimeReformulation, u_blocks) -> None:
    """
    Add sum_i  w_lin_i (b_{k-1,i} - b_{k,i}) + 0.5 w_quad_i (b_{k-1,i} - b_{k,i})^2  to the cost of stages 0..N-1.
    Must be called after the state was augmented and the numerical data was lifted (Vx, Vx_0 are padded).

    The structure of each cost type is preserved:
      - LINEAR_LS:  rows are appended to Vx, Vu, Vz, W, yref (extra rows of ny).
      - NONLINEAR_LS: d is appended to cost_y_expr; W and yref are extended.
      - CONVEX_OVER_NONLINEAR: d is appended to the inner expression, psi gets a convex quadratic in a new variable.
      - EXTERNAL: the penalty is added to cost_expr_ext_cost.
    """
    cost, model = ocp.cost, ocp.model
    inputs = [int(i) for i in info.switching_inputs]
    n = len(inputs)
    if n == 0:
        return

    pos = {int(i): m for m, i in enumerate(info.history_inputs)}  # u_{k-1}[i] is x_aug[pos[i]]
    w_lin = np.array([info.switching_penalties[i].w_lin for i in inputs], dtype=float)
    w_quad = np.array([info.switching_penalties[i].w_quad for i in inputs], dtype=float)
    nx, nu, nz = _symbolic_size(model.x), _symbolic_size(model.u), _symbolic_size(model.z)

    d_sym = ca.vertcat(*[u_blocks[0][pos[i]] - model.u[i] for i in inputs])  # b_{k-1} - b_k
    Cx, Cu = np.zeros((n, nx)), np.zeros((n, nu))
    for r, i in enumerate(inputs):
        Cx[r, pos[i]] = 1.0
        Cu[r, i] = -1.0
    y_shift = np.divide(-w_lin, w_quad, out=np.zeros(n), where=w_quad > 0.0)
    info.switching_yref = y_shift

    for suffix in _switching_cost_stages(cost):
        cost_type = _stage_cost_type(cost, suffix)

        if cost_type == "LINEAR_LS":
            ny_old = _ls_ny(cost, suffix)
            _append_linear_ls_rows(cost, suffix, Cx, Cu, nz, ny_old)
            _append_ls_weights(cost, suffix, w_quad, y_shift, ny_old)

        elif cost_type == "NONLINEAR_LS":
            y_expr = getattr(model, f"cost_y_expr{suffix}")
            if not _is_set(y_expr):
                raise ValueError(f"model.cost_y_expr{suffix} must be set for a NONLINEAR_LS cost.")
            ny_old = _ls_ny(cost, suffix)
            setattr(model, f"cost_y_expr{suffix}", ca.vertcat(y_expr, d_sym))
            _append_ls_weights(cost, suffix, w_quad, y_shift, ny_old)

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
            wl, wq = ca.DM(w_lin), ca.DM(w_quad)
            model.__setattr__(f"cost_y_expr{suffix}", ca.vertcat(y_expr, d_sym))
            model.__setattr__(f"cost_r_in_psi_expr{suffix}", ca.vertcat(r_in_psi, r_sw))
            model.__setattr__(f"cost_psi_expr{suffix}", psi + ca.dot(wl, r_sw) + 0.5 * ca.dot(r_sw, wq * r_sw))

        else:  # EXTERNAL
            ext = getattr(model, f"cost_expr_ext_cost{suffix}")
            if not _is_set(ext):
                raise ValueError(f"model.cost_expr_ext_cost{suffix} must be set for an EXTERNAL cost.")
            wl, wq = ca.DM(w_lin), ca.DM(w_quad)
            model.__setattr__(f"cost_expr_ext_cost{suffix}", ext + ca.dot(wl, d_sym) + 0.5 * ca.dot(d_sym, wq * d_sym))


def reformulate_ocp_with_dwell_times(ocp: AcadosOcp,
                                     dwell_times: Optional[Mapping[int, Union[DwellTime, dict]]] = None,
                                     default: Optional[DwellTime] = None,
                                     switching_penalties: Optional[Mapping[int, Union[SwitchingPenalty, dict]]] = None,
                                     default_switching_penalty: Optional[SwitchingPenalty] = None,
                                     ) -> DwellTimeReformulation:
    """
    Add dwell-time constraints and switching penalties for binary inputs to ``ocp`` (modified in place; call only
    once per OCP).

    The binary inputs are ``ocp.constraints.idxbinu``. Each of them gets the dwell time given in ``dwell_times``
    (dict: index in u -> DwellTime or dict of DwellTime arguments), or ``default`` if it is not listed. Likewise,
    each gets the switching penalty given in ``switching_penalties`` (index in u -> SwitchingPenalty or dict), or
    ``default_switching_penalty`` if it is not listed.
    Only binary inputs that need past values (dwell times, or an active switching penalty) get history states;
    continuous inputs never do. The history has the length of the longest requirement among the inputs.
    """
    constraints = ocp.constraints
    opts = ocp.solver_options
    nx_original = ocp.model.x.shape[0]

    binary_inputs = np.unique(np.asarray(constraints.idxbinu, dtype=int))

    # --- collect the specification of every binary input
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
    info = DwellTimeReformulation(nx_original=nx_original, binary_inputs=binary_inputs, dwell_times=specs,
                                  history_inputs=history_inputs, N_u_history=N_u_history,
                                  has_x0=constraints.has_x0,
                                  switching_penalties=penalties, switching_inputs=switching_inputs)
    if history_inputs.size == 0:
        return info  # nothing to do

    # --- checks
    if opts.qp_solver != "PARTIAL_CONDENSING_DAQP":
        raise ValueError("Binary inputs require solver_options.qp_solver = 'PARTIAL_CONDENSING_DAQP'.")
    if not opts.N_horizon:
        raise ValueError("Dwell-time constraints and switching penalties require N_horizon > 0.")
    if np.size(constraints.idxs_rev) or np.size(constraints.idxs_rev_0):
        raise NotImplementedError("Dwell-time constraints are not supported together with the idxs_rev slack formulation.")
    for i in history_inputs:
        pos = np.flatnonzero(np.asarray(constraints.idxbu) == i)
        if pos.size == 0:
            raise ValueError(f"Binary input {i} needs bounds [0, 1]: add it to constraints.idxbu, lbu, ubu.")
        if not (np.isclose(constraints.lbu[pos[0]], 0.0) and np.isclose(constraints.ubu[pos[0]], 1.0)):
            raise ValueError(
                f"Dwell-time constraints assume binary inputs in {{0, 1}}, but input {i} has bounds "
                f"[{constraints.lbu[pos[0]]}, {constraints.ubu[pos[0]]}]."
            )
    if active_penalties:
        _check_switching_cost_supported(ocp, active_penalties)
    ocp._make_consistent_discretization()  # sets time_steps; honours shooting_nodes if those were given

    # --- initial state: original size is padded with a zero history (all history inputs off)
    n_history = info.n_history
    x0_augmented = None
    if constraints.has_x0:
        x0 = np.asarray(constraints.x0, dtype=float).reshape(-1)
        if x0.size == nx_original + n_history:
            # reformulate_with_history expects the original state, the given history is restored afterwards
            x0_augmented = x0
            constraints.x0 = x0[n_history:]
        elif x0.size == nx_original:
            if any(specs[int(i)].max_downtime is not None for i in history_inputs):
                warnings.warn(
                    "ocp.constraints.x0 has the original size, so the control history is initialized as 'off'. "
                    "With max_downtime this forces the input on at the first stages. Pass the history in x0 "
                    "or in solve_for_x0(..., u_history=...) to avoid this.", UserWarning, stacklevel=3)
            if active_penalties:
                warnings.warn(
                    "ocp.constraints.x0 has the original size, so the previous input b_{-1} of the switching "
                    "penalty is initialized as 0. Pass the history in x0 or in "
                    "solve_for_x0(..., u_history=...) for the actual previous input.", UserWarning, stacklevel=3)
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
    _add_switching_cost(ocp, info, u_blocks)

    # --- one set of rows per binary input; u_blocks[j][m] = u_{k-1-j}[history_inputs[m]]
    all_idx, all_lg, all_ug = [], [], []
    for m, i in enumerate(history_inputs):
        spec = specs[int(i)]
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
    return info


# ----------------------------------------------------------------------------------------------------------------------
# Solver
# ----------------------------------------------------------------------------------------------------------------------
class AcadosMixedIntegerOcpSolver(AcadosOcpSolver):
    """OCP solver with binary inputs, individual dwell-time constraints and switching penalties per binary input.

    The OCP is formulated on the *original* model. Binary inputs are declared as usual, via
    ``constraints.idxbinu`` (bounds [0, 1] in ``idxbu``, ``lbu``, ``ubu``), and the solver needs
    ``qp_solver = 'PARTIAL_CONDENSING_DAQP'`` and ``globalization = 'FIXED_STEP'`` with step length 1 (a shortened
    step makes the binaries fractional). Dwell times and switching penalties are given per binary input::

        solver = AcadosMixedIntegerOcpSolver(
            ocp,
            dwell_times={1: DwellTime(min_uptime=3, min_downtime=2),
                         2: DwellTime(max_uptime=5)},
            switching_penalties={1: SwitchingPenalty(w_lin=0.0, w_quad=2.0),
                                 2: SwitchingPenalty(w_quad=0.5)},
        )

    Durations are multiples of ``time_steps[0]``. Binary inputs that are not listed get the defaults given by the
    keyword arguments ``min_uptime``, ``min_downtime``, ``max_uptime``, ``max_downtime`` (default: none) and
    ``default_switching_penalty`` (default: none).

    **Switching penalty.** For each binary input b with an active ``SwitchingPenalty``, the cost
    ``w_lin (b_{k-1} - b_k) + 0.5 w_quad (b_{k-1} - b_k)^2`` is added at the stages k = 0, ..., N-1 (b_{-1} comes
    from the control history, there is no term at the terminal stage). It works for all cost types and keeps their
    structure:

    * ``EXTERNAL``: added to ``cost_expr_ext_cost`` (and ``_0``).
    * ``CONVEX_OVER_NONLINEAR``: appended to the inner expression, with a convex quadratic added to psi.
    * ``LINEAR_LS`` / ``NONLINEAR_LS``: appended as extra residuals, so **ny grows by the number of penalized
      inputs** and ``W`` and ``yref`` get extra entries at the end (``yref`` entry ``-w_lin / w_quad``, see
      ``switching_yref``). Remember this when setting ``yref`` at runtime. These cost types need ``w_quad > 0``
      whenever ``w_lin != 0``.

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

    NOTE: ``ocp`` is modified in place, create the solver only once for an OCP object. Use ``DISCRETE`` dynamics
    (or IRK/GNSF, which become the mixed variants).

    State accessors expose only the original state by default. Pass ``full_iterate=True`` to access the augmented
    history states as well. Other fields (pi, lam, ...) always have the dimensions of the augmented problem.

    The history is initialized with zeros ("all inputs were off") when ``x0`` has the original size. Pass the real
    one to ``solve_for_x0`` as ``u_history`` with shape ``(N_u_history, len(history_inputs))``, row ``i`` being
    ``u_{k-1-i}[history_inputs]``; see ``update_u_history`` for closed-loop use. The history also defines b_{-1} of
    the switching penalty at stage 0.
    """

    def __init__(self, ocp: AcadosOcp,
                 dwell_times: Optional[Mapping[int, Union[DwellTime, dict]]] = None,
                 *,
                 min_uptime: int = 0,
                 min_downtime: int = 0,
                 max_uptime: Optional[int] = None,
                 max_downtime: Optional[int] = None,
                 switching_penalties: Optional[Mapping[int, Union[SwitchingPenalty, dict]]] = None,
                 default_switching_penalty: Optional[SwitchingPenalty] = None,
                 verbose: bool = False,
                 **solver_kwargs):
        self._check_full_step(ocp.solver_options.globalization, ocp.solver_options.globalization_fixed_step_length)
        default = DwellTime(min_uptime=min_uptime, min_downtime=min_downtime,
                            max_uptime=max_uptime, max_downtime=max_downtime)
        self._dwell = reformulate_ocp_with_dwell_times(ocp, dwell_times, default,
                                                       switching_penalties, default_switching_penalty)
        self._nx_original = self._dwell.nx_original
        self._n_history = self._dwell.n_history
        self._dwell_applied_horizon = None  # binary horizon for which the dwell bounds are currently set
        super().__init__(ocp, verbose=verbose, **solver_kwargs)

    # ---------------------------------------------------------------- properties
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
        """Binary inputs with an active switching penalty, in the order of the appended residuals."""
        return self._dwell.switching_inputs

    @property
    def switching_yref(self) -> np.ndarray:
        """Entries appended to ``yref`` for the switching residuals (LINEAR_LS / NONLINEAR_LS costs only)."""
        return self._dwell.switching_yref

    @property
    def idx_dwell_time_constraints(self) -> np.ndarray:
        """Indices of the dwell-time rows within the general linear constraints g."""
        return self._dwell.dwell_idx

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
        """Control history at ``stage`` of the current iterate, shape (N_u_history, len(history_inputs))."""
        x_aug = super().get(stage, "x")
        return x_aug[:self._n_history].reshape(self.N_u_history, len(self.history_inputs))

    def _full_state(self, stage: int, value: np.ndarray, full_iterate: bool,
                    u_history: Optional[np.ndarray] = None) -> np.ndarray:
        value = np.asarray(value, dtype=float).reshape(-1)
        n_full = self._nx_original + self._n_history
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
            augmented[self._n_history:] = value
        if u_history is not None:
            augmented[:self._n_history] = self._history_vector(u_history)
        return augmented


    def _set_dwell_time_constraints(self, active_horizon: int) -> None:
        """Activate the dwell-time rows at the stages < active_horizon, deactivate them at all others."""
        dwell = self._dwell
        if dwell.dwell_idx.size == 0 or self._dwell_applied_horizon == active_horizon:
            return
        for stage in range(self.N):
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


    def shift_solution(self,):
        """Warm start: shift the previous solution by one stage and repeat the last one."""
        iterate = self.get_iterate(full_iterate=True)
        xs = iterate.x
        us = iterate.u

        self.set_flat("x", np.asarray(xs[1:] + [xs[-1]]).flatten(), full_iterate=True)
        self.set_flat("u", np.asarray(us[1:] + [us[-1]]).flatten())


    @staticmethod
    def _check_full_step(globalization: str, fixed_step_length: float) -> None:
        """The MIQP step must be taken in full: a shortened step moves the binary inputs back to fractional
        values. Hence only FIXED_STEP globalization with step length 1 is supported."""
        if globalization != "FIXED_STEP":
            raise ValueError("AcadosMixedIntegerOcpSolver requires globalization = 'FIXED_STEP', got "
                             f"'{globalization}': a line search can shorten the step and make the binary inputs "
                             "fractional.")
        if fixed_step_length != 1.0:
            raise ValueError("AcadosMixedIntegerOcpSolver requires globalization_fixed_step_length = 1.0, got "
                             f"{fixed_step_length}: a shortened step makes the binary inputs fractional.")

    def options_set(self, field_, value_):
        if field_ == "globalization_fixed_step_length":
            self._check_full_step("FIXED_STEP", value_)
        return super().options_set(field_, value_)

    def reset(self, *args, **kwargs):
        """Reset the solver. A reset may restore the original constraint bounds, so the dwell bounds are set again."""
        self._dwell_applied_horizon = None
        return super().reset(*args, **kwargs)


    def _binary_horizon(self, N_horizon_binary: Optional[int]) -> tuple:
        """Return (binary_horizon, active_horizon): the option value (-1: all stages) and the number of stages."""
        binary_horizon = -1 if N_horizon_binary is None else int(N_horizon_binary)
        if binary_horizon < -1:
            raise ValueError("N_horizon_binary must be -1 or non-negative.")
        active_horizon = self.N if binary_horizon == -1 else min(binary_horizon, self.N)
        return binary_horizon, active_horizon


    def solve(self, N_horizon_binary: Optional[int] = None) -> int:
        """Solve an MI-QP arising from linearization at the current initial guess.

        :param N_horizon_binary: binary constraints and dwell-time constraints are enforced at the stages
            0, ..., N_horizon_binary - 1 only (later stages are relaxed). None or -1: all stages.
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
        if self.ocp.solver_options.nlp_solver_type == "SQP_RTI":
            status = super().solve()
        else:
            self.options_set("nlp_solver_max_iter", 1)
            self.options_set("tol_stat", 0.0)
            try:
                status = super().solve()
            finally:
                self.options_set("tol_stat", float(self.ocp.solver_options.nlp_solver_tol_stat))
                self.options_set("nlp_solver_max_iter", self.ocp.solver_options.nlp_solver_max_iter)

        # with max_iter = 1, MAXITER (2) means that the MIQP step was taken
        self._status = status if status != 2 else 0

        return self.status


    # absolute tolerance for a binary input to count as being at one of its bounds, see solve_fixed_binaries
    BINARY_TOL = 1e-6

    def _fix_binary_inputs(self, active_horizon: int) -> Dict[int, tuple]:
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
        idxbu = np.asarray(self.ocp.constraints.idxbu, dtype=int)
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

    def _restore_input_bounds(self, original: Dict[int, tuple]) -> None:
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

    @staticmethod
    def _check_status(status: int, fail_on_nonzero_status: bool, print_stats_on_failure: bool, solver) -> None:
        if status == 0:
            return
        if print_stats_on_failure:
            solver.print_statistics()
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
                     u_history: Optional[np.ndarray] = None):
        """Solve from x0_bar and return u0. ``u_history`` (newest first) overrides the stored control history."""
        self._set_x0(x0_bar, full_iterate, u_history)
        status = self.solve(N_horizon_binary)
        self._check_status(status, fail_on_nonzero_status, print_stats_on_failure, self)
        return self.get(0, "u")

    def solve_for_x0_relaxed(self, x0_bar, fail_on_nonzero_status=True,
                             print_stats_on_failure=True, full_iterate: bool = False,
                             u_history: Optional[np.ndarray] = None):
        """Solve the relaxed problem from x0_bar and return u0."""
        self._set_x0(x0_bar, full_iterate, u_history)
        status = self.solve_relaxed()
        self._check_status(status, fail_on_nonzero_status, print_stats_on_failure, self)
        return self.get(0, "u")

    def solve_for_x0_fixed_binaries(self, x0_bar, fail_on_nonzero_status=True,
                                    print_stats_on_failure=True, full_iterate: bool = False,
                                    u_history: Optional[np.ndarray] = None,
                                    N_horizon_binary: Optional[int] = None):
        """Solve from x0_bar with the binary inputs fixed to their values in the current u trajectory and return u0.
        See ``solve_fixed_binaries``."""
        self._set_x0(x0_bar, full_iterate, u_history)
        status = self.solve_fixed_binaries(N_horizon_binary)
        self._check_status(status, fail_on_nonzero_status, print_stats_on_failure, self)
        return self.get(0, "u")

    # ---------------------------------------------------------------- accessors
    def get(self, stage_: int, field_: str, full_iterate: bool = False):
        value = super().get(stage_, field_)
        if field_ == "x" and not full_iterate:
            return value[self._n_history:]
        return value

    def set(self, stage_: int, field_: str, value_: np.ndarray, full_iterate: bool = False):
        if field_ == "x":
            value_ = self._full_state(stage_, value_, full_iterate)
        return super().set(stage_, field_, value_)

    def get_flat(self, field_: str, full_iterate: bool = False) -> np.ndarray:
        value = super().get_flat(field_)
        if field_ == "x" and not full_iterate:
            return value.reshape(self.N + 1, -1)[:, self._n_history:].reshape(-1)
        return value

    def set_flat(self, field_: str, value_: np.ndarray, full_iterate: bool = False) -> None:
        value_ = np.asarray(value_).reshape(-1)
        if field_ == "x" and not full_iterate:
            if value_.size != (self.N + 1) * self._nx_original:
                raise ValueError(
                    f"Expected a flattened original-state trajectory of length "
                    f"{(self.N + 1) * self._nx_original}, got {value_.size}."
                )
            augmented = super().get_flat("x").reshape(self.N + 1, -1)
            augmented[:, self._n_history:] = value_.reshape(self.N + 1, self._nx_original)
            value_ = augmented.reshape(-1)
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
                            value = value[self._n_history:]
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
        if isinstance(iterate, AcadosOcpFlattenedIterate):
            for field_name, value in iterate.__dict__.items():
                if field_name == "x":
                    self.set_flat(field_name, value, full_iterate=full_iterate)
                else:
                    super().set_flat(field_name, value)
        elif isinstance(iterate, AcadosOcpIterate):
            for field_name, trajectory in iterate.__dict__.items():
                for stage, value in enumerate(trajectory):
                    self.set(stage, field_name, value, full_iterate=full_iterate)
        else:
            raise TypeError(f"Expected AcadosOcpIterate or AcadosOcpFlattenedIterate, got {type(iterate)}.")

    def store_iterate(self, filename: str = "", overwrite: bool = False,
                      verbose: bool = True, full_iterate: bool = False):
        if filename == "":
            filename = f"{self.ocp.name}_iterate.json"
        if not overwrite and os.path.isfile(filename):
            root, ext = os.path.splitext(filename)
            filename = root + datetime.now().strftime('%Y-%m-%d-%H:%M:%S.%f') + (ext or '.json')

        solution = {}
        length = len(str(self.N + 1))
        for stage in range(self.N + 1):
            stage_string = f'{stage:0{length}d}'
            for field_name in ["x", "u", "z", "sl", "su", "pi", "lam"]:
                if stage < self.N or field_name in ["x", "sl", "su", "lam"]:
                    solution[f"{field_name}_{stage_string}"] = self.get(stage, field_name, full_iterate=full_iterate)
        solution = {key: value for key, value in solution.items() if len(value) > 0}
        with open(filename, "w") as file:
            json.dump(solution, file, default=make_object_json_dumpable, indent=4, sort_keys=True)
        if verbose:
            print("stored current iterate in ", os.path.join(os.getcwd(), filename))

    def load_iterate(self, filename: str, verbose: bool = True, full_iterate: bool = False):
        if not os.path.isfile(filename):
            raise FileNotFoundError(f"load_iterate: failed, file does not exist: {os.path.join(os.getcwd(), filename)}")
        with open(filename, "r") as file:
            solution = json.load(file)
        if verbose:
            print(f"loading iterate {filename}")
        for key, value in solution.items():
            field_name, stage = key.split("_")
            self.set(int(stage), field_name, np.asarray(value), full_iterate=full_iterate)