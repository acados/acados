#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

import copy
import warnings
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Mapping, Optional, Tuple, Union

import casadi as ca
import numpy as np
from scipy.linalg import block_diag

from .acados_ocp import AcadosOcp
from .acados_multiphase_ocp import AcadosMultiphaseOcp
from .acados_ocp_iterate import AcadosOcpFlattenedIterate, AcadosOcpIterate, AcadosOcpIterates
from .acados_ocp_solver import AcadosOcpSolver
from .utils import ACADOS_INFTY, check_up_down_times, up_down_time_history_length, casadi_length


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
@dataclass()
class SwitchingPenalty:
    """
    Switching penalty of one binary input b. At every stage k = 0, ..., N-1 the cost::

        w_lin * |b_{k-1} - b_k| + 0.5 * w_quad * (b_{k-1} - b_k)^2

    is added to the total cost, where b_{-1} is the previous input given by the control history.

    Every switch is penalized equally, independent of the stage and its time step: acados multiplies all stage costs by
    ``solver_options.cost_scaling[k]`` (default: the time step of stage k), so the weights are divided by it.
    This uses the values of ``cost_scaling`` at creation of the solver, which must be positive at the stages 0, ..., N-1.
    Changing the scaling later, via ``cost_set(stage, 'scaling', ...)``, also scales the switching penalty.

    The l1 term is implemented exactly via a soft linear constraint 0 <= b_{k-1} - b_k <= 0 with a linear penalty on both slacks.
    The quadratic term is part of the cost if ``cost_scaling`` is the same at the stages 0, ..., N-1. Otherwise its weight
    depends on the stage, and it is implemented exactly via a quadratic penalty on the same slacks.

    :param w_lin: weight of the l1 penalty (>= 0).
    :param w_quad: weight of the quadratic penalty (>= 0).
    """
    w_lin: float = 0.0
    w_quad: float = 0.0

    def __post_init__(self):
        for name in ("w_lin", "w_quad"):
            value = getattr(self, name)
            if not isinstance(value, (int, float, np.integer, np.floating)):
                raise TypeError(f"{name} must be a real number, got {value!r}.")
            value = float(value)
            if value < 0.0:
                raise ValueError(f"{name} must be >= 0, got {value}.")
            setattr(self, name, value)
        if self.w_lin == 0.0 and self.w_quad == 0.0:
            raise ValueError("SwitchingPenalty needs w_lin > 0 or w_quad > 0.")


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
    dwell_lg: Optional[np.ndarray] = None  # (n_dwell_stages, len(dwell_idx)) stagewise lower bounds when the constraints are active
    dwell_ug: Optional[np.ndarray] = None  # (n_dwell_stages, len(dwell_idx)) stagewise upper bounds when the constraints are active
    switching_penalties: Dict[int, SwitchingPenalty] = field(default_factory=dict)  # penalty per penalized binary input
    switching_inputs: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))  # inputs with a switching penalty
    switching_scaling: Optional[np.ndarray] = None  # (N,) cost_scaling, by which the switching weights are divided
    # rows of g (soft, idxsg) of the switching penalty, one per input in switching_slack_inputs (same in every phase)
    switching_slack_idx: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))
    # position of the first slack of these rows within the slacks at stage 0 and at the later stages
    switching_slack_pos: Tuple[int, int] = (0, 0)
    idxbu: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))  # constraints.idxbu of the original OCP
    N_horizon: int = 0
    # Binary and dwell-time constraints are formulated at the stages 0, ..., N_horizon_binary - 1 (N_horizon: all)
    N_horizon_binary: int = 0

    # Multiphase formulation:
    # phase 0 has the full history and the dwell-time constraints,
    # the transition phase has the full history and drops it in its dynamics,
    # the third phase only keep the previous value of the inputs with switching penalty (switching_inputs).
    is_multiphase: bool = False

    @property
    def uniform_scaling(self) -> bool:
        """True if cost_scaling is the same at the stages 0, ..., N-1: the switching weights do not depend on the stage."""
        return self.switching_scaling is None or np.allclose(self.switching_scaling, self.switching_scaling[0],
                                                             rtol=1e-9, atol=0.0)

    @property
    def switching_cost_inputs(self) -> List[int]:
        """Inputs whose quadratic switching penalty is part of the cost."""
        return [int(i) for i in self.switching_inputs
                if self.uniform_scaling and self.switching_penalties[int(i)].w_quad > 0.0]

    @property
    def switching_slack_inputs(self) -> List[int]:
        """Inputs with a soft row: l1 penalty, or quadratic penalty with a weight that depends on the stage."""
        return [int(i) for i in self.switching_inputs
                if self.switching_penalties[int(i)].w_lin > 0.0 or not self.uniform_scaling]

    def switching_slack_weights(self, stage: int) -> Tuple[np.ndarray, np.ndarray]:
        """Linear and quadratic penalty of the slacks of the soft rows at ``stage`` of the original OCP."""
        penalties = [self.switching_penalties[i] for i in self.switching_slack_inputs]
        w_lin = np.array([p.w_lin for p in penalties], dtype=float)
        w_quad = np.array([0.0 if self.uniform_scaling else p.w_quad for p in penalties], dtype=float)
        return w_lin / self.switching_scaling[stage], w_quad / self.switching_scaling[stage]

    @property
    def switching_yref(self) -> np.ndarray:
        """Reference entries (zeros) appended to yref for the quadratic switching residuals."""
        return np.zeros(len(self.switching_cost_inputs))

    @property
    def switching_pos(self) -> np.ndarray:
        """Positions of the switching_inputs within the (sorted) history_inputs."""
        return np.searchsorted(self.history_inputs, self.switching_inputs)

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
        return self.n_history if self.has_full_history(stage) else len(self.switching_inputs)


# Switching cost, for every cost type
_LS_COST_TYPES = ("LINEAR_LS", "NONLINEAR_LS")
_SWITCHING_COST_TYPES = _LS_COST_TYPES + ("CONVEX_OVER_NONLINEAR", "EXTERNAL")
_SLACK_PENALTIES = ("zl", "zu", "Zl", "Zu")


def _cost_stages(cost):
    """(suffix, cost_type) of the path cost and, if set, of the initial cost."""
    yield "", cost.cost_type
    if cost.cost_type_0 is not None:
        yield "_0", cost.cost_type_0


def _check_switching_cost_supported(ocp: AcadosOcp, info: DwellTimeReformulation) -> None:
    """Fail early, before the OCP is modified."""
    cost, model = ocp.cost, ocp.model
    for suffix, cost_type in _cost_stages(cost):
        where = "initial cost (cost_type_0)" if suffix == "_0" else "path cost (cost_type)"
        if cost_type not in _SWITCHING_COST_TYPES:
            raise NotImplementedError(f"Switching penalties are not supported for the {where} of type {cost_type!r}.")
        if cost_type == "EXTERNAL" and casadi_length(getattr(model, f"cost_expr_ext_cost_custom_hess{suffix}", None)) > 0:
            raise NotImplementedError(
                f"Switching penalties are not supported together with cost_expr_ext_cost_custom_hess{suffix}: "
                "the custom Hessian would miss the Hessian of the penalty."
            )
        if cost_type == "CONVEX_OVER_NONLINEAR" and casadi_length(getattr(model, f"cost_conl_custom_outer_hess{suffix}", None)) > 0:
            raise NotImplementedError(
                f"Switching penalties are not supported together with cost_conl_custom_outer_hess{suffix}: "
                "the outer Hessian would have the wrong dimension."
            )
    if info.switching_slack_inputs:
        for suffix in ("", "_0"):
            if any(casadi_length(getattr(model, f"cost_{name}_expr{suffix}", None)) > 0 for name in _SLACK_PENALTIES):
                raise NotImplementedError(
                    f"The l1 switching penalty (w_lin > 0), and any switching penalty if cost_scaling differs between "
                    f"the stages, adds soft constraints, which is not supported together "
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


def _append_ls_weights(cost, suffix: str, w_quad: np.ndarray, ny_old: int) -> None:
    """Append residuals with weights w_quad and zero reference to the least-squares cost 0.5 ||y - yref||_W^2."""
    W_old = np.asarray(getattr(cost, f"W{suffix}"), dtype=float).reshape(ny_old, ny_old)
    setattr(cost, f"W{suffix}", block_diag(W_old, np.diag(w_quad)))

    yref_old = np.asarray(getattr(cost, f"yref{suffix}"), dtype=float).reshape(-1)
    if yref_old.size == 0:
        yref_old = np.zeros(ny_old)
    elif yref_old.size != ny_old:
        raise ValueError(f"cost.yref{suffix} must have length {ny_old}, got {yref_old.size}.")
    setattr(cost, f"yref{suffix}", np.concatenate((yref_old, np.zeros(w_quad.size))))


def _as_vector(value) -> np.ndarray:
    """1D float array; None (default of e.g. cost.zl_0) is empty."""
    return np.zeros(0) if value is None else np.asarray(value, dtype=float).reshape(-1)


def _insert_slack_penalties(cost, suffix: str, ns_old: int, pos: int, w_lin: np.ndarray,
                            w_quad: np.ndarray) -> None:
    """Insert the slack penalties zl = zu = w_lin, Zl = Zu = w_quad of new soft constraints at position ``pos``."""
    for field_name, new in zip(_SLACK_PENALTIES, (w_lin, w_lin, w_quad, w_quad)):
        name = f"{field_name}{suffix}"
        value = _as_vector(getattr(cost, name))
        if value.size != ns_old:
            raise ValueError(f"cost.{name} must have length {ns_old} (number of slacks), got {value.size}.")
        setattr(cost, name, np.insert(value, pos, new))


def _add_soft_switching_rows(ocp: AcadosOcp, Cx: np.ndarray, Cu: np.ndarray, w_lin: np.ndarray,
                             w_quad: np.ndarray) -> Tuple[np.ndarray, Tuple[int, int]]:
    """
    Penalty w_lin |d| + 0.5 w_quad d^2 with d = Cx x + Cu u = b_{k-1} - b_k: a soft linear constraint 0 <= d <= 0 at the
    stages 0, ..., N-1 with slack penalties zl = zu = w_lin and Zl = Zu = w_quad, such that at the optimum
    sl + su = |d|. The slacks of the general linear constraints come after those of bu and bx (path) and after
    those of bu (initial stage), see ocp_nlp_constraints_bgh.

    The slack penalties of the initial stage (cost.zl_0, ...) are extended in every phase of a multiphase OCP: they are
    unused after the first phase, but their dimensions are checked in all phases.

    :return: indices of the new rows within g, positions of their first slack at stage 0 and at the later stages.
    """
    constraints, cost = ocp.constraints, ocp.cost
    nsbu, nsbx, nsg = (np.size(constraints.idxsbu), np.size(constraints.idxsbx), np.size(constraints.idxsg))
    ns = nsbu + nsbx + nsg + np.size(constraints.idxsh) + np.size(constraints.idxsphi)
    ns_0 = nsbu + nsg + np.size(constraints.idxsh_0) + np.size(constraints.idxsphi_0)  # bx is not slacked at stage 0
    n = w_lin.size

    # initial-stage slack penalties: acados uses the path ones if none are given and ns_0 == ns
    if ns_0 > 0 and not any(_as_vector(getattr(cost, f"{name}_0")).size for name in _SLACK_PENALTIES):
        if ns_0 != ns:
            raise ValueError(f"At the initial stage, detected {ns_0} slack variables but no slack penalties "
                             "(cost.zl_0, zu_0, Zl_0, Zu_0) are defined.")
        for name in _SLACK_PENALTIES:
            setattr(cost, f"{name}_0", _as_vector(getattr(cost, name)))

    idx = ocp.add_linear_constraint(Cx, Cu, np.zeros(n), np.zeros(n))
    constraints.idxsg = np.concatenate((np.asarray(constraints.idxsg, dtype=int).reshape(-1), idx))
    for name in ("lsg", "usg"):  # slack lower bounds are 0 (default)
        value = _as_vector(getattr(constraints, name))
        if value.size > 0:
            setattr(constraints, name, np.concatenate((value, np.zeros(n))))

    _insert_slack_penalties(cost, "", ns, nsbu + nsbx + nsg, w_lin, w_quad)
    _insert_slack_penalties(cost, "_0", ns_0, nsbu + nsg, w_lin, w_quad)
    return idx, (nsbu + nsg, nsbu + nsbx + nsg)


def _add_switching_cost(ocp: AcadosOcp, info: DwellTimeReformulation, u_blocks,
                        history_inputs: np.ndarray) -> None:
    """
    Add sum_i  w_lin_i |b_{k-1,i} - b_{k,i}| + 0.5 w_quad_i (b_{k-1,i} - b_{k,i})^2  to the cost of stages 0..N-1.
    Must be called after the state was augmented with the history of ``history_inputs`` and the numerical data was lifted (Vx, Vx_0 are padded).

    acados multiplies the stage costs and slack penalties by cost_scaling, so all weights are divided by it.

    The l1 term is a soft linear constraint 0 <= b_{k-1} - b_k <= 0 with slack penalty w_lin. It is independent of the cost type.
    If cost_scaling differs between the stages, the quadratic term is a penalty on the same slacks. The weights registered
    here are the ones of stage 0, the solver sets them stagewise.

    Otherwise, the quadratic term preserves the structure of each cost type:
      - LINEAR_LS: rows are appended to Vx, Vu, Vz, W, yref (extra rows of ny).
      - NONLINEAR_LS: d is appended to cost_y_expr, W and yref are extended.
      - CONVEX_OVER_NONLINEAR: d is appended to the inner expression, psi gets a convex quadratic in a new variable.
      - EXTERNAL: the penalty is added to cost_expr_ext_cost.
    """
    cost, model = ocp.cost, ocp.model
    inputs = [int(i) for i in info.switching_inputs]
    if not inputs:
        return

    pos = {int(i): m for m, i in enumerate(history_inputs)}  # u_{k-1}[i] is x_aug[pos[i]]
    nx, nu, nz = casadi_length(model.x), casadi_length(model.u), casadi_length(model.z)

    def difference(selected: List[int]):
        """d = b_{k-1} - b_k of the selected inputs, symbolic and as d = Cx x + Cu u."""
        d_sym = ca.vertcat(*[u_blocks[0][pos[i]] - model.u[i] for i in selected])
        Cx, Cu = np.zeros((len(selected), nx)), np.zeros((len(selected), nu))
        for r, i in enumerate(selected):
            Cx[r, pos[i]] = 1.0
            Cu[r, i] = -1.0
        return d_sym, Cx, Cu

    # --- l1 term, and quadratic term with stage-dependent weight: soft linear constraints
    if info.switching_slack_inputs:
        _, Cx, Cu = difference(info.switching_slack_inputs)
        info.switching_slack_idx, info.switching_slack_pos = _add_soft_switching_rows(
            ocp, Cx, Cu, *info.switching_slack_weights(0))

    # --- quadratic term with constant weight: in the cost
    quad_inputs = info.switching_cost_inputs
    if not quad_inputs:
        return
    w_quad = np.array([info.switching_penalties[i].w_quad for i in quad_inputs], dtype=float) / info.switching_scaling[0]
    d_sym, Cx, Cu = difference(quad_inputs)

    for suffix, cost_type in _cost_stages(cost):

        if cost_type == "LINEAR_LS":
            ny_old = _ls_ny(cost, suffix)
            _append_linear_ls_rows(cost, suffix, Cx, Cu, nz, ny_old)
            _append_ls_weights(cost, suffix, w_quad, ny_old)

        elif cost_type == "NONLINEAR_LS":
            y_expr = getattr(model, f"cost_y_expr{suffix}")
            if casadi_length(y_expr) == 0:
                raise ValueError(f"model.cost_y_expr{suffix} must be set for a NONLINEAR_LS cost.")
            ny_old = _ls_ny(cost, suffix)
            setattr(model, f"cost_y_expr{suffix}", ca.vertcat(y_expr, d_sym))
            _append_ls_weights(cost, suffix, w_quad, ny_old)

        elif cost_type == "CONVEX_OVER_NONLINEAR":
            # cost = psi(r), r = cost_y_expr(x, u, z, p), r symbolic in cost_r_in_psi_expr
            y_expr = getattr(model, f"cost_y_expr{suffix}")
            r_in_psi = getattr(model, f"cost_r_in_psi_expr{suffix}")
            psi = getattr(model, f"cost_psi_expr{suffix}")
            if not (casadi_length(y_expr) > 0 and casadi_length(r_in_psi) > 0 and casadi_length(psi) > 0):
                raise ValueError(
                    f"model.cost_y_expr{suffix}, cost_r_in_psi_expr{suffix} and cost_psi_expr{suffix} "
                    "must be set for a CONVEX_OVER_NONLINEAR cost."
                )
            for r, (i, w) in enumerate(zip(quad_inputs, w_quad)):
                ocp._add_L2_penalty_stage(d_sym[r], d_sym[r], float(w), f"r_switching{suffix}_{i}", suffix)

        else:  # EXTERNAL
            ext = getattr(model, f"cost_expr_ext_cost{suffix}")
            if casadi_length(ext) == 0:
                raise ValueError(f"model.cost_expr_ext_cost{suffix} must be set for an EXTERNAL cost.")
            wq = ca.DM(w_quad)
            setattr(model, f"cost_expr_ext_cost{suffix}", ext + 0.5 * ca.dot(d_sym, wq * d_sym))


def _collect_per_input(given: Optional[Mapping[int, Union[object, dict]]], cls, default, binary_inputs: np.ndarray,
                       label: str) -> dict:
    """Map input index -> ``cls`` instance: the ``given`` ones, ``default`` (if not None) for all other binary inputs."""
    collected = {}
    for key, spec in (given or {}).items():
        i = int(key)
        if i not in binary_inputs:
            raise ValueError(
                f"{label} given for input {i}, which is not a binary input. "
                f"Binary inputs are declared via ocp.constraints.idxbinu (currently {binary_inputs.tolist()})."
            )
        collected[i] = spec if isinstance(spec, cls) else cls(**spec)
    if default is not None:
        for i in binary_inputs:
            collected.setdefault(int(i), default)
    return collected


def _collect_specification(ocp: AcadosOcp,
                           dwell_times: Optional[Mapping[int, Union[DwellTime, dict]]],
                           default: Optional[DwellTime],
                           switching_penalties: Optional[Mapping[int, Union[SwitchingPenalty, dict]]],
                           default_switching_penalty: Optional[SwitchingPenalty]) -> DwellTimeReformulation:
    """
    Collect dwell times and switching penalties per binary input and decide which inputs need a history.
    Does not modify the OCP.
    """
    constraints = ocp.constraints
    nx_original = ocp.model.x.shape[0]
    binary_inputs = np.unique(np.asarray(constraints.idxbinu, dtype=int))

    default = default if default is not None else DwellTime()
    if binary_inputs.size == 0:
        if default.history_length > 0:
            raise ValueError("Default dwell times given, but ocp.constraints.idxbinu is empty.")
        if default_switching_penalty is not None:
            raise ValueError("Default switching penalty given, but ocp.constraints.idxbinu is empty.")
    specs = _collect_per_input(dwell_times, DwellTime, default, binary_inputs, "Dwell time")
    penalties = _collect_per_input(switching_penalties, SwitchingPenalty, default_switching_penalty, binary_inputs,
                                   "Switching penalty")
    switching_inputs = np.array(sorted(penalties), dtype=int)

    # a switching penalty needs at least the previous input b_{k-1}
    def required_history(i: int) -> int:
        return max(specs[i].history_length, 1 if i in penalties else 0)

    history_inputs = np.array(sorted(int(i) for i in binary_inputs if required_history(int(i)) > 0), dtype=int)
    N_u_history = max((required_history(int(i)) for i in history_inputs), default=0)
    N = int(ocp.solver_options.N_horizon or 0)
    return DwellTimeReformulation(nx_original=nx_original, binary_inputs=binary_inputs, dwell_times=specs,
                                  history_inputs=history_inputs, N_u_history=N_u_history,
                                  has_x0=constraints.has_x0,
                                  switching_penalties=penalties, switching_inputs=switching_inputs,
                                  idxbu=np.asarray(constraints.idxbu, dtype=int).copy(),
                                  N_horizon=N, N_horizon_binary=N)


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
    ocp._make_consistent_discretization()  # sets time_steps; honours shooting_nodes if those were given
    if info.switching_penalties:
        N = int(opts.N_horizon)
        scaling = np.asarray(opts.time_steps if opts.cost_scaling is None else opts.cost_scaling[:N], dtype=float)
        if scaling.shape != (N,) or not np.all(scaling > 0.0):
            raise ValueError("Switching penalties require positive solver_options.cost_scaling at the stages "
                             f"0, ..., N-1, got {scaling}.")
        info.switching_scaling = scaling
        _check_switching_cost_supported(ocp, info)


def _strip_x0_history(ocp: AcadosOcp, nx_original: int) -> None:
    """Reduce constraints.x0 to the original state (the last nx_original entries), if it contains a history."""
    constraints = ocp.constraints
    if constraints.has_x0:
        x0 = np.asarray(constraints.x0, dtype=float).reshape(-1)
        if x0.size != nx_original:
            constraints.x0 = x0[-nx_original:]


def _augment_with_history(ocp: AcadosOcp, info: DwellTimeReformulation, history_inputs: np.ndarray,
                          N_u_history: int, first_phase: bool) -> None:
    """
    Augment the OCP with the history of ``history_inputs`` (N_u_history samples each) and add the switching cost.

    :param first_phase: the OCP contains the initial stage and the binary horizon: the dwell-time rows are added (their
        indices and bounds are stored in ``info``), the size of constraints.x0 is checked and a history in x0 is kept.
        Otherwise x0 is irrelevant and reduced to the original state.
    """
    constraints = ocp.constraints
    nx_original = info.nx_original
    n_history = N_u_history * len(history_inputs)
    if not first_phase:
        _strip_x0_history(ocp, nx_original)
    if n_history == 0:
        return

    # --- initial state: original size is padded with a zero history (all history inputs off)
    x0_augmented = None
    if first_phase and constraints.has_x0:
        x0 = np.asarray(constraints.x0, dtype=float).reshape(-1)
        if x0.size == nx_original + n_history:
            # reformulate_with_history expects the original state, the given history is restored afterwards
            x0_augmented = x0
            constraints.x0 = x0[n_history:]
        elif x0.size == nx_original:
            if any(info.dwell_times[int(i)].max_downtime is not None for i in history_inputs):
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
    _add_switching_cost(ocp, info, u_blocks, history_inputs)

    if not first_phase:
        return

    # --- one set of rows per binary input; u_blocks[j][m] = u_{k-1-j}[history_inputs[m]]
    # only the time steps of the stages with dwell-time rows matter: the grid after them is arbitrary
    time_steps = ocp.solver_options.time_steps[:info.n_dwell_stages]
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
            time_steps=time_steps,
        )
        if len(idx) > 0:
            all_idx.append(idx)
            all_lg.append(lg)
            all_ug.append(ug)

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
    Add dwell-time constraints and switching penalties for binary inputs.
    The history and the dwell-time rows are part of every stage.

    Data that depends on the stage has to be set in the solver, which AcadosMixedIntegerOcpSolver does: the bounds
    ``dwell_lg``, ``dwell_ug``, and, if cost_scaling differs between the stages, the slack penalties of the switching
    penalty, see ``DwellTimeReformulation.switching_slack_weights``.

    The binary inputs are ``ocp.constraints.idxbinu``.
    Each of them gets the dwell time given in ``dwell_times`` or ``default`` if it is not listed.
    Likewise, each gets the switching penalty given in ``switching_penalties`` (index in u -> SwitchingPenalty or dict), or ``default_switching_penalty`` if it is not listed.
    Only binary inputs that need past values (dwell times, or a switching penalty) get history states, continuous inputs never do.
    The history has the length of the longest requirement among the inputs.
    """
    _, info = formulate_mixed_integer_problem(ocp, None, dwell_times, default, switching_penalties,
                                              default_switching_penalty)
    return info


def _insert_stage_value(value, N: int, stage: int):
    """Insert an entry at ``stage`` into a per-stage option array of length N (scalars are kept)."""
    if np.ndim(value) == 0 or np.size(value) != N:
        return value
    arr = np.asarray(value).reshape(-1)
    return np.insert(arr, stage, arr[0])


def _create_transition_phase(info: DwellTimeReformulation, x_aug, p_global, name: str) -> AcadosOcp:
    """
    Transition stage without inputs, cost or constraints: keep the previous value of the switching inputs, u_{k-1}[switching_inputs], and the original state, dropping all other history states.
    """
    n_full = info.n_history + info.nx_original
    columns = info.switching_pos.tolist() + list(range(info.n_history, n_full))

    sym = type(x_aug)
    transition = AcadosOcp()
    transition.model.name = name
    transition.model.x = sym.sym("x_transition", n_full)
    transition.model.u = sym.sym("u_transition", 0, 0)
    transition.model.disc_dyn_expr = ca.vertcat(*[transition.model.x[i] for i in columns])
    if casadi_length(p_global) > 0:
        transition.model.p_global = p_global
    transition.model.cost_expr_ext_cost = sym(0)
    transition.cost.cost_type = "EXTERNAL"
    transition.solver_options.integrator_type = "DISCRETE"
    return transition


def _parse_binary_horizon(N_horizon_binary: Optional[int], N_default: int, N_max: int) -> int:
    """Number of stages with binary constraints: ``N_default`` for None or -1, otherwise the given non-negative value, capped at ``N_max``."""
    if N_horizon_binary is None or int(N_horizon_binary) == -1:
        return N_default
    value = int(N_horizon_binary)
    if value < 0:
        raise ValueError(f"N_horizon_binary must be None, -1 or non-negative, got {N_horizon_binary}.")
    return min(value, N_max)


def _assemble_multiphase_ocp(ocp: AcadosOcp, phases: List[Tuple[AcadosOcp, int]], N_bin: int) -> AcadosMultiphaseOcp:
    """
    Multiphase OCP from ``phases`` [(phase OCP, number of stages)], with the solver options of the OCP.
    Per-stage options get an entry for the transition stage at ``N_bin``.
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
        setattr(opts, field_name, _insert_stage_value(getattr(opts, field_name), N, N_bin))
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

    Otherwise, a MOCP with N + 1 stages is created from copies of ``ocp``::

        phase 0,     stages 0, ..., N_bin - 1:      x = [history of history_inputs, x], binary and dwell-time
                                                     constraints, switching penalties
        transition,  stage N_bin:                   no inputs, no cost, no constraints, time step 0, DISCRETE
                                                     dynamics x+ = S x that drop the history states
        phase 2,     stages N_bin + 1, ..., N + 1:  x = [u_{k-1}[switching_inputs], x] (only x without switching
                                                     penalties), continuous inputs, switching penalties,
                                                     the integrator of ``ocp``

    The requirements of the dwell times on the time grid only apply to the stages 0, ..., N_bin - 1 in this case.

    Stage k >= N_bin is stage k + 1 of the MOCP. The nodes N_bin and N_bin + 1 of the
    MOCP both hold the original node N_bin.

    :return: (problem, info): the AcadosOcp or AcadosMultiphaseOcp to create the solver from, and the
        :py:class:`DwellTimeReformulation`.
    """
    N = int(ocp.solver_options.N_horizon or 0)
    N_bin = _parse_binary_horizon(N_horizon_binary, N_default=N, N_max=N)

    info = _collect_specification(ocp, dwell_times, default, switching_penalties, default_switching_penalty)
    info.N_horizon_binary = N_bin
    reduces_history = info.n_history > len(info.switching_inputs)

    if N_bin == 0 or N_bin >= N or not reduces_history:
        # single phase: the history is needed at all stages anyway, or there is no stage without binaries
        if info.history_inputs.size > 0:
            _check_history_formulation(ocp, info)
            _augment_with_history(ocp, info, info.history_inputs, info.N_u_history, first_phase=True)
        return ocp, info

    _check_history_formulation(ocp, info)  # sets ocp.solver_options.time_steps
    info.is_multiphase = True

    # phase 0: full history, binary and dwell-time constraints
    phase_0 = copy.deepcopy(ocp)
    _augment_with_history(phase_0, info, info.history_inputs, info.N_u_history, first_phase=True)
    phase_0.model.name = f"{ocp.model.name}_binary"

    # transition: drops all history states but the previous switching inputs
    transition = _create_transition_phase(info, phase_0.model.x, ocp.model.p_global,
                                          f"{ocp.model.name}_transition")

    # phase 2: history of the switching inputs only, integrator of the original OCP
    tail = copy.deepcopy(ocp)
    _augment_with_history(tail, info, info.switching_inputs, 1, first_phase=False)
    tail.constraints.idxbinu = np.array([], dtype=int)
    tail.model.name = f"{ocp.model.name}_continuous"

    phases = [(phase_0, N_bin), (transition, 1), (tail, N - N_bin)]
    return _assemble_multiphase_ocp(ocp, phases, N_bin), info


class AcadosMixedIntegerOcpSolver(AcadosOcpSolver):
    """OCP solver with binary inputs, individual dwell-time constraints and switching penalties per binary input.

    The OCP is formulated on the *original* model. The given ``ocp`` is copied and not modified, the reformulated
    problem is available as ``solver.ocp``.
    Binary inputs are declared as usual, via ``constraints.idxbinu``, and the solver needs ``qp_solver = 'PARTIAL_CONDENSING_DAQP'``.
    Dwell times and switching penalties are given per binary input::

        solver = AcadosMixedIntegerOcpSolver(
            ocp,
            dwell_times={1: DwellTime(min_uptime=3, min_downtime=2),
                         2: DwellTime(max_uptime=5)},
            switching_penalties={1: SwitchingPenalty(w_lin=1.0, w_quad=2.0),
                                 2: SwitchingPenalty(w_quad=0.5)},
        )

    Durations are multiples of ``time_steps[0]``.

    **Switching penalty.** For each binary input b with a ``SwitchingPenalty``, the cost ``w_lin |b_{k-1} - b_k| + 0.5 w_quad (b_{k-1} - b_k)^2`` is added at the stages k = 0, ..., N-1.
    Every switch is penalized equally: the weights are divided by ``solver_options.cost_scaling[k]`` (by default the time step of stage k), by which acados multiplies the stage cost, see ``SwitchingPenalty``.
    Keep this in mind when changing ``W``, ``zl``, ``zu``, ``Zl`` or ``Zu`` at runtime: the entries of the switching penalty are the divided weights.

    The l1 term is an exact penalty via slacks: the row ``0 <= b_{k-1} - b_k <= 0`` is appended to the general linear constraints and softened.
    Hence **ng and ns grow by the number of inputs with w_lin > 0**, the new slacks come after the existing soft rows of g.
    Slack penalties given as expressions are not supported together with the l1 term.

    If ``cost_scaling`` differs between the stages 0, ..., N-1, e.g. by default on a non-uniform grid, the quadratic term is a penalty on the same slacks, and every input with a switching penalty has such a row.
    Otherwise, the quadratic term is part of the cost and keeps the structure of each cost type:

    * ``EXTERNAL``: added to ``cost_expr_ext_cost`` (and ``_0``).
    * ``CONVEX_OVER_NONLINEAR``: appended to the inner expression, with a convex quadratic added to psi.
    * ``LINEAR_LS`` / ``NONLINEAR_LS``: appended as extra residuals.

    Custom Hessians are not supported together with switching penalties.

    The constructor augments the state with the history of those binary inputs that have dwell-time or switching-penalty requirements (and only those, never continuous inputs), see ``AcadosOcp.reformulate_with_history``::

        x_aug = [u_{k-1}[history_inputs], ..., u_{k-N_u_history}[history_inputs], x_k]

    and maps all state-dependent numerical data to the augmented state:
    ``constraints.x0``, ``idxbx_0``, ``idxbx``, ``idxbx_e``, ``idxbinx``,
    linear constraints ``C`` and ``C_e``, and ``cost.Vx_0``, ``cost.Vx``, ``cost.Vx_e`` (LINEAR_LS costs).
    Symbolic cost and constraint expressions that use the original state stay valid.
    Not remapped: custom Hessians and the ``idxs_rev`` slack formulation (not supported).

    **Binary horizon.** With ``N_horizon_binary = N_bin`` (given at creation), binary and dwell-time constraints are formulated at the stages 0, ..., N_bin - 1 only, and the solver is created from a MOCP with N + 1 stages:

    * phase 0: stages 0, ..., N_bin - 1: augmented state with the full history, binary and dwell-time constraints,
    * phase 1: transition, stage N_bin: no inputs, no cost, time step 0, DISCRETE dynamics x+ = S x, where the selection matrix S drops the history states,
    * phase 2: stages N_bin + 1, ..., N + 1: original model and integrator, augmented only by ``u_{k-1}[switching_inputs]`` if there are switching penalties.

    The solver uses the stage indices of the MOCP: stage k >= N_bin of the original OCP is stage k + 1, see ``stage_index`` and ``transition_stage``.
    At ``solve`` time, the binary horizon can be shortened further, but not extended beyond N_bin.
    Without ``N_horizon_binary``, or with N_bin = 0 or N_bin >= N, the history is part of every stage (single-phase OCP with N stages).

    State accessors expose only the original state by default.
    Pass ``full_iterate=True`` to access the augmented history states as well, their number depends on the stage in the multiphase case (``n_history_at``).
    Other fields (pi, lam, ...) always have the dimensions of the augmented problem.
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
        # values of the options that are changed temporarily in the MIQP solve, updated by options_set
        self._user_options = {}
        default = DwellTime(min_uptime=min_uptime, min_downtime=min_downtime,
                            max_uptime=max_uptime, max_downtime=max_downtime)
        # the reformulation works in place: copy, such that ocp can be used to create further solvers
        problem, self._dwell = formulate_mixed_integer_problem(copy.deepcopy(ocp), N_horizon_binary, dwell_times, default,
                                                               switching_penalties, default_switching_penalty)
        self._nx_original = self._dwell.nx_original
        self._n_history = self._dwell.n_history
        # positions of the binary inputs in lbu, ubu
        self._binary_bound_pos = np.array([np.flatnonzero(self._dwell.idxbu == i)[0]
                                           for i in self._dwell.binary_inputs], dtype=int)
        self._dwell_applied_horizon = None  # binary horizon for which the dwell bounds are currently set
        super().__init__(problem, verbose=verbose, **solver_kwargs)
        self._user_options = self._initial_options()
        self._set_switching_slack_penalties()

    def _set_switching_slack_penalties(self) -> None:
        """Set the slack penalties of the switching penalty stagewise, if they depend on the stage."""
        dwell = self._dwell
        n = len(dwell.switching_slack_idx)
        if n == 0 or dwell.uniform_scaling:
            return
        for k in range(dwell.N_horizon):
            stage = self.stage_index(k)
            pos = dwell.switching_slack_pos[0 if k == 0 else 1]
            w_lin, w_quad = dwell.switching_slack_weights(k)
            for name, value in zip(_SLACK_PENALTIES, (w_lin, w_lin, w_quad, w_quad)):
                penalty = self.cost_get(stage, name)
                penalty[pos:pos + n] = value
                self.cost_set(stage, name, penalty)

    def _initial_options(self) -> dict:
        """Values at creation of the options that are changed temporarily in ``solve``."""
        opts = self.ocp.solver_options
        return {"nlp_solver_max_iter": opts.nlp_solver_max_iter,
                "tol_stat": float(opts.nlp_solver_tol_stat),
                "force_full_step": bool(opts.force_full_step)}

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
        """Switching penalty per penalized binary input."""
        return dict(self._dwell.switching_penalties)

    @property
    def switching_inputs(self) -> np.ndarray:
        """Binary inputs with a switching penalty, in increasing order."""
        return self._dwell.switching_inputs

    @property
    def switching_yref(self) -> np.ndarray:
        """Entries appended to ``yref`` for the quadratic switching residuals, one per input with w_quad > 0
        (LINEAR_LS / NONLINEAR_LS costs only). Empty if cost_scaling differs between the stages."""
        return self._dwell.switching_yref

    @property
    def switching_slack_idx(self) -> np.ndarray:
        """Indices of the soft rows of the switching penalty within the general linear constraints g, in the order of
        ``switching_inputs``: one per input with w_lin > 0, or one per input with a switching penalty if cost_scaling
        differs between the stages."""
        return self._dwell.switching_slack_idx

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
            if u_history is not None or n_history == 0:  # the history part is overwritten below or empty
                augmented = np.concatenate((np.zeros(n_history), value))
            else:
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
        # only the stages between the previous and the new horizon change
        start, end = 0, dwell.n_dwell_stages
        if self._dwell_applied_horizon is not None:
            start, end = sorted((self._dwell_applied_horizon, active_horizon))
        for name, active, inactive in (("lg", dwell.dwell_lg, -ACADOS_INFTY), ("ug", dwell.dwell_ug, ACADOS_INFTY)):
            if np.all(active == inactive):
                continue  # one-sided rows, e.g. minimum uptime only: this side never changes
            for stage in range(start, min(end, dwell.n_dwell_stages)):
                bound = self.constraints_get(stage, name)
                bound[dwell.dwell_idx] = active[stage] if stage < active_horizon else inactive
                self.constraints_set(stage, name, bound)
        self._dwell_applied_horizon = active_horizon

    def _history_states(self, stage: int, history: np.ndarray) -> np.ndarray:
        """History states at ``stage`` from the full history (N_u_history, len(history_inputs)) at that stage."""
        if self._dwell.has_full_history(stage):
            return history.reshape(-1)
        return history[0, self._dwell.switching_pos] if self.N_u_history > 0 else np.zeros(0)

    def shift_solution(self) -> None:
        """Warm start: shift the previous solution by one stage of the original OCP and repeat the last one.

        The original states and the inputs are shifted in time (the transition stage takes no time), the history
        states are computed from the shifted inputs, starting with the history at stage 1 of the previous
        solution."""
        N = self.N_horizon_original
        states = self._split_augmented_states(super().get_flat("x"))
        xs = [states[self.stage_index(k)][-self._nx_original:] for k in range(N + 1)]  # original nodes
        us = super().get_flat("u").reshape(N, -1)  # the transition stage has no inputs
        xs_shifted = xs[1:] + [xs[-1]]
        us_shifted = np.vstack((us[1:], us[-1:]))

        # inputs in the history, oldest first: the history at stage 0 of the previous solution, u_0, shifted inputs.
        # The full history at the original node k are the N_u_history samples before entry k + 1 + N_u_history.
        n_hist = self.N_u_history
        history_0 = states[0][:self._n_history].reshape(n_hist, len(self.history_inputs))
        samples = np.vstack((history_0[::-1], us[:1, self.history_inputs], us_shifted[:, self.history_inputs]))
        x_flat = []
        for stage in range(self.N + 1):
            k = self._original_node(stage)
            x_flat += [self._history_states(stage, samples[k + 1:k + 1 + n_hist][::-1]), xs_shifted[k]]
        super().set_flat("x", np.concatenate(x_flat))
        super().set_flat("u", us_shifted.reshape(-1))

    @staticmethod
    def _check_full_step(nlp_solver_type: str, globalization: str, fixed_step_length: float) -> None:
        """
        The MIQP step must be taken in full: a shortened step moves the binary inputs back to fractional values.
        SQP and SQP_WITH_FEASIBLE_QP force the full step in ``solve``, SQP_RTI does not support force_full_step and needs FIXED_STEP globalization with step length 1.
        """
        if nlp_solver_type != "SQP_RTI":
            return
        if globalization != "FIXED_STEP":
            raise ValueError(f"AcadosMixedIntegerOcpSolver with nlp_solver_type = 'SQP_RTI' requires globalization = 'FIXED_STEP', got '{globalization}'.")
        if fixed_step_length != 1.0:
            raise ValueError(f"AcadosMixedIntegerOcpSolver with nlp_solver_type = 'SQP_RTI' requires globalization_fixed_step_length = 1.0, got {fixed_step_length}")

    def options_set(self, field_, value_):
        if field_ == "globalization_fixed_step_length":
            self._check_full_step(self.ocp.solver_options.nlp_solver_type, "FIXED_STEP", value_)
        status = super().options_set(field_, value_)
        name = "nlp_solver_max_iter" if field_ == "max_iter" else field_
        if name in ("nlp_solver_max_iter", "tol_stat", "force_full_step"):
            self._user_options[name] = value_
        return status

    def reset(self, reset_qp_solver_mem: bool = True, reset_numerical_values: bool = False,
              reset_solver_options: bool = False, reset_x_to_x0_bar: bool = False) -> None:
        """Reset the solver. A reset may restore the original constraint bounds, so the dwell bounds are set again."""
        self._dwell_applied_horizon = None
        super().reset(reset_qp_solver_mem=reset_qp_solver_mem, reset_numerical_values=reset_numerical_values,
                      reset_solver_options=reset_solver_options, reset_x_to_x0_bar=reset_x_to_x0_bar)
        if reset_numerical_values:  # restores the penalties of the OCP description, which are the ones of stage 0
            self._set_switching_slack_penalties()
        if reset_solver_options:
            self._user_options = self._initial_options()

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

        # SQP checks convergence *before* solving the QP, so an iterate that already satisfies the NLP tolerances would be returned unchanged, possibly with fractional binaries.
        if self.ocp.solver_options.nlp_solver_type == "SQP_RTI":
            status = super().solve()
        else:
            super().options_set("nlp_solver_max_iter", 1)
            super().options_set("tol_stat", 0.0)
            super().options_set("force_full_step", True)
            try:
                status = super().solve()
            finally:
                for name, value in self._user_options.items():
                    super().options_set(name, value)

        # with max_iter = 1, MAXITER (2) means that the MIQP step was taken
        self._status = status if status != 2 else 0

        return self.status

    def _fix_binary_inputs(self, active_horizon: int) -> List[Tuple[int, str, np.ndarray]]:
        """
        Fix every binary input to its value in the current u trajectory by setting lbu = ubu at the stages 0, ..., active_horizon - 1.
        Raise a ValueError, without changing any bounds, if the trajectory violates the binary constraints, i.e. a binary input is not at its lower or upper bound.

        :return: the changed bounds [(stage, field, original value)], to be restored with _restore_input_bounds.
        """
        binary_inputs = self._dwell.binary_inputs
        if binary_inputs.size == 0:
            return []
        pos = self._binary_bound_pos

        # check the whole trajectory first, such that no bounds are changed if it is infeasible
        original, fixed = [], []
        us = super().get_flat("u").reshape(self.N_horizon_original, -1)  # the transition stage has no inputs
        for stage in range(active_horizon):
            u_bin = us[stage, binary_inputs]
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
            for name, bound in (("lbu", lbu), ("ubu", ubu)):
                if np.any(bound[pos] != value):
                    bound_fixed = bound.copy()
                    bound_fixed[pos] = value
                    original.append((stage, name, bound))
                    fixed.append((stage, name, bound_fixed))

        for stage, name, bound in fixed:
            self.constraints_set(stage, name, bound)
        return original

    def _restore_input_bounds(self, original: List[Tuple[int, str, np.ndarray]]) -> None:
        for stage, name, bound in original:
            self.constraints_set(stage, name, bound)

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

    def _solve_from_x0(self, solve: Callable[[], int], x0_bar, full_iterate: bool, u_history,
                       fail_on_nonzero_status: bool, print_stats_on_failure: bool) -> np.ndarray:
        """Set the initial state, call ``solve``, check the status and return u0."""
        if not self._dwell.has_x0:
            raise ValueError("solve_for_x0 requires an initial state constraint set via ocp.constraints.x0.")
        x0_bar = self._full_state(0, x0_bar, full_iterate, u_history)
        self.set(0, "lbx", x0_bar)
        self.set(0, "ubx", x0_bar)
        self._check_status(solve(), fail_on_nonzero_status, print_stats_on_failure)
        return self.get(0, "u")

    def solve_for_x0(self, x0_bar, fail_on_nonzero_status=True,
                     print_stats_on_failure=True, full_iterate: bool = False,
                     N_horizon_binary: Optional[int] = None,
                     u_history: Optional[np.ndarray] = None) -> np.ndarray:
        """Solve from x0_bar and return u0. ``u_history`` (newest first) overrides the stored control history."""
        return self._solve_from_x0(lambda: self.solve(N_horizon_binary), x0_bar, full_iterate, u_history,
                                   fail_on_nonzero_status, print_stats_on_failure)

    def solve_for_x0_relaxed(self, x0_bar, fail_on_nonzero_status=True,
                             print_stats_on_failure=True, full_iterate: bool = False,
                             u_history: Optional[np.ndarray] = None) -> np.ndarray:
        """Solve the relaxed problem from x0_bar and return u0."""
        return self._solve_from_x0(self.solve_relaxed, x0_bar, full_iterate, u_history,
                                   fail_on_nonzero_status, print_stats_on_failure)

    def solve_for_x0_fixed_binaries(self, x0_bar, fail_on_nonzero_status=True,
                                    print_stats_on_failure=True, full_iterate: bool = False,
                                    u_history: Optional[np.ndarray] = None,
                                    N_horizon_binary: Optional[int] = None) -> np.ndarray:
        """Solve from x0_bar with the binary inputs fixed to their values in the current u trajectory and return u0.
        See ``solve_fixed_binaries``."""
        return self._solve_from_x0(lambda: self.solve_fixed_binaries(N_horizon_binary), x0_bar, full_iterate, u_history,
                                   fail_on_nonzero_status, print_stats_on_failure)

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
        iterate = super().get_flat_iterate()
        if full_iterate:
            iterate.x = self.get_flat("x", full_iterate=True)
        return iterate

    def get_iterate(self, iteration: int = -1, full_iterate: bool = False) -> AcadosOcpIterate:
        iterate = super().get_iterate(iteration)
        # the base class returns original states for the final iterate (via self.get), augmented ones for stored iterates
        is_final_iterate = iteration in (-1, self.get_stats("nlp_iter"))
        if is_final_iterate and full_iterate:
            iterate.x = [self.get(stage, "x", full_iterate=True) for stage in range(self.N + 1)]
        elif not is_final_iterate and not full_iterate:
            iterate.x = [x[self.n_history_at(stage):] for stage, x in enumerate(iterate.x)]
        return iterate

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
