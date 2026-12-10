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
from typing import Dict, Mapping, Optional, Union

import numpy as np

from .acados_ocp import AcadosOcp
from .acados_ocp_iterate import AcadosOcpFlattenedIterate, AcadosOcpIterate, AcadosOcpIterates
from .acados_ocp_solver import AcadosOcpSolver
from .utils import ACADOS_INFTY, make_object_json_dumpable, status_to_str


# ----------------------------------------------------------------------------------------------------------------------
# Dwell-time specification
# ----------------------------------------------------------------------------------------------------------------------
def _check_duration(name: str, value, minimum: int, allow_none: bool) -> Optional[int]:
    if value is None and allow_none:
        return None
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise TypeError(f"{name} must be an integer{' or None' if allow_none else ''}, got {value!r}.")
    if value < minimum:
        raise ValueError(f"{name} must be >= {minimum}{' or None' if allow_none else ''}, got {value}.")
    return int(value)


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
        for name, minimum, allow_none in [("min_uptime", 0, False), ("min_downtime", 0, False),
                                          ("max_uptime", 1, True), ("max_downtime", 1, True)]:
            object.__setattr__(self, name, _check_duration(name, getattr(self, name), minimum, allow_none))

    @property
    def history_length(self) -> int:
        """Number of past samples of the input that the constraints need."""
        return max(self.min_uptime if self.min_uptime > 1 else 0,
                   self.min_downtime if self.min_downtime > 1 else 0,
                   self.max_uptime or 0,
                   self.max_downtime or 0)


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

    @property
    def n_history(self) -> int:
        return self.N_u_history * len(self.history_inputs)


def _pad_history_columns(matrix, n_history: int, nx_original: int, name: str) -> np.ndarray:
    """Prepend n_history zero columns to a matrix that acts on the original state."""
    matrix = np.asarray(matrix)
    if matrix.ndim != 2 or matrix.shape[1] != nx_original:
        raise ValueError(
            f"{name} must have {nx_original} columns (the original state) when passed to "
            f"AcadosMixedIntegerOcpSolver, got shape {matrix.shape}."
        )
    return np.hstack((np.zeros((matrix.shape[0], n_history)), matrix))


def _shift_state_indices(idx, n_history: int) -> np.ndarray:
    """Shift indices into the original state by the length of the history that precedes it."""
    idx = np.asarray(idx)
    return idx if idx.size == 0 else idx + n_history


def _lift_to_augmented_state(ocp: AcadosOcp, x0_augmented: Optional[np.ndarray], nx_original: int, n_history: int) -> None:
    """
    Map state-dependent numerical OCP data from the original to the augmented state
    x_aug = [u_{k-1}[history_inputs], ..., u_{k-N}[history_inputs], x_k]:
    x0, idxbx_0, idxbx, idxbx_e, idxbinx, C, C_e, Vx_0, Vx, Vx_e.
    """
    constraints, cost = ocp.constraints, ocp.cost

    # initial state: x0 sets lbx_0, ubx_0, idxbx_0, idxbxe_0 consistently
    if x0_augmented is not None:
        constraints.x0 = x0_augmented
    else:
        constraints.idxbx_0 = _shift_state_indices(constraints.idxbx_0, n_history)

    # state bounds and binary states (indices refer to the state vector)
    constraints.idxbx = _shift_state_indices(constraints.idxbx, n_history)
    constraints.idxbx_e = _shift_state_indices(constraints.idxbx_e, n_history)
    constraints.idxbinx = _shift_state_indices(constraints.idxbinx, n_history)

    # linear constraints lg <= C x + D u <= ug (D, lg, ug are unaffected) and
    # LINEAR_LS cost y = Vx x + Vu u + Vz z; only non-empty data is touched
    for owner, name in [(constraints, "C"), (constraints, "C_e"), (cost, "Vx_0"), (cost, "Vx"), (cost, "Vx_e")]:
        value = getattr(owner, name)
        if value is None or np.asarray(value).size == 0:
            continue
        setattr(owner, name, _pad_history_columns(value, n_history, nx_original, f"{type(owner).__name__}.{name}"))


def reformulate_ocp_with_dwell_times(ocp: AcadosOcp,
                                     dwell_times: Optional[Mapping[int, Union[DwellTime, dict]]] = None,
                                     default: Optional[DwellTime] = None) -> DwellTimeReformulation:
    """
    Add dwell-time constraints for binary inputs to ``ocp`` (modified in place; call only once per OCP).

    The binary inputs are ``ocp.constraints.idxbinu``. Each of them gets the dwell time given in ``dwell_times``
    (dict: index in u -> DwellTime or dict of DwellTime arguments), or ``default`` if it is not listed.
    Only binary inputs that need past values get history states; continuous inputs never do.
    The history has the length of the longest requirement among the inputs.
    """
    constraints = ocp.constraints
    opts = ocp.solver_options
    nx_original = ocp.model.x.shape[0]
    nu = ocp.model.u.shape[0]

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

    history_inputs = np.array(sorted(i for i, s in specs.items() if s.history_length > 0), dtype=int)
    N_u_history = max((specs[int(i)].history_length for i in history_inputs), default=0)
    info = DwellTimeReformulation(nx_original=nx_original, binary_inputs=binary_inputs, dwell_times=specs,
                                  history_inputs=history_inputs, N_u_history=N_u_history,
                                  has_x0=constraints.has_x0)
    if history_inputs.size == 0:
        return info  # nothing to do

    # --- checks
    if opts.qp_solver != "PARTIAL_CONDENSING_DAQP":
        raise ValueError("Binary inputs require solver_options.qp_solver = 'PARTIAL_CONDENSING_DAQP'.")
    if not opts.N_horizon:
        raise ValueError("Dwell-time constraints require N_horizon > 0.")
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
    ocp._make_consistent_discretization()  # sets time_steps; honours shooting_nodes if those were given

    # --- initial state: original size is padded with a zero history (all history inputs off)
    n_history = info.n_history
    x0_augmented = None
    if constraints.has_x0:
        x0 = np.asarray(constraints.x0, dtype=float).reshape(-1)
        if x0.size == nx_original + n_history:
            x0_augmented = x0
        elif x0.size == nx_original:
            x0_augmented = np.concatenate((np.zeros(n_history), x0))
            if any(specs[int(i)].max_downtime is not None for i in history_inputs):
                warnings.warn(
                    "ocp.constraints.x0 has the original size, so the control history is initialized as 'off'. "
                    "With max_downtime this forces the input on at the first stages. Pass the history in x0 "
                    "or in solve_for_x0(..., u_history=...) to avoid this.", UserWarning, stacklevel=3)
        else:
            raise ValueError(
                f"ocp.constraints.x0 must have length {nx_original} (original state, zero control history is assumed) "
                f"or {nx_original + n_history} (including the {n_history} control-history states), got {x0.size}."
            )

    # --- augment the state with the history of the selected inputs only
    # reformulate_with_history does not remap numerical data and warns about it; this is done below.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="reformulate_with_history does not", category=UserWarning)
        _, u_blocks = ocp.reformulate_with_history(N_u_history=N_u_history, idxu=history_inputs)

    # must happen before the dwell-time rows are appended to C and D
    _lift_to_augmented_state(ocp, x0_augmented, nx_original, n_history)

    # --- one set of rows per binary input; u_blocks[j][m] = u_{k-1-j}[history_inputs[m]]
    all_idx, all_lg, all_ug = [], [], []
    for m, i in enumerate(history_inputs):
        spec = specs[int(i)]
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
    """OCP solver with binary inputs and individual dwell-time constraints per binary input.

    The OCP is formulated on the *original* model. Binary inputs are declared as usual, via
    ``constraints.idxbinu`` (bounds [0, 1] in ``idxbu``, ``lbu``, ``ubu``), and the solver needs
    ``qp_solver = 'PARTIAL_CONDENSING_DAQP'``. Dwell times are given per binary input::

        solver = AcadosMixedIntegerOcpSolver(ocp, dwell_times={
            1: DwellTime(min_uptime=3, min_downtime=2),
            2: DwellTime(max_uptime=5),
        })

    Durations are multiples of ``time_steps[0]``. Binary inputs that are not listed get the defaults given by the
    keyword arguments ``min_uptime``, ``min_downtime``, ``max_uptime``, ``max_downtime`` (default: none).

    The constructor augments the state with the history of those binary inputs that have dwell-time
    requirements (and only those, never continuous inputs), see ``AcadosOcp.reformulate_with_history``::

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
    ``u_{k-1-i}[history_inputs]``; see ``update_u_history`` for closed-loop use.
    """

    def __init__(self, ocp: AcadosOcp,
                 dwell_times: Optional[Mapping[int, Union[DwellTime, dict]]] = None,
                 *,
                 min_uptime: int = 0,
                 min_downtime: int = 0,
                 max_uptime: Optional[int] = None,
                 max_downtime: Optional[int] = None,
                 verbose: bool = False,
                 **solver_kwargs):
        default = DwellTime(min_uptime=min_uptime, min_downtime=min_downtime,
                            max_uptime=max_uptime, max_downtime=max_downtime)
        self._dwell = reformulate_ocp_with_dwell_times(ocp, dwell_times, default)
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


    def reset(self, *args, **kwargs):
        """Reset the solver. A reset may restore the original constraint bounds, so the dwell bounds are set again."""
        self._dwell_applied_horizon = None
        return super().reset(*args, **kwargs)


    def solve(self, N_horizon_binary: Optional[int] = None) -> int:
        """Solve an MI-QP arising from linearization at the current initial guess.

        :param N_horizon_binary: binary constraints and dwell-time constraints are enforced at the stages
            0, ..., N_horizon_binary - 1 only (later stages are relaxed). None or -1: all stages.
        """
        binary_horizon = -1 if N_horizon_binary is None else int(N_horizon_binary)
        if binary_horizon < -1:
            raise ValueError("N_horizon_binary must be -1 or non-negative.")
        active_horizon = self.N if binary_horizon == -1 else min(binary_horizon, self.N)
        self.options_set("qp_binary_horizon", binary_horizon)
        self._set_dwell_time_constraints(active_horizon)
        return super().solve()

    def solve_relaxed(self) -> int:
        """Solve the relaxed QP with binary and dwell-time constraints disabled."""
        self.options_set("qp_binary_horizon", 0)
        self._set_dwell_time_constraints(active_horizon=0)
        return super().solve()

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