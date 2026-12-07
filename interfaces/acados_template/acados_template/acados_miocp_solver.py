#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.


import json
import os
import warnings
from datetime import datetime
from typing import Optional, Union

import numpy as np

from .acados_ocp import AcadosOcp
from .acados_ocp_iterate import AcadosOcpFlattenedIterate, AcadosOcpIterate, AcadosOcpIterates
from .acados_ocp_solver import AcadosOcpSolver
from .utils import ACADOS_INFTY, make_object_json_dumpable, status_to_str


class MiOcpSolver(AcadosOcpSolver):
    """OCP solver with dwell-time constraints and binary controls.

    State accessors expose only the original state by default. Pass
    ``full_iterate=True`` to access the augmented history states as well.
    """

    def __init__(self, ocp: AcadosOcp,
                 min_downtime: int = 0,
                 min_uptime: int = 0,
                 max_downtime: Optional[int] = None,
                 max_uptime: Optional[int] = None):
        nx_original = ocp.model.x.shape[0]
        nu = ocp.model.u.shape[0]
        N_u_history = max(
            min_uptime if min_uptime > 1 else 0,
            min_downtime if min_downtime > 1 else 0,
            max_uptime or 0,
            max_downtime or 0,
        )
        self.N_u_history = N_u_history
        self._nx_original = nx_original
        self._n_history = N_u_history * nu
        initial_x0 = None
        if ocp.constraints.has_x0:
            initial_x0 = np.asarray(ocp.constraints.x0).copy()
            expected_nx0 = nx_original + self._n_history
            if initial_x0.size != expected_nx0:
                raise ValueError(
                    f"ocp.constraints.x0 must include the {self._n_history} control-history "
                    f"states (expected length {expected_nx0}, got {initial_x0.size})."
                )
            ocp.constraints.x0 = np.array([])

        try:
            _, u_history = ocp.reformulate_with_history(N_u_history=N_u_history)
        finally:
            if initial_x0 is not None:
                ocp.constraints.x0 = initial_x0

        self.idx_dwell_time_constraints = np.asarray(
            ocp.formulate_up_down_time_constraints(
                ocp.model.u,
                u_history,
                min_uptime=min_uptime,
                min_downtime=min_downtime,
                max_uptime=max_uptime,
                max_downtime=max_downtime,
            ),
            dtype=int,
        )
        self._dwell_lg = np.asarray(ocp.constraints.lg[self.idx_dwell_time_constraints]).copy()
        self._dwell_ug = np.asarray(ocp.constraints.ug[self.idx_dwell_time_constraints]).copy()
        super().__init__(ocp, verbose=False)

    def _full_state(self, stage: int, value: np.ndarray, full_iterate: bool) -> np.ndarray:
        value = np.asarray(value).reshape(-1)
        if full_iterate:
            return value
        if value.size != self._nx_original:
            raise ValueError(
                f"Expected an original state of length {self._nx_original}, got {value.size}. "
                "Pass full_iterate=True to set the augmented state."
            )
        augmented = super().get(stage, "x")
        augmented[self._n_history:] = value
        return augmented

    def _set_dwell_time_constraints(self, active_horizon: int) -> None:
        if self.idx_dwell_time_constraints.size == 0:
            return
        for stage in range(self.N):
            lg = self.constraints_get(stage, "lg")
            ug = self.constraints_get(stage, "ug")
            if stage < active_horizon:
                lg[self.idx_dwell_time_constraints] = self._dwell_lg
                ug[self.idx_dwell_time_constraints] = self._dwell_ug
            else:
                lg[self.idx_dwell_time_constraints] = -ACADOS_INFTY
                ug[self.idx_dwell_time_constraints] = ACADOS_INFTY
            self.constraints_set(stage, "lg", lg)
            self.constraints_set(stage, "ug", ug)

    def solve(self, N_horizon_binary: Optional[int] = None) -> int:
        """Solve an MI-QP arising from linearization at the current initial guess."""
        binary_horizon = -1 if N_horizon_binary is None else N_horizon_binary
        if binary_horizon < -1:
            raise ValueError("N_horizon_binary must be -1 or non-negative.")
        active_horizon = self.N if binary_horizon == -1 else binary_horizon
        self.options_set("qp_binary_horizon", binary_horizon)
        self._set_dwell_time_constraints(active_horizon)
        return super().solve()

    def solve_relaxed(self) -> int:
        """Solve the relaxed QP with binary and dwell-time constraints disabled."""
        self.options_set("qp_binary_horizon", 0)
        self._set_dwell_time_constraints(active_horizon=0)
        return super().solve()

    def _check_solve_for_x0_status(self, fail_on_nonzero_status: bool,
                                   print_stats_on_failure: bool) -> None:
        if self.status != 0:
            if print_stats_on_failure:
                self.print_statistics()
            if fail_on_nonzero_status:
                raise RuntimeError(f'AcadosOcpSolver returned status {self.status} ({status_to_str(self.status)})')
            elif print_stats_on_failure:
                warnings.warn(f'AcadosOcpSolver returned status {self.status} ({status_to_str(self.status)})')

    def solve_for_x0(self, x0_bar, fail_on_nonzero_status=True,
                     print_stats_on_failure=True, full_iterate: bool = False,
                     N_horizon_binary: Optional[int] = None):
        x0_bar = self._full_state(0, x0_bar, full_iterate)
        self.set(0, "lbx", x0_bar)
        self.set(0, "ubx", x0_bar)
        self._status = self.solve(N_horizon_binary)
        self._check_solve_for_x0_status(fail_on_nonzero_status, print_stats_on_failure)
        return self.get(0, "u")

    def solve_for_x0_relaxed(self, x0_bar, fail_on_nonzero_status=True,
                             print_stats_on_failure=True, full_iterate: bool = False):
        x0_bar = self._full_state(0, x0_bar, full_iterate)
        self.set(0, "lbx", x0_bar)
        self.set(0, "ubx", x0_bar)
        self._status = self.solve_relaxed()
        self._check_solve_for_x0_status(fail_on_nonzero_status, print_stats_on_failure)
        return self.get(0, "u")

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
        for field in ["x", "u", "z", "sl", "su", "pi", "lam"]:
            trajectory = []
            for stage in range(self.N + 1):
                if stage < self.N or field not in ["u", "pi", "z"]:
                    if get_final_iterate:
                        value = self.get(stage, field, full_iterate=full_iterate)
                    else:
                        value = self._AcadosOcpSolver__ocp_nlp_get_from_iterate(iteration, stage, field)
                        if field == "x" and not full_iterate:
                            value = value[self._n_history:]
                    trajectory.append(value)
            result[field] = trajectory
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
            for field, value in iterate.__dict__.items():
                if field == "x":
                    self.set_flat(field, value, full_iterate=full_iterate)
                else:
                    super().set_flat(field, value)
        elif isinstance(iterate, AcadosOcpIterate):
            for field, trajectory in iterate.__dict__.items():
                for stage, value in enumerate(trajectory):
                    self.set(stage, field, value, full_iterate=full_iterate)
        else:
            raise TypeError(f"Expected AcadosOcpIterate or AcadosOcpFlattenedIterate, got {type(iterate)}.")

    def store_iterate(self, filename: str = "", overwrite: bool = False,
                      verbose: bool = True, full_iterate: bool = False):
        if filename == "":
            filename = f"{self.ocp.name}_iterate.json"
        if not overwrite and os.path.isfile(filename):
            filename = filename[:-5] + datetime.now().strftime('%Y-%m-%d-%H:%M:%S.%f') + '.json'

        solution = {}
        length = len(str(self.N + 1))
        for stage in range(self.N + 1):
            stage_string = f'{stage:0{length}d}'
            for field in ["x", "u", "z", "sl", "su", "pi", "lam"]:
                if stage < self.N or field in ["x", "sl", "su", "lam"]:
                    solution[f"{field}_{stage_string}"] = self.get(
                        stage, field, full_iterate=full_iterate
                    )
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
            field, stage = key.split("_")
            self.set(int(stage), field, np.asarray(value), full_iterate=full_iterate)
