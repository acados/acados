#
# Copyright (c) The acados authors.
#
# This file is part of acados.
#
# Licensed under the 2-Clause BSD License.

from dataclasses import dataclass, field, fields, is_dataclass, InitVar
from typing import Any, Dict, List
import warnings

NONSUPPORTED_MOCP_INPUTS = ('y_ref', 'lg', 'ug', 'cost_W_0', 'cost_W', 'cost_W_e')
DEFAULT_OFF_MOCP_INPUTS = ('lbx', 'ubx', 'lbx_e', 'ubx_e', 'lh', 'uh', 'y_ref_0', 'y_ref_e')


@dataclass
class AcadosSimSimulinkInputs:
    """Toggle input ports on the acados Simulink simulation block.

    Every field must be 0 or 1. ``x``, ``u`` and ``p`` are enabled by default.

    Attributes:
        x: Initial state input. Shape: ``nx``.
        u: Control input. Shape: ``nu`` when ``nu > 0``.
        p: Parameter input. Shape: ``np`` when ``np > 0``.
        xdot: Initial guess for xdot, only IRK. Shape: ``nx``. IRK only.
        z: Initial guess for algebraic state, only IRK. Shape: ``nz``. IRK only.
        seed_adj: Adjoint sensitivity seed. Shape: ``nx``.
        T: Simulation interval length. Shape: 1. Not supported for GNSF.
        t0: Simulation start time, only relevant for time dependent models. Shape: 1.
    """
    x: int = 1
    u: int = 1
    p: int = 1
    xdot: int = 0
    z: int = 0
    seed_adj: int = 0
    T: int = 0
    t0: int = 0

    def to_dict(self) -> Dict[str, int]:
        return {f.name: getattr(self, f.name) for f in fields(self)}

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "AcadosSimSimulinkInputs":
        return cls(**{key: value for key, value in data.items() if key in cls.__dataclass_fields__})


@dataclass
class AcadosSimSimulinkOutputs:
    """Toggle output ports on the acados Simulink simulation block.

    Every field must be 0 or 1. Only ``x`` is enabled by default.

    Attributes:
        x: Simulated state at the end of the interval. Shape: ``nx``.
        z: Algebraic state at the start of the interval. Shape: ``nz``.
        S_forw: Forward sensitivities with respect to state and control.
            Shape: ``nx * (nx + nu)`` values, flattened in column-major order.
        S_adj: Adjoint sensitivities with respect to state and control.
            Shape: ``nx + nu``.
        time_tot: Total computation time for last solver call. Shape: 1.
    """
    x: int = 1
    z: int = 0
    S_forw: int = 0
    S_adj: int = 0
    time_tot: int = 0

    def to_dict(self) -> Dict[str, int]:
        return {f.name: getattr(self, f.name) for f in fields(self)}

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "AcadosSimSimulinkOutputs":
        return cls(**{key: value for key, value in data.items() if key in cls.__dataclass_fields__})


@dataclass
class AcadosSimSimulinkOptions:
    """Options for the acados Simulink simulation S-function.

    Attributes:
        inputs: ``AcadosSimSimulinkInputs`` flags controlling generated input ports.
        outputs: ``AcadosSimSimulinkOutputs`` flags controlling generated output ports.
    """
    inputs: AcadosSimSimulinkInputs = field(default_factory=AcadosSimSimulinkInputs)
    outputs: AcadosSimSimulinkOutputs = field(default_factory=AcadosSimSimulinkOutputs)

    def to_dict(self) -> Dict[str, Any]:
        return {
            'inputs': self.inputs.to_dict(),
            'outputs': self.outputs.to_dict(),
        }

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "AcadosSimSimulinkOptions":
        return cls(
            inputs=AcadosSimSimulinkInputs.from_dict(data.get('inputs', {})),
            outputs=AcadosSimSimulinkOutputs.from_dict(data.get('outputs', {})),
        )

    def make_consistent(self, solver_options) -> None:
        for group_name, group in (('inputs', self.inputs), ('outputs', self.outputs)):
            for f in fields(group):
                value = getattr(group, f.name)
                if value not in (0, 1):
                    raise ValueError(
                        f"AcadosSimSimulinkOptions.{group_name}.{f.name} must be 0 or 1, got {value}"
                    )

        if (self.inputs.xdot or self.inputs.z) and solver_options.integrator_type != 'IRK':
            raise ValueError("Simulink inputs 'xdot' and 'z' are only supported for IRK.")

        if self.inputs.T and solver_options.integrator_type == 'GNSF':
            raise ValueError("Simulink input 'T' is not supported for GNSF.")

        if self.outputs.z and not solver_options.output_z:
            warnings.warn("Simulink output 'z' requires solver_options.output_z=True, turning it off.")
            self.outputs.z = 0

        if self.outputs.S_forw and not solver_options.sens_forw:
            warnings.warn("Simulink output 'S_forw' requires solver_options.sens_forw=True, turning it off.")
            self.outputs.S_forw = 0

        if self.outputs.S_adj and not solver_options.sens_adj:
            warnings.warn("Simulink output 'S_adj' requires solver_options.sens_adj=True, turning it off.")
            self.outputs.S_adj = 0

@dataclass
class AcadosOcpSimulinkInputs:
    """
    Class to toggle which optional input ports are generated on the acados Simulink S-function block.
    All fields must be set to `0` or `1`: a value of `1` enables the corresponding input port, a value of `0` disables it.

    This is the Python equivalent of the MATLAB class ``AcadosOcpSimulinkInputs``.

    Attributes:
        lbx_0: Lower bound on x for stage 0.
            Shape: `nbx_0`. MOCP support: Yes.
        ubx_0: Upper bound on x for stage 0.
            Shape: `nbx_0`. MOCP support: Yes.
        parameter_traj: Parameters - concatenated for all stages 0 to N.
            Shape: `sum(np_i), i=0,..., N`. MOCP support: Yes.
        p_global: Global parameters - first value indicates if update should be performed (0 = no update), followed by new numerical values of `p_global`.
            Shape: `1 + np_global`. MOCP support: Yes.
        y_ref_0: Reference `y_ref` at stage 0.
            Shape: `ny_0`. MOCP support: Yes.
        y_ref: `y_ref` concatenated for stages 1 to N-1.
            Shape: `(N-1) * ny`. MOCP support: No.
        y_ref_e: Reference `y_ref` at stage N.
            Shape: `ny_e`. MOCP support: Yes.
        lbx: Lower bound x values concatenated for stages 1 to N-1.
            Shape: `sum(nbx_i), for i = 1,..., N-1`. MOCP support: Yes.
        ubx: Upper bound x values concatenated for stages 1 to N-1.
            Shape: `sum(nbx_i), for i = 1,..., N-1`. MOCP support: Yes.
        lbx_e: Lower bound x at shooting node N.
            Shape: `nbx_e`. MOCP support: Yes.
        ubx_e: Upper bound x at shooting node N.
            Shape: `nbx_e`. MOCP support: Yes.
        lbu: Lower bound u values concatenated for stages 0 to N-1.
            Shape: `sum(nbu_i), for i = 0,..., N-1`. MOCP support: Yes.
        ubu: Upper bound u values concatenated for stages 0 to N-1.
            Shape: `sum(nbu_i), for i = 0,..., N-1`. MOCP support: Yes.
        lg: Lower bound g values concatenated for stages 0 to N-1.
            Shape: `sum(ng_i), for i = 0,..., N-1`. MOCP support: No.
        ug: Upper bound g values concatenated for stages 0 to N-1.
            Shape: `sum(ng_i), for i = 0,..., N-1`. MOCP support: No.
        lh: Lower bound h values concatenated for stages 1 to N-1.
            Shape: `sum(nh_i), for i = 1,..., N-1`. MOCP support: Yes.
        uh: Upper bound h values concatenated for stages 1 to N-1.
            Shape: `sum(nh_i), for i = 1,..., N-1`. MOCP support: Yes.
        lh_0: Lower bound h at stage 0.
            Shape: `nh_0`. MOCP support: Yes.
        uh_0: Upper bound h at stage 0.
            Shape: `nh_0`. MOCP support: Yes.
        lh_e: Lower bound h at stage N.
            Shape: `nh_e`. MOCP support: Yes.
        uh_e: Upper bound h at stage N.
            Shape: `nh_e`. MOCP support: Yes.
        cost_W_0: Cost matrix `W_0` in column-major format.
            Shape: `ny_0 * ny_0`. MOCP support: No.
        cost_W: Cost matrix `W` in column-major format.
            Shape: `ny * ny`. MOCP support: No.
        cost_W_e: Cost matrix `W_e` in column-major format.
            Shape: `ny_e * ny_e`. MOCP support: No.
        cost_zl: Cost `zl` for all nodes 0 to N.
            Shape: `sum(ns_i) for i = 0,..., N`. MOCP support: Yes.
        cost_zu: Cost `zu` for all nodes 0 to N.
            Shape: `sum(ns_i) for i = 0,..., N`. MOCP support: Yes.
        cost_Zl: Cost `Zl` for all nodes 0 to N.
            Shape: `sum(ns_i) for i = 0,..., N`. MOCP support: Yes.
        cost_Zu: Cost `Zu` for all nodes 0 to N.
            Shape: `sum(ns_i) for i = 0,..., N`. MOCP support: Yes.
        reset_solver: Determines if the solver's iterate is set to all zeros before other initializations.
            Shape: `1`. MOCP support: Yes.
        reset_flags: Additional flags for the solver reset, `[reset_qp_solver, reset_numerical_values, reset_solver_options, reset_x_to_x0_bar]`.
            Shape: `4`. MOCP support: Yes.
        ignore_inits: Determines if initialization (`x_init`, `u_init`, `pi_init`, `slacks_init`) is set (0) or ignored (1).
            Shape: `1`. MOCP support: Yes.
        x_init: Initialization of x for all stages.
            Shape: `sum(nx_i), i=0,..., N`. MOCP support: Yes.
        u_init: Initialization of u for stages 0 to N-1.
            Shape: `sum(nu_i), i=0,..., N-1`. MOCP support: Yes.
        pi_init: Initialization of pi for stages 0 to N-1.
            Shape: `sum(npi_i), i=0,..., N-1`. MOCP support: Yes.
        slacks_init: Initialization of slack values for all stages (0 to N).
            Shape: `2 * ns_total`. MOCP support: Yes.
        rti_phase: Real-time iteration phase.
            Shape: `1`. MOCP support: Yes.
        levenberg_marquardt: Factor for LM regularization.
            Shape: `1`. MOCP support: Yes.
        zoRO_payload: vector forwarded to custom_update_function. Only supported for zoRO. Shape depends on zoRO configuration.
    """
    lbx_0: int = 1
    ubx_0: int = 1
    parameter_traj: int = 1
    p_global: int = 0
    y_ref_0: int = 1
    y_ref: int = 1
    y_ref_e: int = 1
    lbx: int = 1
    ubx: int = 1
    lbx_e: int = 1
    ubx_e: int = 1
    lbu: int = 1
    ubu: int = 1
    lg: int = 1
    ug: int = 1
    lh: int = 1
    uh: int = 1
    lh_0: int = 1
    uh_0: int = 1
    lh_e: int = 1
    uh_e: int = 1
    cost_W_0: int = 0
    cost_W: int = 0
    cost_W_e: int = 0
    cost_zl: int = 0
    cost_zu: int = 0
    cost_Zl: int = 0
    cost_Zu: int = 0
    reset_solver: int = 0
    reset_flags: int = 0
    ignore_inits: int = 0
    x_init: int = 0
    u_init: int = 0
    pi_init: int = 0
    slacks_init: int = 0
    rti_phase: int = 0
    levenberg_marquardt: int = 0
    zoRO_payload: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {f.name: getattr(self, f.name) for f in fields(self)}

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "AcadosOcpSimulinkInputs":
        obj = cls()
        for key, value in data.items():
            if hasattr(obj, key):
                setattr(obj, key, value)
            else:
                warnings.warn(
                    f"Could not assign field {key} in AcadosOcpSimulinkInputs.from_dict()",
                    UserWarning,
                    stacklevel=2,
                )
        return obj


@dataclass
class AcadosOcpSimulinkOutputs:
    """
    Class to toggle which optional output ports are generated on the acados Simulink S-function block.
    All fields must be set to `0` or `1`: a value of `1` enables the corresponding output port, a value of `0` disables it.

    This is the Python equivalent of the MATLAB class ``AcadosOcpSimulinkOutputs``.

    Attributes:
        u0: Control input at node 0.
            Shape: `nu_0`. MOCP support: Yes.
        utraj: Control input concatenated for nodes 0 to N-1.
            Shape: `sum(nu_i), i=0,..., N-1`. MOCP support: Yes.
        xtraj: State concatenated for nodes 0 to N.
            Shape: `sum(nx_i), i=0,..., N`. MOCP support: Yes.
        ztraj: Algebraic states concatenated for nodes 0 to N-1.
            Shape: `sum(nz_i), i=0,..., N-1`. MOCP support: Yes.
        pi_all: Equality Lagrange multipliers concatenated for nodes 0 to N-1.
            Shape: `sum(npi_i), i=0,..., N-1`. MOCP support: Yes.
        slack_values: Slack values concatenated in order [sl_0, su_0, ..., sl_N, su_N].
            Shape: `2 * ns_total`. MOCP support: Yes.
        solver_status: Acados solver status (0 = SUCCESS).
            Shape: `1`. MOCP support: Yes.
        cost_value: Cost function value.
            Shape: `1`. MOCP support: Yes.
        KKT_residual: KKT residual.
            Shape: `1`. MOCP support: Yes.
        KKT_residuals: KKT residuals, size [4] (stat, eq, ineq, comp).
            Shape: `4`. MOCP support: Yes.
        x1: State at node 1.
            Shape: `nx_1`. MOCP support: Yes.
        CPU_time: CPU time.
            Shape: `1`. MOCP support: Yes.
        CPU_time_sim: CPU time for integrator.
            Shape: `1`. MOCP support: Yes.
        CPU_time_qp: CPU time for QP solution.
            Shape: `1`. MOCP support: Yes.
        CPU_time_lin: CPU time for linearization (including integrator).
            Shape: `1`. MOCP support: Yes.
        sqp_iter: NLP solver iterations.
            Shape: `1`. MOCP support: Yes.
        hpipm_lq_sum: Number of HPIPM iterations with LQ factorization.
            Shape: `1`. Only available for SQP with HPIPM.
        hpipm_itref_c_sum: Total number of iterative refinement corrector iterations in HPIPM.
            Shape: `1`. Only available for SQP with HPIPM.
        qp_iter_sum: Sum of QP solver iterations across all SQP iterations.
            Shape: `1`. Only available for SQP.
        parameter_traj: Parameter trajectory.
            Shape: `sum(np_i), i=0,..., N`. MOCP support: Yes.
        zoRO_Pk_matrices: P_k matrices within zoRO, only supported if zoRO custom update is used.
            Shape: `sum(nx_i * nx_i), i=0,...,N`. MOCP support: No.
        zoRO_K_matrices: K matrices within zoRO, only supported if zoRO custom update is used.
            Shape: `sum(nx_i * nu_i), i=0,...,N-1`. MOCP support: No.
    """
    u0: int = 1
    utraj: int = 0
    xtraj: int = 0
    ztraj: int = 0
    pi_all: int = 0
    slack_values: int = 0
    solver_status: int = 1
    cost_value: int = 0
    KKT_residual: int = 1
    KKT_residuals: int = 0
    x1: int = 1
    CPU_time: int = 1
    CPU_time_sim: int = 0
    CPU_time_qp: int = 0
    CPU_time_lin: int = 0
    sqp_iter: int = 1
    hpipm_lq_sum: int = 0
    hpipm_itref_c_sum: int = 0
    qp_iter_sum: int = 0
    parameter_traj: int = 0
    zoRO_Pk_matrices: int = 0
    zoRO_K_matrices: int = 0

    def to_dict(self) -> Dict[str, Any]:
        return {f.name: getattr(self, f.name) for f in fields(self)}

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "AcadosOcpSimulinkOutputs":
        obj = cls()
        for key, value in data.items():
            if hasattr(obj, key):
                setattr(obj, key, value)
            else:
                warnings.warn(
                    f"Could not assign field {key} in AcadosOcpSimulinkOutputs.from_dict()",
                    UserWarning,
                    stacklevel=2,
                )
        return obj


@dataclass
class AcadosOcpSimulinkOptions:
    """
    Class containing the options that configure the acados Simulink block,
    i.e. which inputs/outputs are exposed as ports, as well as block-level
    settings such as the sampling time.

    **Solver options as tunable block parameters**

    In addition to the input ports, the generated OCP solver S-function accepts a set of solver options
    as tunable S-function parameters.
    These can be changed without recompiling the S-function, also while a simulation is running.
    The option names are the ones used in :py:meth:`acados_template.acados_ocp_solver.AcadosOcpSolver.options_set`.
    A value of ``NaN`` keeps the value used for code generation.

    If ``generate_simulink_block`` is ``1``, the generated block ``<name>_ocp_solver_simulink_block.slx``
    has one mask parameter per option in the dialog group "Solver options", all initialized to ``NaN``.
    The options can then be set in the block dialog or via ``set_param``, e.g.

    .. code-block:: matlab

        make_sfun;  % also prints the list of solver options supported by the block
        model = '<name>_ocp_solver_simulink_block';
        load_system(model);
        block = [model '/<name>_ocp_solver'];
        set_param(block, 'nlp_solver_max_iter', '10');
        set_param(block, 'tol_stat', '1e-4');
        sim(model);
        set_param(block, 'tol_stat', 'NaN');  % back to the value from code generation

    When the S-function is used in a custom block, the "S-function parameters" field must either be empty
    (all options keep their values from code generation),
    or contain exactly one real scalar per supported option, in the order printed by ``make_sfun``.

    The supported options are a subset of the ones in :py:meth:`acados_template.acados_ocp_solver.AcadosOcpSolver.options_set`.
    Which ones are available depends on the solver options used for code generation, e.g. the NLP and QP solver type.
    Options that are set via an input port, e.g. ``rti_phase`` or ``levenberg_marquardt``, are not available as block parameters.
    ``make_sfun`` prints the supported options in the order expected by the S-function.
    """
    problem_class: InitVar[str] = 'OCP'
    outputs: AcadosOcpSimulinkOutputs = field(default_factory=AcadosOcpSimulinkOutputs)
    inputs: AcadosOcpSimulinkInputs = field(default_factory=AcadosOcpSimulinkInputs)
    samplingtime: str = 't0'
    show_port_info: int = 1
    zoro_iterations: int = 1
    generate_simulink_block: int = 1
    customizable_inputs: Dict[str, Any] = field(default_factory=dict)
    customizable_input_names: List[str] = field(default_factory=list)

    def __post_init__(self, problem_class: str):
        if problem_class not in ('OCP', 'MOCP'):
            raise ValueError(f"problem_class must be 'OCP' or 'MOCP', got '{problem_class}'")

        if problem_class == 'MOCP':
            for input_name in NONSUPPORTED_MOCP_INPUTS + DEFAULT_OFF_MOCP_INPUTS:
                setattr(self.inputs, input_name, 0)

    def _add_customizable_input(self, input_name: str, input_spec: Dict[str, Any]) -> None:
        """Register an additional customizable (e.g. sparse parameter) input port."""
        if input_name not in self.customizable_inputs:
            self.customizable_input_names.append(input_name)
        self.customizable_inputs[input_name] = input_spec

    def to_dict(self) -> Dict[str, Any]:
        d: Dict[str, Any] = {}
        for f in fields(self):
            value = getattr(self, f.name)
            if is_dataclass(value):
                d[f.name] = value.to_dict()
            else:
                d[f.name] = value

        if not d.get('customizable_inputs'):
            d.pop('customizable_inputs', None)
            d.pop('customizable_input_names', None)
        else:
            # Preserve the stable alphabetical port order used by the
            # former Tera map iteration and existing Simulink models.
            d['customizable_input_names'] = sorted(d['customizable_inputs'])

        return d

    def make_consistent(self, solver_options, problem_class: str) -> None:
        if (self.outputs.hpipm_lq_sum or self.outputs.hpipm_itref_c_sum) and (
            solver_options.nlp_solver_type != 'SQP' or 'HPIPM' not in solver_options.qp_solver
        ):
            raise ValueError("Simulink HPIPM statistics outputs are only supported for SQP with HPIPM.")

        if self.outputs.qp_iter_sum and solver_options.nlp_solver_type != 'SQP':
            raise ValueError("Simulink output 'qp_iter_sum' is only supported for SQP.")

        if self.inputs.rti_phase and solver_options.nlp_solver_type != 'SQP_RTI':
            raise Exception('rti_phase is only supported for SQP_RTI')

        if self.outputs.KKT_residuals and solver_options.nlp_solver_type == 'SQP_RTI':
            warnings.warn(
                "KKT_residuals now computes the residuals of the output iterate in SQP_RTI, "
                "this leads to increased computation time, turn off this port if it is not needed. "
                "See https://github.com/acados/acados/pull/1346."
            )

        if problem_class == 'MOCP':
            for input_name in NONSUPPORTED_MOCP_INPUTS:
                if getattr(self.inputs, input_name):
                    warnings.warn(
                        f"Simulink input {input_name} is not supported for MOCP, turning it off."
                    )
                    setattr(self.inputs, input_name, 0)

        # validate that all inputs/outputs are 0 or 1
        for group_name, group in (('inputs', self.inputs), ('outputs', self.outputs)):
            for f in fields(group):
                value = getattr(group, f.name)
                if value not in (0, 1):
                    raise ValueError(
                        f"AcadosOcpSimulinkOptions.{group_name}.{f.name} must be 0 or 1, got {value}"
                    )

    def add_sparse_param_port(self, idx_p, port_name: str, stage_idx_0: int, stage_idx_e: int) -> None:
        """
        Allows one to specify information for an input port of the simulink block corresponding
        to an acados OCP solver.

        :param idx_p: 0-based list/array of parameter indices to be updated by the port.
        :param port_name: used to identify the port and print information.
        :param stage_idx_0: first stage for which the parameters should be updated by the port.
        :param stage_idx_e: last stage for which the parameters should be updated by the port.
        """
        if stage_idx_0 > stage_idx_e:
            raise ValueError("stage_idx_0 > stage_idx_e")

        input_name = f'sparse_parameter_{port_name}'

        input_spec = {
            'parameter_indices': list(idx_p),
            'stage_idx_0': stage_idx_0,
            'stage_idx_e': stage_idx_e,
        }

        self._add_customizable_input(input_name, input_spec)

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "AcadosOcpSimulinkOptions":
        obj = cls()
        for key, value in data.items():
            if key == 'outputs':
                obj.outputs = AcadosOcpSimulinkOutputs.from_dict(value)
            elif key == 'inputs':
                obj.inputs = AcadosOcpSimulinkInputs.from_dict(value)
            elif hasattr(obj, key):
                setattr(obj, key, value)
            else:
                warnings.warn(
                    f"Could not assign field {key} in AcadosOcpSimulinkOptions.from_dict()",
                    UserWarning,
                    stacklevel=2,
                )

        if obj.customizable_inputs is None:
            obj.customizable_inputs = {}
        if obj.customizable_input_names is None:
            obj.customizable_input_names = []
        if obj.customizable_inputs and not obj.customizable_input_names:
            obj.customizable_input_names = sorted(obj.customizable_inputs)

        return obj
