/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#define S_FUNCTION_NAME acados_solver_sfunction_{{ name }}
#define S_FUNCTION_LEVEL 2

#define MDL_START

// acados
// #include "acados/utils/print.h"
#include "acados_c/sim_interface.h"
#include "acados_c/external_function_interface.h"

// example specific
#include "acados_solver_{{ name }}.h"

{%- if not solver_options.custom_update_filename %}
    {%- set custom_update_filename = "" %}
{% else %}
    {%- set custom_update_filename = solver_options.custom_update_filename %}
{%- endif %}

{%- if not solver_options.custom_update_header_filename %}
    {%- set custom_update_header_filename = "" %}
{% else %}
    {%- set custom_update_header_filename = solver_options.custom_update_header_filename %}
{%- endif %}
{%- if custom_update_header_filename != "" %}
#include "{{ custom_update_header_filename }}"
{%- endif %}

#include "simstruc.h"
{#- Solver options exposed as S-function dialog parameters.
    Mirrors AcadosOcpSolver.options_set(), restricted to the options that the
    generated solver accepts at runtime. Entries are "type:name" with type in int, double, bool.
    NOTE: this block is duplicated in acados_solver_sfun.in.c and make_sfun.in.m, keep them in sync! #}
{%- set sfun_opts = ["int:print_level"] %}
{%- if solver_options.nlp_solver_type == "SQP_RTI" %}
  {%- if not simulink_opts.inputs.rti_phase and custom_update_filename == "" %}
    {%- set sfun_opts = sfun_opts | concat(with="int:rti_phase") %}
  {%- endif %}
  {%- set sfun_opts = sfun_opts | concat(with="int:as_rti_level") %}
{%- else %}
  {%- set sfun_opts = sfun_opts | concat(with="int:nlp_solver_max_iter") %}
{%- endif %}
{%- set sfun_opts = sfun_opts | concat(with=["int:globalization_line_search_use_sufficient_descent", "int:globalization_full_step_dual", "int:globalization_use_SOC", "double:globalization_alpha_min", "double:globalization_alpha_reduction", "double:globalization_eps_sufficient_descent"]) %}
{%- if solver_options.globalization == "FIXED_STEP" %}
  {%- set sfun_opts = sfun_opts | concat(with="double:globalization_fixed_step_length") %}
{%- elif solver_options.globalization == "FUNNEL_L1PEN_LINESEARCH" %}
  {%- set sfun_opts = sfun_opts | concat(with=["double:globalization_funnel_init_increase_factor", "double:globalization_funnel_init_upper_bound", "double:globalization_funnel_sufficient_decrease_factor", "double:globalization_funnel_kappa", "double:globalization_funnel_fraction_switching_condition", "double:globalization_funnel_initial_penalty_parameter"]) %}
{%- endif %}
{%- if not simulink_opts.inputs.levenberg_marquardt %}
  {%- set sfun_opts = sfun_opts | concat(with="double:levenberg_marquardt") %}
{%- endif %}
{%- set sfun_opts = sfun_opts | concat(with=["bool:with_adaptive_levenberg_marquardt", "double:adaptive_levenberg_marquardt_lam", "double:adaptive_levenberg_marquardt_mu_min", "double:adaptive_levenberg_marquardt_mu0", "bool:warm_start_first_qp", "bool:warm_start_first_qp_from_nlp", "double:anderson_activation_threshold"]) %}
{#- NLP tolerances are forwarded to the QP solver, so they have to come before the QP tolerances #}
{%- set sfun_opts = sfun_opts | concat(with=["double:tol_stat", "double:tol_eq", "double:tol_ineq", "double:tol_comp", "double:qp_tol_stat", "double:qp_tol_eq", "double:qp_tol_ineq", "double:qp_tol_comp", "int:qp_warm_start", "int:qp_print_level"]) %}
{%- if solver_options.qp_solver is containing("HPIPM") %}
  {%- set sfun_opts = sfun_opts | concat(with=["double:tau_min", "double:qp_tau_min", "double:qp_mu0", "int:qp_t0_init"]) %}
{%- endif %}
{%- if solver_options.qp_solver == "PARTIAL_CONDENSING_DAQP" %}
  {%- set sfun_opts = sfun_opts | concat(with=["int:qp_binary_horizon", "double:qp_rel_subopt", "double:qp_abs_subopt"]) %}
{%- endif %}
{%- set n_sfun_opts = sfun_opts | length %}


#include <math.h>
#include <stdio.h>

/*
 * Solver options as S-function dialog parameters.
 * The block accepts either no parameters (all options keep the values from code generation)
 * or exactly NUM_SOLVER_OPTS_PARAMS real scalar parameters, in the order listed below.
 * A NaN value keeps the current value of the respective option.
 * The parameters are tunable, i.e. they can be changed without recompiling, even during simulation.
 */
#define NUM_SOLVER_OPTS_PARAMS {{ n_sfun_opts }}
{%- for entry in sfun_opts %}
// parameter {{ loop.index }}: {{ entry | split(pat=":") | last }} ({{ entry | split(pat=":") | first }})
{%- endfor %}

static double get_solver_opts_param(SimStruct *S, int i)
{
    return mxGetPr(ssGetSFcnParam(S, i))[0];
}

#if defined(MATLAB_MEX_FILE)
#define MDL_CHECK_PARAMETERS
static void mdlCheckParameters(SimStruct *S)
{
    static char msg[256];
    int n_params = ssGetSFcnParamsCount(S);
    if (n_params == 0)
        return;
    if (n_params != NUM_SOLVER_OPTS_PARAMS)
    {
        snprintf(msg, sizeof(msg), "acados_solver_sfunction_{{ name }}: expected 0 or %d S-function parameters (solver options), got %d.", NUM_SOLVER_OPTS_PARAMS, n_params);
        ssSetErrorStatus(S, msg);
        return;
    }
    for (int i = 0; i < n_params; i++)
    {
        const mxArray *param = ssGetSFcnParam(S, i);
        if (!mxIsDouble(param) || mxIsComplex(param) || mxGetNumberOfElements(param) != 1)
        {
            snprintf(msg, sizeof(msg), "acados_solver_sfunction_{{ name }}: S-function parameter %d (solver option) must be a real double scalar.", i+1);
            ssSetErrorStatus(S, msg);
            return;
        }
    }
    double value;
{%- for entry in sfun_opts %}
  {%- set opt_type = entry | split(pat=":") | first %}
  {%- set opt_name = entry | split(pat=":") | last %}
    // {{ opt_name }}
    value = get_solver_opts_param(S, {{ loop.index0 }});
    if (!isnan(value))
    {
  {%- if opt_type == "bool" %}
        if (value != 0.0 && value != 1.0)
        {
            ssSetErrorStatus(S, "acados_solver_sfunction_{{ name }}: solver option {{ opt_name }} must be 0, 1 or NaN.");
            return;
        }
  {%- elif opt_type == "int" %}
        if (value != floor(value))
        {
            ssSetErrorStatus(S, "acados_solver_sfunction_{{ name }}: solver option {{ opt_name }} must be an integer or NaN.");
            return;
        }
  {%- endif %}
  {%- set check = "" %}
  {%- set check_msg = "" %}
  {%- if opt_name == "print_level" or opt_name == "qp_print_level" %}
    {%- set check = "value < 0" %}{% set check_msg = "must be >= 0" %}
  {%- elif opt_name == "nlp_solver_max_iter" %}
    {%- set check = "value < 0 || value > " ~ solver_options.nlp_solver_max_iter %}
    {%- set check_msg = "must be in [0, " ~ solver_options.nlp_solver_max_iter ~ "], it cannot be increased above the value used for code generation" %}
  {%- elif opt_name == "rti_phase" %}
    {%- if solver_options.as_rti_level == 4 %}
      {%- set check = "value < 0 || value > 2" %}{% set check_msg = "must be 0, 1 or 2" %}
    {%- else %}
      {%- set check = "value < 1 || value > 2" %}{% set check_msg = "must be 1 or 2 for AS-RTI" %}
    {%- endif %}
  {%- elif opt_name == "as_rti_level" %}
    {%- set check = "value < 0 || value > 4" %}{% set check_msg = "must be in [0, 4]" %}
  {%- elif opt_name == "qp_warm_start" %}
    {%- set check = "value < 0 || value > 2" %}{% set check_msg = "must be 0, 1 or 2" %}
  {%- elif opt_name == "qp_binary_horizon" %}
    {%- set check = "value < -1" %}{% set check_msg = "must be >= -1" %}
  {%- elif opt_name == "globalization_fixed_step_length" or opt_name == "globalization_funnel_initial_penalty_parameter" %}
    {%- set check = "value < 0.0 || value > 1.0" %}{% set check_msg = "must be in [0, 1]" %}
  {%- elif opt_name == "globalization_funnel_init_increase_factor" %}
    {%- set check = "value <= 1.0" %}{% set check_msg = "must be > 1" %}
  {%- elif opt_name == "globalization_funnel_init_upper_bound" %}
    {%- set check = "value <= 0.0" %}{% set check_msg = "must be > 0" %}
  {%- elif opt_name == "globalization_funnel_sufficient_decrease_factor" or opt_name == "globalization_funnel_kappa" or opt_name == "globalization_funnel_fraction_switching_condition" %}
    {%- set check = "value <= 0.0 || value >= 1.0" %}{% set check_msg = "must be in (0, 1)" %}
  {%- endif %}
  {%- if check != "" %}
        if ({{ check }})
        {
            ssSetErrorStatus(S, "acados_solver_sfunction_{{ name }}: solver option {{ opt_name }} {{ check_msg }}.");
            return;
        }
  {%- endif %}
    }
{%- endfor %}
}
#endif /* MATLAB_MEX_FILE */


// set all solver options that are given as S-function parameters and not NaN
static void apply_solver_opts_params(SimStruct *S, ocp_nlp_config *nlp_config, void *nlp_opts)
{
    if (ssGetSFcnParamsCount(S) != NUM_SOLVER_OPTS_PARAMS)
        return;

    double value;
    int tmp_int;
    double tmp_double;
    bool tmp_bool;
{%- for entry in sfun_opts %}
  {%- set opt_type = entry | split(pat=":") | first %}
  {%- set opt_name = entry | split(pat=":") | last %}
    value = get_solver_opts_param(S, {{ loop.index0 }});
    if (!isnan(value))
    {
  {%- if opt_type == "int" %}
        tmp_int = (int) value;
        ocp_nlp_solver_opts_set(nlp_config, nlp_opts, "{{ opt_name }}", &tmp_int);
  {%- elif opt_type == "bool" %}
        tmp_bool = (bool) value;
        ocp_nlp_solver_opts_set(nlp_config, nlp_opts, "{{ opt_name }}", &tmp_bool);
  {%- else %}
        tmp_double = value;
        ocp_nlp_solver_opts_set(nlp_config, nlp_opts, "{{ opt_name }}", &tmp_double);
  {%- endif %}
    }
{%- endfor %}
}

{% if simulink_opts.samplingtime == "t0" -%}
#define SAMPLINGTIME {{ solver_options.time_steps[0] }}
{%- elif simulink_opts.samplingtime == "-1" -%}
#define SAMPLINGTIME -1
{%- else -%}
  {{ throw(message = "simulink_opts.samplingtime must be '-1' or 't0', got val") }}
{%- endif %}

{% if problem_class == "OCP" %}
  {% set dims_e = dims %}
  {% set dims_0 = dims %}

  {%- set ns_total = dims.ns_0 + dims.ns_e + (solver_options.N_horizon - 1) * dims.ns %}
  {% set_global nx_total = dims.nx * (solver_options.N_horizon+1) %}
  {% set nbx_total = dims.nbx * (solver_options.N_horizon-1) %}{# Note: without initial and terminal node #}
  {% set nh_total = dims.nh * (solver_options.N_horizon-1) %}{# Note: without initial and terminal node #}
  {% set_global nu_total = dims.nu * (solver_options.N_horizon) %}
  {% set_global nbu_total = dims.nbu * (solver_options.N_horizon) %}
  {% set nz_total = dims.nz * solver_options.N_horizon %}
  {% set np_total = dims.np * (solver_options.N_horizon+1) %}
  {% set npi_total = dims.nx * (solver_options.N_horizon) %}
  {% set np_max = dims.np %}
  {% set nx_max = dims.nx %}
  {% set nu_max = dims.nu %}
  {% set ns_values = [dims.ns_0, dims.ns, dims.ns_e] %}
  {%- set ns_max = ns_values | sort | last %}
{% else %}
  {% set dims_0 = phases_dims | first %}
  {% set cost_0 = cost | first %}
  {% set constraints_0 = constraints | first %}
  {% set model_0 = model | first %}

  {% set cost_e = cost | last %}
  {% set constraints_e = constraints | last %}
  {% set dims_e = phases_dims | last %}
  {% set model_e = model | last %}

  {% set ns_total = dims_0.ns_0 %}
  {% set nx_total = 0 %}
  {% set nbx_total = 0 %}{# Note: without initial and terminal node #}
  {% set nh_total = 0 %}{# Note: without initial and terminal node #}
  {% set nu_total = 0 %}
  {% set nbu_total = 0 %}
  {% set nz_total = 0 %}
  {% set np_total = 0 %}
  {% set npi_total = 0 %}
  {% for jj in range(end=n_phases) %}{# phases loop !#}
    {% set_global ns_total = ns_total + (end_idx[jj] - cost_start_idx[jj]) * phases_dims[jj].ns %}
    {% set_global nx_total = nx_total + (end_idx[jj] - start_idx[jj]) * phases_dims[jj].nx %}
    {% set_global nbx_total = nbx_total + (end_idx[jj] - cost_start_idx[jj]) * phases_dims[jj].nbx %}
    {% set_global nh_total = nh_total + (end_idx[jj] - cost_start_idx[jj]) * phases_dims[jj].nh %}
    {% set_global nu_total = nu_total + (end_idx[jj] - start_idx[jj]) * phases_dims[jj].nu %}
    {% set_global nbu_total = nbu_total + (end_idx[jj] - start_idx[jj]) * phases_dims[jj].nbu %}
    {% set_global nz_total = nz_total + (end_idx[jj] - start_idx[jj]) * phases_dims[jj].nz %}
    {% set_global np_total = np_total + (end_idx[jj] - start_idx[jj]) * phases_dims[jj].np %}
    {% set_global npi_total = npi_total + (end_idx[jj] - start_idx[jj]) * phases_dims[jj].nx_next %}
  {% endfor %}{# phases loop !#}

  {% set_global nx_total = nx_total + dims_e.nx %}
  {% set_global np_total = np_total + dims_e.np %}
  {% set_global ns_total = ns_total + dims_e.ns_e %}

  {%- set nx_values = [] -%}
  {%- for jj in range(end=n_phases) %}
      {%- set_global nx_values = nx_values | concat(with=(phases_dims[jj].nx)) %}
  {%- endfor %}
  {%- set nx_max = nx_values | sort | last %}

  {%- set nu_values = [] -%}
  {%- for jj in range(end=n_phases) %}
      {%- set_global nu_values = nu_values | concat(with=(phases_dims[jj].nu)) %}
  {%- endfor %}
  {%- set nu_max = nu_values | sort | last %}

  {%- set np_values = [] -%}
  {%- for jj in range(end=n_phases) %}
      {%- set_global np_values = np_values | concat(with=(phases_dims[jj].np)) %}
  {%- endfor %}
  {%- set np_max = np_values | sort | last %}

  {%- set ns_values = [] -%}
  {%- for jj in range(end=n_phases) %}
      {%- set_global ns_values = ns_values | concat(with=(phases_dims[jj].ns)) %}
      {%- set_global ns_values = ns_values | concat(with=(phases_dims[jj].ns_0)) %}
      {%- set_global ns_values = ns_values | concat(with=(phases_dims[jj].ns_e)) %}
  {%- endfor %}
  {%- set ns_max = ns_values | sort | last %}
{%- endif %}

typedef struct {
    {{ name }}_solver_capsule *capsule;
    double* buffer;
} AcadosOcpData;


static void mdlInitializeSizes (SimStruct *S)
{
    // solver options as tunable S-function parameters: either 0 or NUM_SOLVER_OPTS_PARAMS
    int n_params = ssGetSFcnParamsCount(S);
    if (n_params != 0 && n_params != NUM_SOLVER_OPTS_PARAMS)
    {
        static char msg[256];
        snprintf(msg, sizeof(msg), "acados_solver_sfunction_{{ name }}: expected 0 or %d S-function parameters (solver options), got %d.", NUM_SOLVER_OPTS_PARAMS, n_params);
        ssSetErrorStatus(S, msg);
        return;
    }
    // Simulink requires the declared number of parameters to match the dialog -> declare the actual count
    ssSetNumSFcnParams(S, n_params);
#if defined(MATLAB_MEX_FILE)
    mdlCheckParameters(S);
    if (ssGetErrorStatus(S) != NULL)
        return;
#endif
    for (int i = 0; i < n_params; i++)
        ssSetSFcnParamTunable(S, i, SS_PRM_TUNABLE);

    // specify the number of continuous and discrete states
    ssSetNumContStates(S, 0);
    ssSetNumDiscStates(S, 0);

    int N = {{ solver_options.N_horizon }};

  {%- for key, val in simulink_opts.inputs -%}
    {%- if val != 0 and val != 1 -%}
      {{ throw(message = "simulink_opts.inputs must be 0 or 1, got val") }}
    {%- endif -%}
  {%- endfor -%}

  {#- compute number of input ports #}
  {%- set n_inputs = 0 -%}
  {%- if dims_0.nbx_0 > 0 and simulink_opts.inputs.lbx_0 -%}  {#- lbx_0 #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if dims_0.nbx_0 > 0 and simulink_opts.inputs.ubx_0 -%}  {#- ubx_0 #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if np_total > 0 and simulink_opts.inputs.parameter_traj -%}  {#- parameter_traj #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if dims_0.np_global > 0 and simulink_opts.inputs.p_global -%}  {#- p_global #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if dims_0.ny_0 > 0 and simulink_opts.inputs.y_ref_0 -%}  {#- y_ref_0 -#}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  // Additional input for payload (only when enabled)
  {%- if custom_update_filename != "" and simulink_opts.inputs.zoRO_payload == 1 -%}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}

{% if problem_class == "OCP" %}
  {%- if dims.ny > 0 and solver_options.N_horizon > 1 and simulink_opts.inputs.y_ref -%}  {#- y_ref -#}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
{%- endif -%}
  {%- if dims_e.ny_e > 0 and solver_options.N_horizon > 0 and simulink_opts.inputs.y_ref_e -%}  {#- y_ref_e #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if nbx_total > 0 and simulink_opts.inputs.lbx -%}  {#- lbx #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if nbx_total > 0 and simulink_opts.inputs.ubx -%}  {#- ubx #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if dims_e.nbx_e > 0 and solver_options.N_horizon > 0 and simulink_opts.inputs.lbx_e -%}  {#- lbx_e #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if dims_e.nbx_e > 0 and solver_options.N_horizon > 0 and simulink_opts.inputs.ubx_e -%}  {#- ubx_e #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if nbu_total > 0 and simulink_opts.inputs.lbu -%}  {#- lbu #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if nbu_total > 0 and simulink_opts.inputs.ubu -%}  {#- ubu #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
{% if problem_class == "OCP" %}
  {%- if dims.ng > 0 and simulink_opts.inputs.lg -%}  {#- lg #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if dims.ng > 0 and simulink_opts.inputs.ug -%}  {#- ug #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
{%- endif -%}
  {%- if nh_total > 0 and simulink_opts.inputs.lh -%}  {#- lh #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if nh_total > 0 and simulink_opts.inputs.uh -%}  {#- uh #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if dims_0.nh_0 > 0 and simulink_opts.inputs.lh_0 -%}  {#- lh_0 #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if dims_0.nh_0 > 0 and simulink_opts.inputs.uh_0 -%}  {#- uh_0 #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if dims_e.nh_e > 0 and simulink_opts.inputs.lh_e -%}  {#- lh_e #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if dims_e.nh_e > 0 and simulink_opts.inputs.uh_e -%}  {#- uh_e #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
{% if problem_class == "OCP" %}
  {%- if dims_0.ny_0 > 0 and simulink_opts.inputs.cost_W_0 %}  {#- cost_W_0 #}
    {%- set n_inputs = n_inputs + 1 %}
  {%- endif -%}
  {%- if dims.ny > 0 and simulink_opts.inputs.cost_W %}  {#- cost_W #}
    {%- set n_inputs = n_inputs + 1 %}
  {%- endif -%}
  {%- if dims_e.ny_e > 0 and simulink_opts.inputs.cost_W_e %}  {#- cost_W_e #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
{%- endif -%}

  {%- if ns_total > 0 and simulink_opts.inputs.cost_zl %}  {#- cost_zl #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if ns_total > 0 and simulink_opts.inputs.cost_zu %}  {#- cost_zu #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if ns_total > 0 and simulink_opts.inputs.cost_Zl %}  {#- cost_Zl #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}
  {%- if ns_total > 0 and simulink_opts.inputs.cost_Zu %}  {#- cost_Zu #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}

  {%- if simulink_opts.inputs.reset_solver and simulink_opts.inputs.reset_flags %}  {#- reset_solver with reset flags #}
    {%- set n_inputs = n_inputs + 2 -%}
  {%- elif simulink_opts.inputs.reset_solver %}  {#- reset_solver #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}

  {%- if simulink_opts.inputs.ignore_inits -%}  {#- ignore_inits #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}

  {%- if simulink_opts.inputs.x_init -%}  {#- x_init #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}

  {%- if simulink_opts.inputs.u_init -%}  {#- u_init #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}

  {%- if simulink_opts.inputs.pi_init -%}  {#- pi_init #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}

  {%- if simulink_opts.inputs.slacks_init -%}  {#- slacks_init #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}

  {%- if simulink_opts.inputs.rti_phase -%}  {#- rti_phase #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}

  {%- if simulink_opts.inputs.levenberg_marquardt -%}  {#- levenberg_marquardt #}
    {%- set n_inputs = n_inputs + 1 -%}
  {%- endif -%}

{%- if simulink_opts.customizable_inputs %}
  {#- customizable inputs #}
  {%- for input_name, input_spec in simulink_opts.customizable_inputs -%}
    {%- if input_name is starting_with("sparse_parameter") -%}
      {%- set_global n_inputs = n_inputs + 1 -%}
    {%- else %}
      {{ throw(message = "only kind of supported customizable input are sparse_parameter, sparse_parameter_stagewise") }}
    {%- endif -%}
  {%- endfor -%}
{%- endif -%}

  {#- compute number of output ports #}
  {%- set n_outputs = 0 -%}

  {%- if dims_0.nu > 0 and simulink_opts.outputs.u0 == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {%- if simulink_opts.outputs.utraj == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {% if simulink_opts.outputs.xtraj == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {% if simulink_opts.outputs.ztraj == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {% if simulink_opts.outputs.pi_all == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {% if simulink_opts.outputs.slack_values == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {%- if simulink_opts.outputs.solver_status == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {%- if simulink_opts.outputs.cost_value == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {%- if simulink_opts.outputs.KKT_residual == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {%- if simulink_opts.outputs.KKT_residuals == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {%- if solver_options.N_horizon > 0 and simulink_opts.outputs.x1 == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {%- if simulink_opts.outputs.CPU_time == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif -%}

  {%- if simulink_opts.outputs.CPU_time_sim == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif -%}

  {%- if simulink_opts.outputs.CPU_time_qp == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif -%}

  {%- if simulink_opts.outputs.CPU_time_lin == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif -%}

  {%- if simulink_opts.outputs.sqp_iter == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {%- if simulink_opts.outputs.hpipm_lq_sum == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {%- if simulink_opts.outputs.hpipm_itref_c_sum == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {%- if simulink_opts.outputs.qp_iter_sum == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {% if simulink_opts.outputs.parameter_traj == 1 %}
    {%- set n_outputs = n_outputs + 1 %}
  {%- endif %}

  {% if simulink_opts.outputs.zoRO_Pk_matrices == 1%}
    {%- set n_outputs = n_outputs + 1 %}
  {% endif %}

  {% if simulink_opts.outputs.zoRO_K_matrices == 1%}
    {%- set n_outputs = n_outputs + 1 %}
  {% endif %}

    // specify the number of input ports
    if ( !ssSetNumInputPorts(S, {{ n_inputs }}) )
        return;

    // specify the number of output ports
    {%- for key, val in simulink_opts.outputs %}
      {%- if val != 0 and val != 1 %}
        {{ throw(message = "simulink_opts.outputs must be 0 or 1, got val") }}
      {%- endif %}
    {%- endfor %}
    if ( !ssSetNumOutputPorts(S, {{ n_outputs }}) )
        return;

    // specify dimension information for the input ports
    {%- set i_input = -1 %}{# note here i_input is 0-based #}
  {%- if dims_0.nbx_0 > 0 and simulink_opts.inputs.lbx_0 -%}  {#- lbx_0 #}
    {%- set i_input = i_input + 1 %}
    // lbx_0
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims_0.nbx_0 }});
  {%- endif %}
  {%- if dims_0.nbx_0 > 0 and simulink_opts.inputs.ubx_0 -%}  {#- ubx_0 #}
    {%- set i_input = i_input + 1 %}
    // ubx_0
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims_0.nbx_0 }});
  {%- endif %}

  {%- if np_total > 0 and simulink_opts.inputs.parameter_traj -%}  {#- parameter_traj #}
    {%- set i_input = i_input + 1 %}
    // parameter_traj
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ np_total }});
  {%- endif %}

  {%- if dims_0.np_global > 0 and simulink_opts.inputs.p_global -%}  {#- p_global #}
    {%- set i_input = i_input + 1 %}
    // p_global
    ssSetInputPortVectorDimension(S, {{ i_input }}, 1 + {{ dims_0.np_global }});
  {%- endif %}

  {%- if dims_0.ny_0 > 0 and simulink_opts.inputs.y_ref_0 %}
    {%- set i_input = i_input + 1 %}
    // y_ref_0
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims_0.ny_0 }});
  {%- endif %}

{% if problem_class == "OCP" %}
  {%- if dims.ny > 0 and solver_options.N_horizon > 1 and simulink_opts.inputs.y_ref %}
    {%- set i_input = i_input + 1 %}
    // y_ref
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ (solver_options.N_horizon-1) * dims.ny }});
  {%- endif %}
{%- endif %}

  {%- if dims_e.ny_e > 0 and solver_options.N_horizon > 0 and simulink_opts.inputs.y_ref_e %}
    {%- set i_input = i_input + 1 %}
    // y_ref_e
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims_e.ny_e }});
  {%- endif %}

  {%- if nbx_total > 0 and simulink_opts.inputs.lbx -%}  {#- lbx #}
    {%- set i_input = i_input + 1 %}
    // lbx
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ nbx_total }});
  {%- endif %}
  {%- if nbx_total > 0 and simulink_opts.inputs.ubx -%}  {#- ubx #}
    {%- set i_input = i_input + 1 %}
    // ubx
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ nbx_total }});
  {%- endif %}

  {%- if dims_e.nbx_e > 0 and solver_options.N_horizon > 0 and simulink_opts.inputs.lbx_e -%}  {#- lbx_e #}
    {%- set i_input = i_input + 1 %}
    // lbx_e
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims_e.nbx_e }});
  {%- endif %}
  {%- if dims_e.nbx_e > 0 and solver_options.N_horizon > 0 and simulink_opts.inputs.ubx_e -%}  {#- ubx_e #}
    {%- set i_input = i_input + 1 %}
    // ubx_e
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims_e.nbx_e }});
  {%- endif %}

  {%- if nbu_total > 0 and simulink_opts.inputs.lbu -%}  {#- lbu #}
    {%- set i_input = i_input + 1 %}
    // lbu
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ nbu_total }});
  {%- endif -%}
  {%- if nbu_total > 0 and simulink_opts.inputs.ubu -%}  {#- ubu #}
    {%- set i_input = i_input + 1 %}
    // ubu
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ nbu_total }});
  {%- endif -%}

{% if problem_class == "OCP" %}
  {%- if dims.ng > 0 and simulink_opts.inputs.lg -%}  {#- lg #}
    {%- set i_input = i_input + 1 %}
    // lg
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ solver_options.N_horizon*dims.ng }});
  {%- endif -%}
  {%- if dims.ng > 0 and simulink_opts.inputs.ug -%}  {#- ug #}
    {%- set i_input = i_input + 1 %}
    // ug
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ solver_options.N_horizon*dims.ng }});
  {%- endif -%}
{%- endif -%}

  {%- if nh_total > 0 and simulink_opts.inputs.lh -%}  {#- lh #}
    {%- set i_input = i_input + 1 %}
    // lh
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ nh_total }});
  {%- endif -%}
  {%- if nh_total > 0 and simulink_opts.inputs.uh -%}  {#- uh #}
    {%- set i_input = i_input + 1 %}
    // uh
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ nh_total }});
  {%- endif -%}

  {%- if dims_0.nh_0 > 0 and simulink_opts.inputs.lh_0 -%}  {#- lh_0 #}
    {%- set i_input = i_input + 1 %}
    // lh_0
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims_0.nh_0 }});
  {%- endif -%}
  {%- if dims_0.nh_0 > 0 and simulink_opts.inputs.uh_0 -%}  {#- uh_0 #}
    {%- set i_input = i_input + 1 %}
    // uh_0
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims_0.nh_0 }});
  {%- endif -%}

  {%- if dims_e.nh_e > 0 and simulink_opts.inputs.lh_e -%}  {#- lh_e #}
    {%- set i_input = i_input + 1 %}
    // lh_e
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims_e.nh_e }});
  {%- endif -%}
  {%- if dims_e.nh_e > 0 and simulink_opts.inputs.uh_e -%}  {#- uh_e #}
    {%- set i_input = i_input + 1 %}
    // uh_e
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims_e.nh_e }});
  {%- endif -%}

{% if problem_class == "OCP" %}
  {%- if dims_0.ny_0 > 0 and simulink_opts.inputs.cost_W_0 %}  {#- cost_W_0 #}
    {%- set i_input = i_input + 1 %}
    // cost_W_0
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims_0.ny_0 * dims_0.ny_0 }});
  {%- endif %}

  {%- if dims.ny > 0 and simulink_opts.inputs.cost_W %}  {#- cost_W #}
    {%- set i_input = i_input + 1 %}
    // cost_W
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims.ny * dims.ny }});
  {%- endif %}

  {%- if dims_e.ny_e > 0 and simulink_opts.inputs.cost_W_e %}  {#- cost_W_e #}
    {%- set i_input = i_input + 1 %}
    // cost_W_e
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ dims_e.ny_e * dims_e.ny_e }});
  {%- endif %}
{%- endif %}

  {%- if ns_total > 0 and simulink_opts.inputs.cost_zl %}  {#- cost_zl #}
    {%- set i_input = i_input + 1 %}
    // cost_zl
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ ns_total }});
  {%- endif %}
  {%- if ns_total > 0 and simulink_opts.inputs.cost_zu %}  {#- cost_zu #}
    {%- set i_input = i_input + 1 %}
    // cost_zu
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ ns_total }});
  {%- endif %}
  {%- if ns_total > 0 and simulink_opts.inputs.cost_Zl %}  {#- cost_Zl #}
    {%- set i_input = i_input + 1 %}
    // cost_Zl
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ ns_total }});
  {%- endif %}
  {%- if ns_total > 0 and simulink_opts.inputs.cost_Zu %}  {#- cost_Zu #}
    {%- set i_input = i_input + 1 %}
    // cost_Zu
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ ns_total }});
  {%- endif %}

  {%- if simulink_opts.inputs.reset_solver and simulink_opts.inputs.reset_flags %}  {#- reset_solver with reset flags #}
    {%- set i_input = i_input + 1 %}
    // reset_solver with additional reset flags
    ssSetInputPortVectorDimension(S, {{ i_input }}, 1);
    {%- set i_input = i_input + 1 %}
    ssSetInputPortVectorDimension(S, {{ i_input }}, 4); // four additional flags: reset_qp_solver, reset_numerical_values, reset_solver_options, reset_x_to_x0_bar
  {%- elif simulink_opts.inputs.reset_solver %}  {#- reset_solver #}
    {%- set i_input = i_input + 1 %}
    // reset_solver
    ssSetInputPortVectorDimension(S, {{ i_input }}, 1);
  {%- endif -%}

  {%- if simulink_opts.inputs.ignore_inits -%}  {#- ignore_inits #}
    {%- set i_input = i_input + 1 %}
    // ignore_inits
    ssSetInputPortVectorDimension(S, {{ i_input }}, 1);
  {%- endif -%}

  {%- if simulink_opts.inputs.x_init -%}  {#- x_init #}
    {%- set i_input = i_input + 1 %}
    // x_init
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ nx_total }});
  {%- endif -%}

  {%- if simulink_opts.inputs.u_init -%}  {#- u_init #}
    {%- set i_input = i_input + 1 %}
    // u_init
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ nu_total }});
  {%- endif -%}

  {%- if simulink_opts.inputs.pi_init -%}  {#- pi_init #}
    {%- set i_input = i_input + 1 %}
    // pi_init
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ npi_total }});
  {%- endif -%}

  {%- if simulink_opts.inputs.slacks_init -%}  {#- slacks_init #}
    {%- set i_input = i_input + 1 %}
    // slacks_init
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ 2* ns_total }});
  {%- endif -%}


  {%- if simulink_opts.inputs.rti_phase -%}  {#- rti_phase #}
    {%- set i_input = i_input + 1 %}
    // rti_phase
    ssSetInputPortVectorDimension(S, {{ i_input }}, 1);
  {%- endif -%}

  {%- if simulink_opts.inputs.levenberg_marquardt -%}  {#- levenberg_marquardt #}
    {%- set i_input = i_input + 1 %}
    // levenberg_marquardt
    ssSetInputPortVectorDimension(S, {{ i_input }}, 1);
  {%- endif -%}

{%- if simulink_opts.customizable_inputs %}
  {#- customizable inputs #}
  {%- for input_name, input_spec in simulink_opts.customizable_inputs -%}
    {%- if input_name is starting_with("sparse_parameter") -%}
      {% set param_length = input_spec.parameter_indices | length %}
      {% set port_name = input_name | replace(from="sparse_parameter_", to="") %}
      {% set stage_idx_0 = input_spec.stage_idx_0 %}
      {% set stage_idx_e = input_spec.stage_idx_e %}
      {%- set_global i_input = i_input + 1 %}
    // {{ port_name }}
    ssSetInputPortVectorDimension(S, {{ i_input }}, {{ 1 + (stage_idx_e - stage_idx_0 + 1) * param_length }});
    {%- else %}
      {{ throw(message = "only kind of supported customizable input are sparse_parameter.") }}
    {%- endif -%}
  {%- endfor -%}
{%- endif -%}

{%- if custom_update_filename != "" and simulink_opts.inputs.zoRO_payload == 1 -%}
  {%- set i_input = i_input + 1 -%}
  // Extra inport for custom_update payload
  ssSetInputPortVectorDimension(S, {{ i_input }}, {{ zoro_description.data_size }});
  ssSetInputPortRequiredContiguous(S, {{ i_input }}, 1);
  {%- set zoro_port_index = i_input -%}
{%- endif -%}

    /* specify dimension information for the OUTPUT ports */
    {%- set i_output = -1 %}{# note here i_output is 0-based #}
  {%- if dims_0.nu > 0 and simulink_opts.outputs.u0 == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, {{ dims_0.nu }} );
  {%- endif %}

  {%- if simulink_opts.outputs.utraj == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, {{ nu_total }} );
  {%- endif %}

  {%- if simulink_opts.outputs.xtraj == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, {{ nx_total }} );
  {%- endif %}

  {%- if simulink_opts.outputs.ztraj == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, {{ nz_total }} );
  {%- endif %}

  {%- if simulink_opts.outputs.pi_all == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, {{ npi_total }} );
  {%- endif %}

  {%- if simulink_opts.outputs.slack_values == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 2*{{ ns_total }} );
  {%- endif %}

  {%- if simulink_opts.outputs.solver_status == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 1 );
  {%- endif %}

  {%- if simulink_opts.outputs.cost_value == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 1 );
  {%- endif %}

  {%- if simulink_opts.outputs.KKT_residual == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 1 );
  {%- endif %}

  {%- if simulink_opts.outputs.KKT_residuals == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 4 );
  {%- endif %}

  {%- if solver_options.N_horizon > 0 and simulink_opts.outputs.x1 == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, {{ dims_0.nx }} ); // state at shooting node 1
  {%- endif %}

  {%- if simulink_opts.outputs.CPU_time == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 1);
  {%- endif %}

  {%- if simulink_opts.outputs.CPU_time_sim == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 1);
  {%- endif %}

  {%- if simulink_opts.outputs.CPU_time_qp == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 1);
  {%- endif %}

  {%- if simulink_opts.outputs.CPU_time_lin == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 1);
  {%- endif %}

  {%- if simulink_opts.outputs.sqp_iter == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 1 );
  {%- endif %}

  {%- if simulink_opts.outputs.hpipm_lq_sum == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 1 );
  {%- endif %}

  {%- if simulink_opts.outputs.hpipm_itref_c_sum == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 1 );
  {%- endif %}

  {%- if simulink_opts.outputs.qp_iter_sum == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, 1 );
  {%- endif %}
  {%- if simulink_opts.outputs.parameter_traj -%}  {#- parameter_traj #}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, {{ np_total }});
  {%- endif -%}

  {%- if simulink_opts.outputs.zoRO_Pk_matrices == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, {{ dims_0.nx * (solver_options.N_horizon+1) * dims_0.nx }} );
  {%- endif %}

  {%- if simulink_opts.outputs.zoRO_K_matrices == 1 %}
    {%- set i_output = i_output + 1 %}
    ssSetOutputPortVectorDimension(S, {{ i_output }}, {{ dims_0.nu * solver_options.N_horizon * dims_0.nx }} );
  {%- endif %}
    // specify the direct feedthrough status
    // should be set to 1 for all inputs used in mdlOutputs
    {%- for i in range(end=n_inputs) %}
    ssSetInputPortDirectFeedThrough(S, {{ i }}, 1);
    {%- endfor %}


    // one sample time
    ssSetNumSampleTimes(S, 1);

    // allow use in a model referenced in normal mode
    ssSetModelReferenceNormalModeSupport(S, MDL_START_AND_MDL_PROCESS_PARAMS_OK);
}


#if defined(MATLAB_MEX_FILE)

#define MDL_SET_INPUT_PORT_DIMENSION_INFO
#define MDL_SET_OUTPUT_PORT_DIMENSION_INFO

static void mdlSetInputPortDimensionInfo(SimStruct *S, int_T port, const DimsInfo_T *dimsInfo)
{
    if ( !ssSetInputPortDimensionInfo(S, port, dimsInfo) )
         return;
}

static void mdlSetOutputPortDimensionInfo(SimStruct *S, int_T port, const DimsInfo_T *dimsInfo)
{
    if ( !ssSetOutputPortDimensionInfo(S, port, dimsInfo) )
         return;
}

#endif /* MATLAB_MEX_FILE */


static void mdlInitializeSampleTimes(SimStruct *S)
{
    ssSetSampleTime(S, 0, SAMPLINGTIME);
    ssSetOffsetTime(S, 0, 0.0);
}


static void mdlStart(SimStruct *S)
{
    AcadosOcpData *ocp_data = malloc(sizeof(*ocp_data));

    // capsule
    ocp_data->capsule = {{ name }}_acados_create_capsule();
    {{ name }}_acados_create(ocp_data->capsule);

    // buffer
    {%- set buffer_sizes = [nx_total, nu_total, dims_0.nbx_0, np_total, dims_0.nbx, dims_e.nbx_e, dims_0.nbu, dims_0.ng, dims_0.nh, dims_0.nh_0, dims_e.ng_e, dims_e.nh_e, ns_total] -%}

  {%- if dims_0.ny_0 > 0 and simulink_opts.inputs.y_ref_0 %}  {# y_ref_0 #}
    {%- set buffer_sizes = buffer_sizes | concat(with=(dims_0.ny_0)) %}
  {%- endif %}

{% if problem_class == "OCP" %}
  {%- if dims.ny > 0 and solver_options.N_horizon > 1 and simulink_opts.inputs.y_ref %}  {# y_ref #}
    {%- set buffer_sizes = buffer_sizes | concat(with=(dims.ny)) %}
  {%- endif %}
  {%- if dims_e.ny_e > 0 and solver_options.N_horizon > 0 and simulink_opts.inputs.y_ref_e %}  {# y_ref_e #}
    {%- set buffer_sizes = buffer_sizes | concat(with=(dims_e.ny_e)) %}
  {%- endif %}

  {%- if dims_0.ny_0 > 0 and simulink_opts.inputs.cost_W_0 %}  {#- cost_W_0 #}
    {%- set buffer_sizes = buffer_sizes | concat(with=(dims_0.ny_0 * dims_0.ny_0)) %}
  {%- endif %}
  {%- if dims.ny > 0 and simulink_opts.inputs.cost_W %}  {#- cost_W #}
    {%- set buffer_sizes = buffer_sizes | concat(with=(dims.ny * dims.ny)) %}
  {%- endif %}
  {%- if dims_e.ny_e > 0 and simulink_opts.inputs.cost_W_e %}  {#- cost_W_e #}
    {%- set buffer_sizes = buffer_sizes | concat(with=(dims_e.ny_e * dims_e.ny_e)) %}
  {%- endif %}
{%- endif %}

  {%- if dims_0.np_global > 0 and simulink_opts.inputs.p_global %}  {#- p_global #}
    {%- set buffer_sizes = buffer_sizes | concat(with=(dims_0.np_global)) %}
  {%- endif %}

    // local buffer
    {%- set buffer_size = buffer_sizes | sort | last %}

    ocp_data->buffer = malloc({{ buffer_size}} * sizeof(double));

    ssSetUserData(S, (void*)ocp_data);

    // solver options given as S-function parameters
    apply_solver_opts_params(S, {{ name }}_acados_get_nlp_config(ocp_data->capsule), {{ name }}_acados_get_nlp_opts(ocp_data->capsule));
}


#define MDL_PROCESS_PARAMETERS
static void mdlProcessParameters(SimStruct *S)
{
    AcadosOcpData *ocp_data = ssGetUserData(S);
    if (ocp_data == NULL)
        return;
    apply_solver_opts_params(S, {{ name }}_acados_get_nlp_config(ocp_data->capsule), {{ name }}_acados_get_nlp_opts(ocp_data->capsule));
}


static void mdlOutputs(SimStruct *S, int_T tid)
{
    AcadosOcpData *ocp_data = ssGetUserData(S);
    {{ name }}_solver_capsule *capsule = ocp_data->capsule;
    double* buffer = ocp_data->buffer;

    ocp_nlp_config *nlp_config = {{ name }}_acados_get_nlp_config(capsule);
    ocp_nlp_dims *nlp_dims = {{ name }}_acados_get_nlp_dims(capsule);
    ocp_nlp_in *nlp_in = {{ name }}_acados_get_nlp_in(capsule);
    ocp_nlp_out *nlp_out = {{ name }}_acados_get_nlp_out(capsule);
    ocp_nlp_solver *nlp_solver = {{ name }}_acados_get_nlp_solver(capsule);

    InputRealPtrsType in_sign;

    int N = {{ solver_options.N_horizon }};

    double tmp_double;
    int tmp_offset, tmp_int;
    {#- NOTE: buffer is necessary as ssGetInputPortRealSignalPtrs does not return double pointer #}

    /* go through inputs */
    {%- set i_input = -1 %}
  {%- if dims_0.nbx_0 > 0 and simulink_opts.inputs.lbx_0 -%}  {#- lbx_0 #}
    // lbx_0
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    for (int i = 0; i < {{ dims_0.nbx_0 }}; i++)
        buffer[i] = (double)(*in_sign[i]);

    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, 0, "lbx", buffer);
  {%- endif %}

  {%- if dims_0.nbx_0 > 0 and simulink_opts.inputs.ubx_0 -%}  {#- ubx_0 #}
    // ubx_0
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    for (int i = 0; i < {{ dims_0.nbx_0 }}; i++)
        buffer[i] = (double)(*in_sign[i]);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, 0, "ubx", buffer);
  {%- endif %}

  {%- if np_total > 0 and simulink_opts.inputs.parameter_traj -%}  {#- parameter_traj #}
    // parameter_traj
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    // update value of parameters
    tmp_offset = 0;
    for (int stage = 0; stage <= N; stage++)
    {
        tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "p");
        for (int jj = 0; jj < tmp_int; jj++)
        {
            buffer[jj] = (double)(*in_sign[tmp_offset+jj]);
        }
        {{ name }}_acados_update_params(capsule, stage, buffer, tmp_int);
        tmp_offset += tmp_int;
    }
  {%- endif %}

  {%- if dims_0.np_global > 0 and simulink_opts.inputs.p_global -%}  {#- p_global #}
    // p_global
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    buffer[0] = (double)(*in_sign[0]);
    if (buffer[0] != 0)
    {
        for (int i = 0; i < {{ dims_0.np_global }}; i++)
            buffer[i] = (double)(*in_sign[i+1]);
        {{ name }}_acados_set_p_global_and_precompute_dependencies(capsule, buffer, {{ dims_0.np_global }});
    }
  {%- endif %}

  {% if dims_0.ny_0 > 0 and simulink_opts.inputs.y_ref_0 %}
    // y_ref_0
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});

    for (int i = 0; i < {{ dims_0.ny_0 }}; i++)
        buffer[i] = (double)(*in_sign[i]);

    ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, 0, "yref", (void *) buffer);
  {%- endif %}

{% if problem_class == "OCP" %}
  {% if dims.ny > 0 and solver_options.N_horizon > 1 and simulink_opts.inputs.y_ref %}
    // y_ref - for stages 1 to N-1
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});

    for (int stage = 1; stage < N; stage++)
    {
        for (int jj = 0; jj < {{ dims.ny }}; jj++)
            buffer[jj] = (double)(*in_sign[(stage-1)*{{ dims.ny }}+jj]);
        ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, stage, "yref", (void *) buffer);
    }
  {%- endif %}
{%- endif %}

  {% if dims_e.ny_e > 0 and solver_options.N_horizon > 0 and simulink_opts.inputs.y_ref_e %}
    // y_ref_e
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});

    for (int i = 0; i < {{ dims_e.ny_e }}; i++)
        buffer[i] = (double)(*in_sign[i]);

    ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, N, "yref", (void *) buffer);
  {%- endif %}

  {%- if nbx_total > 0 and simulink_opts.inputs.lbx -%}  {#- lbx #}
    // lbx
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    tmp_offset = 0;
    for (int stage = 1; stage < N; stage++)
    {
        tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "lbx");
        for (int jj = 0; jj < tmp_int; jj++)
            buffer[jj] = (double)(*in_sign[tmp_offset+jj]);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, stage, "lbx", (void *) buffer);
        tmp_offset += tmp_int;
    }
  {%- endif %}
  {%- if nbx_total > 0 and simulink_opts.inputs.ubx -%}  {#- ubx #}
    // ubx
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    tmp_offset = 0;
    for (int stage = 1; stage < N; stage++)
    {
        tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "ubx");
        for (int jj = 0; jj < tmp_int; jj++)
            buffer[jj] = (double)(*in_sign[tmp_offset+jj]);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, stage, "ubx", (void *) buffer);
        tmp_offset += tmp_int;
    }
  {%- endif %}


  {%- if dims_e.nbx_e > 0 and solver_options.N_horizon > 0 and simulink_opts.inputs.lbx_e -%}  {#- lbx_e #}
    // lbx_e
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});

    for (int i = 0; i < {{ dims_e.nbx_e }}; i++)
        buffer[i] = (double)(*in_sign[i]);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, N, "lbx", buffer);
  {%- endif %}
  {%- if dims_e.nbx_e > 0 and solver_options.N_horizon > 0 and simulink_opts.inputs.ubx_e -%}  {#- ubx_e #}
    // ubx_e
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});

    for (int i = 0; i < {{ dims_e.nbx_e }}; i++)
        buffer[i] = (double)(*in_sign[i]);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, N, "ubx", buffer);
  {%- endif %}


  {%- if nbu_total > 0 and simulink_opts.inputs.lbu -%}  {#- lbu #}
    // lbu
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    tmp_offset = 0;
    for (int stage = 0; stage < N; stage++)
    {
        tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "lbu");
        for (int jj = 0; jj < tmp_int; jj++)
            buffer[jj] = (double)(*in_sign[tmp_offset+jj]);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, stage, "lbu", (void *) buffer);
        tmp_offset += tmp_int;
    }
  {%- endif -%}
  {%- if nbu_total > 0 and simulink_opts.inputs.ubu -%}  {#- ubu #}
    // ubu
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    tmp_offset = 0;
    for (int stage = 0; stage < N; stage++)
    {
        tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "ubu");
        for (int jj = 0; jj < tmp_int; jj++)
            buffer[jj] = (double)(*in_sign[tmp_offset+jj]);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, stage, "ubu", (void *) buffer);
        tmp_offset += tmp_int;
    }
  {%- endif -%}

{% if problem_class == "OCP" %}
  {%- if dims.ng > 0 and simulink_opts.inputs.lg -%}  {#- lg #}
    // lg
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});

    for (int stage = 0; stage < N; stage++)
    {
        for (int jj = 0; jj < {{ dims.ng }}; jj++)
            buffer[jj] = (double)(*in_sign[stage*{{ dims.ng }}+jj]);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, stage, "lg", (void *) buffer);
    }
  {%- endif -%}
  {%- if dims.ng > 0 and simulink_opts.inputs.ug -%}  {#- ug #}
    // ug
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});

    for (int stage = 0; stage < N; stage++)
    {
        for (int jj = 0; jj < {{ dims.ng }}; jj++)
            buffer[jj] = (double)(*in_sign[stage*{{ dims.ng }}+jj]);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, stage, "ug", (void *) buffer);
    }
  {%- endif -%}
{%- endif -%}

  {%- if nh_total > 0 and simulink_opts.inputs.lh -%}  {#- lh #}
    // lh
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    tmp_offset = 0;
    for (int stage = 1; stage < N; stage++)
    {
        tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "lh");
        for (int jj = 0; jj < tmp_int; jj++)
            buffer[jj] = (double)(*in_sign[tmp_offset+jj]);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, stage, "lh", (void *) buffer);
        tmp_offset += tmp_int;
    }
  {%- endif -%}
  {%- if nh_total > 0 and simulink_opts.inputs.uh -%}  {#- uh #}
    // uh
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    tmp_offset = 0;
    for (int stage = 1; stage < N; stage++)
    {
        tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "uh");
        for (int jj = 0; jj < tmp_int; jj++)
            buffer[jj] = (double)(*in_sign[tmp_offset+jj]);
        ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, stage, "uh", (void *) buffer);
        tmp_offset += tmp_int;
    }
  {%- endif -%}

  {%- if dims_0.nh_0 > 0 and simulink_opts.inputs.lh_0 -%}  {#- lh_0 #}
    // lh_0
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    for (int i = 0; i < {{ dims_0.nh_0 }}; i++)
        buffer[i] = (double)(*in_sign[i]);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, 0, "lh", buffer);
  {%- endif -%}
  {%- if dims_0.nh_0 > 0 and simulink_opts.inputs.uh_0 -%}  {#- uh_0 #}
    // uh_0
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    for (int i = 0; i < {{ dims_0.nh_0 }}; i++)
        buffer[i] = (double)(*in_sign[i]);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, 0, "uh", buffer);
  {%- endif -%}

  {%- if dims_e.nh_e > 0 and simulink_opts.inputs.lh_e -%}  {#- lh_e #}
    // lh_e
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    for (int i = 0; i < {{ dims_e.nh_e }}; i++)
        buffer[i] = (double)(*in_sign[i]);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, N, "lh", buffer);
  {%- endif -%}
  {%- if dims_e.nh_e > 0 and simulink_opts.inputs.uh_e -%}  {#- uh_e #}
    // uh_e
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    for (int i = 0; i < {{ dims_e.nh_e }}; i++)
        buffer[i] = (double)(*in_sign[i]);
    ocp_nlp_constraints_model_set(nlp_config, nlp_dims, nlp_in, nlp_out, N, "uh", buffer);
  {%- endif -%}

{% if problem_class == "OCP" %}
  {%- if dims_0.ny_0 > 0 and simulink_opts.inputs.cost_W_0 %}  {#- cost_W_0 #}
    // cost_W_0
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    for (int i = 0; i < {{ dims_0.ny_0 * dims_0.ny_0 }}; i++)
        buffer[i] = (double)(*in_sign[i]);

    ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, 0, "W", buffer);
  {%- endif %}

  {%- if dims.ny > 0 and simulink_opts.inputs.cost_W %}  {#- cost_W #}
    // cost_W
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    for (int i = 0; i < {{ dims.ny * dims.ny }}; i++)
        buffer[i] = (double)(*in_sign[i]);

    for (int stage = 1; stage < N; stage++)
        ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, stage, "W", buffer);
  {%- endif %}

  {%- if dims_e.ny_e > 0 and simulink_opts.inputs.cost_W_e %}  {#- cost_W_e #}
    // cost_W_e
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    for (int i = 0; i < {{ dims_e.ny_e * dims_e.ny_e }}; i++)
        buffer[i] = (double)(*in_sign[i]);

    ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, N, "W", buffer);
  {%- endif %}
{%- endif -%}

  {%- if ns_total > 0 and simulink_opts.inputs.cost_zl %}  {#- cost_zl #}
    // cost_zl
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    tmp_offset = 0;
    for (int stage = 0; stage <= N; stage++)
    {
        tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "zl");
        for (int i = 0; i < tmp_int; i++)
            buffer[i] = (double)(*in_sign[tmp_offset+i]);
        tmp_offset += tmp_int;
        ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, stage, "zl", buffer);
    }
  {%- endif %}
  {%- if ns_total > 0 and simulink_opts.inputs.cost_zl %}  {#- cost_zu #}
    // cost_zu
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    tmp_offset = 0;
    for (int stage = 0; stage <= N; stage++)
    {
        tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "zu");
        for (int i = 0; i < tmp_int; i++)
            buffer[i] = (double)(*in_sign[tmp_offset+i]);
        tmp_offset += tmp_int;
        ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, stage, "zu", buffer);
    }
  {%- endif %}

  {%- if ns_total > 0 and simulink_opts.inputs.cost_Zl %}  {#- cost_Zl #}
    // cost_Zl
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    tmp_offset = 0;
    for (int stage = 0; stage <= N; stage++)
    {
        tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "Zl");
        for (int i = 0; i < tmp_int; i++)
            buffer[i] = (double)(*in_sign[tmp_offset+i]);
        tmp_offset += tmp_int;
        ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, stage, "Zl", buffer);
    }
  {%- endif %}
  {%- if ns_total > 0 and simulink_opts.inputs.cost_Zl %}  {#- cost_Zu #}
    // cost_Zu
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    tmp_offset = 0;
    for (int stage = 0; stage <= N; stage++)
    {
        tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "Zu");
        for (int i = 0; i < tmp_int; i++)
            buffer[i] = (double)(*in_sign[tmp_offset+i]);
        tmp_offset += tmp_int;
        ocp_nlp_cost_model_set(nlp_config, nlp_dims, nlp_in, stage, "Zu", buffer);
    }
  {%- endif %}

  {%- if simulink_opts.inputs.reset_solver and simulink_opts.inputs.reset_flags %}  {#- reset_solver with additional reset flags#}
    // reset_solver with additional reset flags
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    double reset = (double)(*in_sign[0]);

    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    if (reset)
    {
        {{ name }}_acados_reset(capsule, (int) *in_sign[0], (int) *in_sign[1], (int) *in_sign[2], (int) *in_sign[3]);
        if ((int) *in_sign[2])
        {
            // reset_solver_options restores the values from code generation -> apply S-function parameters again
            apply_solver_opts_params(S, nlp_config, capsule->nlp_opts);
        }
    }
  {%- elif simulink_opts.inputs.reset_solver %}  {#- reset_solver with default flags #}
    // reset_solver
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    double reset = (double)(*in_sign[0]);
    if (reset)
    {
        {{ name }}_acados_reset(capsule, 1, 0, 0, 0);
    }
  {%- endif %}

    int ignore_inits = 0;
  {%- if simulink_opts.inputs.ignore_inits %}  {#- ignore_inits #}
    // ignore_inits
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    ignore_inits = (int)(*in_sign[0]);
  {%- endif %}
    // ssPrintf("ignore_inits = %d\n", ignore_inits);

    if (ignore_inits == 0)
    {
      {%- if simulink_opts.inputs.x_init %}  {#- x_init #}
        // x_init
        {%- set i_input = i_input + 1 %}
        in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
        tmp_int = ocp_nlp_dims_get_total_from_attr(nlp_config, nlp_dims, nlp_out, "x");
        for (int jj = 0; jj < tmp_int; jj++)
            buffer[jj] = (double)(*in_sign[jj]);
        ocp_nlp_set_all(nlp_solver, nlp_in, nlp_out, "x", (void *) buffer);
      {%- endif %}

      {%- if simulink_opts.inputs.u_init %}  {#- u_init #}
        // u_init
        {%- set i_input = i_input + 1 %}
        in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
        tmp_int = ocp_nlp_dims_get_total_from_attr(nlp_config, nlp_dims, nlp_out, "u");
        for (int jj = 0; jj < tmp_int; jj++)
            buffer[jj] = (double)(*in_sign[jj]);
        ocp_nlp_set_all(nlp_solver, nlp_in, nlp_out, "u", (void *) buffer);
      {%- endif %}

      {%- if simulink_opts.inputs.pi_init %}  {#- pi_init #}
        // pi_init
        {%- set i_input = i_input + 1 %}
        in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
        tmp_int = ocp_nlp_dims_get_total_from_attr(nlp_config, nlp_dims, nlp_out, "pi");
        for (int jj = 0; jj < tmp_int; jj++)
            buffer[jj] = (double)(*in_sign[jj]);
        ocp_nlp_set_all(nlp_solver, nlp_in, nlp_out, "pi", (void *) buffer);
      {%- endif %}

      {%- if simulink_opts.inputs.slacks_init %}  {#- slacks_init #}
        // slacks_init
        {%- set i_input = i_input + 1 %}
        // NOTE: input is [sl_0, su_0, ..., sl_N, su_N]
        in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
        // set sl
        int tmp_offset_buffer = 0;
        int stage;
        tmp_offset = 0;
        for (stage = 0; stage <= N; stage++)
        {
            tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "sl");
            for (int jj = 0; jj < tmp_int; jj++)
                buffer[tmp_offset_buffer + jj] = (double)(*in_sign[tmp_offset+jj]);
            tmp_offset += 2*tmp_int;
            tmp_offset_buffer += tmp_int;
        }
        ocp_nlp_set_all(nlp_solver, nlp_in, nlp_out, "sl", (void *) buffer);

        // set su
        tmp_offset = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, 0, "sl");
        tmp_offset_buffer = 0;
        for (stage = 0; stage <= N; stage++)
        {
            tmp_int = ocp_nlp_dims_get_from_attr(nlp_config, nlp_dims, nlp_out, stage, "sl");
            for (int jj = 0; jj < tmp_int; jj++)
                buffer[tmp_offset_buffer + jj] = (double)(*in_sign[tmp_offset+jj]);
            tmp_offset += 2*tmp_int;
            tmp_offset_buffer += tmp_int;
        }
        ocp_nlp_set_all(nlp_solver, nlp_in, nlp_out, "su", (void *) buffer);

      {%- endif %}
    }

  {%- if simulink_opts.inputs.rti_phase %}  {#- rti_phase #}
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    double rti_phase_double = (double)(*in_sign[0]);
    int rti_phase = (int) rti_phase_double;

    ocp_nlp_solver_opts_set(nlp_config, capsule->nlp_opts, "rti_phase", &rti_phase);
  {%- endif %}

  {%- if simulink_opts.inputs.levenberg_marquardt %}  {#- levenberg_marquardt #}
    {%- set i_input = i_input + 1 %}
    in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});
    double levenberg_marquardt = (double)(*in_sign[0]);
    ocp_nlp_solver_opts_set(nlp_config, capsule->nlp_opts, "levenberg_marquardt", &levenberg_marquardt);
  {%- endif %}

{%- if simulink_opts.customizable_inputs %}
  {#- customizable inputs #}
  {%- for input_name, input_spec in simulink_opts.customizable_inputs -%}
    {%- if input_name is starting_with("sparse_parameter") %}
    // length of parameter_indices {{ input_spec.parameter_indices | length }}
    {%- set_global i_input = i_input + 1 %}
    {% set param_length = input_spec.parameter_indices | length %}
    {% set port_name = input_name | replace(from="sparse_parameter_", to="") %}
    {% set stage_idx_0 = input_spec.stage_idx_0 %}
    {% set stage_idx_e = input_spec.stage_idx_e %}
    // {{ port_name }}

        in_sign = ssGetInputPortRealSignalPtrs(S, {{ i_input }});

        tmp_double = (double)(*in_sign[0]); // decides if update is done.
        if (tmp_double)
        {
            int idx[{{ param_length }}];
            {% for item in input_spec.parameter_indices %}
            idx[{{ loop.index0 }}] = {{ item }};
            {%- endfor %}

            // update for stages
            for (int stage = {{ stage_idx_0 }}; stage < {{ stage_idx_e }}+1; stage++)
            {
                tmp_offset = 1 + (stage - {{ stage_idx_0 }}) * {{ param_length }};
                // copy new parameter values to buffer
                for (int jj = 0; jj < {{ param_length }}; jj++)
                {
                    buffer[jj] = (double)(*in_sign[jj + tmp_offset]);
                }
                {{ name }}_acados_update_params_sparse(capsule, stage, idx, buffer, {{ param_length }});
            }
        }
    {%- endif -%}
  {%- endfor -%}
{%- endif -%}

    /* call solver */
  {%- if custom_update_filename == "" and not simulink_opts.inputs.rti_phase %}
    int acados_status = {{ name }}_acados_solve(capsule);
    // get time
    ocp_nlp_get(nlp_solver, "time_tot", (void *) buffer);
    tmp_double = buffer[0];

  {%- elif simulink_opts.inputs.rti_phase %}{# SPLIT RTI PHASE#}
    {% if solver_options.nlp_solver_type != "SQP_RTI" %}
    rti_phase input only supported for nlp_solver_type == "SQP_RTI"!
    {% elif custom_update_filename != "" %}
    rti_phase input only supported for custom_update_filename == ""!
    {% else %}
    ocp_nlp_solver_opts_set(nlp_config, capsule->nlp_opts, "rti_phase", &rti_phase);
    int acados_status = {{ name }}_acados_solve(capsule);
    // get time
    ocp_nlp_get(nlp_solver, "time_tot", (void *) buffer);
    tmp_double = buffer[0];
    {%- endif %}
  {%- elif solver_options.nlp_solver_type == "SQP_RTI" %}{# if custom_update_filename != "" #}

    tmp_double = 0.0;
    int rti_phase;
    int acados_status;
    int data_len = 0;
    double* c_data = NULL;

    {% if simulink_opts.inputs.zoRO_payload == 1 %}
    // Only compiled if the extra port was created at build time
    if (ssGetInputPortConnected(S, {{ zoro_port_index }}))
    {
        data_len = ssGetInputPortWidth(S, {{ zoro_port_index }});
        if (data_len > 0)
        {
            // Simulink guarantees this pointer is contiguous
            c_data = (double *) ssGetInputPortRealSignal(S, {{ zoro_port_index }});
        }
    }
    {% endif %}

    for (int zoro_i = 0; zoro_i < {{ simulink_opts.zoro_iterations }}; zoro_i++)
    {
      // preparation
      rti_phase = 1;
      ocp_nlp_solver_opts_set(nlp_config, capsule->nlp_opts, "rti_phase", &rti_phase);
      acados_status = {{ name }}_acados_solve(capsule);

      // preparation time
      ocp_nlp_get(nlp_solver, "time_tot", (void *) buffer);
      tmp_double += buffer[0];

      // After RTI prep (rti_phase=1): ERK produced per-stage A,B and (if enabled) S_p.
      // custom_update will fetch S_p via ocp_nlp_get_at_stage and add S_p Sigma_p S_p^T.
      acados_status = {{ name }}_acados_custom_update(capsule, c_data, data_len);
      if (acados_status) {
        ssSetErrorStatus(S, "acados custom_update failed (invalid zoRO payload size)");
        return;
      }

      // feedback
      rti_phase = 2;
      ocp_nlp_solver_opts_set(nlp_config, capsule->nlp_opts, "rti_phase", &rti_phase);
      acados_status = {{ name }}_acados_solve(capsule);
      // feedback time
      ocp_nlp_get(nlp_solver, "time_tot", (void *) buffer);
      tmp_double += buffer[0];
  }
  {%- else -%}
    Simulink block with custom solver template only works with SQP_RTI!
  {%- endif %}

    /* set outputs */
    double *out_ptr;
    {%- set i_output = -1 -%}{# note here i_output is 0-based #}
  {%- if dims_0.nu > 0 and simulink_opts.outputs.u0 == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_out_get(nlp_config, nlp_dims, nlp_out, 0, "u", (void *) out_ptr);
  {%- endif %}

  {%- if simulink_opts.outputs.utraj == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_get_all(nlp_solver, nlp_in, nlp_out, "u", out_ptr);
  {%- endif %}

  {% if simulink_opts.outputs.xtraj == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_get_all(nlp_solver, nlp_in, nlp_out, "x", out_ptr);
  {%- endif %}

  {% if simulink_opts.outputs.ztraj == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_get_all(nlp_solver, nlp_in, nlp_out, "z", out_ptr);
  {%- endif %}

  {% if simulink_opts.outputs.pi_all == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_get_all(nlp_solver, nlp_in, nlp_out, "pi", out_ptr);
  {%- endif %}

  {% if simulink_opts.outputs.slack_values == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_get_all(nlp_solver, nlp_in, nlp_out, "s", out_ptr);
  {%- endif %}

  {%- if simulink_opts.outputs.solver_status == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    *out_ptr = (double) acados_status;
  {%- endif %}

  {%- if simulink_opts.outputs.cost_value == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_eval_cost(nlp_solver, nlp_in, nlp_out);
    ocp_nlp_get(nlp_solver, "cost_value", (void *) out_ptr);
  {%- endif %}

  {%- if simulink_opts.outputs.KKT_residual == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    *out_ptr = (double) nlp_out->inf_norm_res;
  {%- endif %}

  {%- if simulink_opts.outputs.KKT_residuals == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});

    {%- if solver_options.nlp_solver_type == "SQP_RTI" %}
    ocp_nlp_eval_residuals(nlp_solver, nlp_in, nlp_out);
    {%- endif %}
    ocp_nlp_get(nlp_solver, "res_stat", (void *) &out_ptr[0]);
    ocp_nlp_get(nlp_solver, "res_eq", (void *) &out_ptr[1]);
    ocp_nlp_get(nlp_solver, "res_ineq", (void *) &out_ptr[2]);
    ocp_nlp_get(nlp_solver, "res_comp", (void *) &out_ptr[3]);
  {%- endif %}

  {%- if solver_options.N_horizon > 0 and simulink_opts.outputs.x1 == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_out_get(nlp_config, nlp_dims, nlp_out, 1, "x", (void *) out_ptr);
  {%- endif %}

  {%- if simulink_opts.outputs.CPU_time == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    out_ptr[0] = tmp_double;
  {%- endif -%}

  {%- if simulink_opts.outputs.CPU_time_sim == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_get(nlp_solver, "time_sim", (void *) out_ptr);
  {%- endif -%}

  {%- if simulink_opts.outputs.CPU_time_qp == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_get(nlp_solver, "time_qp", (void *) out_ptr);
  {%- endif -%}

  {%- if simulink_opts.outputs.CPU_time_lin == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_get(nlp_solver, "time_lin", (void *) out_ptr);
  {%- endif -%}

  {%- if simulink_opts.outputs.sqp_iter == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    // get sqp iter
    ocp_nlp_get(nlp_solver, "sqp_iter", (void *) &tmp_int);
    *out_ptr = (double) tmp_int;
  {%- endif %}

  {%- if simulink_opts.outputs.hpipm_lq_sum == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_get(nlp_solver, "hpipm_lq_sum", (void *) out_ptr);
  {%- endif %}

  {%- if simulink_opts.outputs.hpipm_itref_c_sum == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_get(nlp_solver, "hpipm_itref_c_sum", (void *) out_ptr);
  {%- endif %}

  {%- if simulink_opts.outputs.qp_iter_sum == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_get(nlp_solver, "qp_iter_sum", (void *) out_ptr);
  {%- endif %}

  {% if simulink_opts.outputs.parameter_traj == 1 %}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    ocp_nlp_get_all(nlp_solver, nlp_in, nlp_out, "p", (void *) out_ptr);
  {%- endif %}

  {% if simulink_opts.outputs.zoRO_Pk_matrices == 1%}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    /* Flatten all P_k (k=0..N) from custom zoRO memory into this port. */
    if ({{ name }}_acados_get_zoRO_Pk_matrices(capsule, out_ptr, {{ dims_0.nx * (solver_options.N_horizon+1) * dims_0.nx }}) != 0)
    {
        ssSetErrorStatus(S, "acados: failed to export zoRO P matrices.");
        return;
    }
  {% endif %}

  {% if simulink_opts.outputs.zoRO_K_matrices == 1%}
    {%- set i_output = i_output + 1 %}
    out_ptr = ssGetOutputPortRealSignal(S, {{ i_output }});
    if ({{ name }}_acados_get_zoRO_K_matrices(capsule, out_ptr, {{ dims_0.nu * solver_options.N_horizon * dims_0.nx }}) != 0)
    {
        ssSetErrorStatus(S, "acados: failed to export zoRO K matrices.");
        return;
    }
  {% endif %}

}

static void mdlTerminate(SimStruct *S)
{
    AcadosOcpData *ocp_data = ssGetUserData(S);
    {{ name }}_solver_capsule *capsule = ocp_data->capsule;
    double* buffer = ocp_data->buffer;

    {{ name }}_acados_free(capsule);
    {{ name }}_acados_free_capsule(capsule);
    free(buffer);
    free(ocp_data);
}


#ifdef  MATLAB_MEX_FILE
#include "simulink.c"
#else
#include "cg_sfun.h"
#endif
