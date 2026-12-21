{% import "common/casadi_declarations.in.h" as casadi %}
/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#ifndef {{ model.name }}_MODEL
#define {{ model.name }}_MODEL

#ifdef __cplusplus
extern "C" {
#endif

{%- if solver_options.hessian_approx %}
    {%- set hessian_approx = solver_options.hessian_approx %}
{%- elif solver_options.sens_hess %}
    {%- set hessian_approx = "EXACT" %}
{%- else %}
    {%- set hessian_approx = "GAUSS_NEWTON" %}
{%- endif %}

{% if solver_options.integrator_type is starting_with("IRK") or solver_options.integrator_type == "LIFTED_IRK" %}
{% if model.dyn_ext_fun_type == "casadi" %}
{{ casadi::casadi(name=model.name ~ "_impl_dae_fun") }}
{{ casadi::casadi(name=model.name ~ "_impl_dae_fun_jac_x_xdot_z") }}
{{ casadi::casadi(name=model.name ~ "_impl_dae_jac_x_xdot_u_z") }}
{{ casadi::casadi(name=model.name ~ "_impl_dae_fun_jac_x_xdot_u") }}
{% if code_gen_options.sens_forw_p %}
{{ casadi::casadi(name=model.name ~ "_impl_dae_jac_p") }}
{% endif %}
{% if hessian_approx == "EXACT" %}
{{ casadi::casadi(name=model.name ~ "_impl_dae_hess") }}
{% endif %}
{% else %}
{% if hessian_approx == "EXACT" %}
{{ casadi::external(name=model.dyn_impl_dae_hess) }}
{% endif %}
{{ casadi::external(name=model.dyn_impl_dae_fun_jac) }}
{{ casadi::external(name=model.dyn_impl_dae_jac) }}
{{ casadi::external(name=model.dyn_impl_dae_fun) }}
{% endif %}

{% elif solver_options.integrator_type == "GNSF" or (solver_options.integrator_type == "GNSF_WITH_DISCRETE" and dims.nx_cont > 0) %}
{% if model.gnsf_model.purely_linear != 1 %}
{{ casadi::casadi(name=model.name ~ "_gnsf_phi_fun", scalar_type="double") }}
{{ casadi::casadi(name=model.name ~ "_gnsf_phi_fun_jac_y", scalar_type="double") }}
{{ casadi::casadi(name=model.name ~ "_gnsf_phi_jac_y_uhat", scalar_type="double") }}
{% if model.gnsf_model.nontrivial_f_LO == 1 %}
{{ casadi::casadi(name=model.name ~ "_gnsf_f_lo_fun_jac_x1k1uz", scalar_type="double") }}
{% endif %}
{% endif %}
{{ casadi::casadi(name=model.name ~ "_gnsf_get_matrices_fun", scalar_type="double") }}

{% elif solver_options.integrator_type is starting_with("ERK") %}
{{ casadi::casadi(name=model.name ~ "_expl_ode_fun") }}
{{ casadi::casadi(name=model.name ~ "_expl_vde_forw") }}
{% if code_gen_options.sens_forw_p %}
{{ casadi::casadi(name=model.name ~ "_expl_vde_forw_p") }}
{% endif %}
{{ casadi::casadi(name=model.name ~ "_expl_vde_adj") }}
{% if hessian_approx == "EXACT" %}
{{ casadi::casadi(name=model.name ~ "_expl_ode_hess") }}
{% endif %}
{% endif %}

{% if solver_options.integrator_type in ["DISCRETE", "IRK_WITH_DISCRETE", "GNSF_WITH_DISCRETE"] and dims.nx_discr > 0 %}
{% if model.dyn_ext_fun_type == "casadi" %}
{{ casadi::casadi(name=model.name ~ "_dyn_disc_phi_fun") }}
{{ casadi::casadi(name=model.name ~ "_dyn_disc_phi_fun_jac") }}
{% if code_gen_options.with_solution_sens_wrt_params_forw %}
{{ casadi::casadi(name=model.name ~ "_dyn_disc_phi_jac_p_hess_xu_p") }}
{% endif %}
{% if code_gen_options.with_solution_sens_wrt_params_adj %}
{{ casadi::casadi(name=model.name ~ "_dyn_disc_phi_hess_ux_pdiff_adj_pdiff") }}
{% endif %}
{% if code_gen_options.with_value_sens_wrt_params %}
{{ casadi::casadi(name=model.name ~ "_dyn_disc_phi_adj_p") }}
{% endif %}
{% if hessian_approx == "EXACT" %}
{{ casadi::casadi(name=model.name ~ "_dyn_disc_phi_fun_jac_hess") }}
{% endif %}
{% else %}
{% if hessian_approx == "EXACT" %}
{{ casadi::external(name=model.dyn_disc_fun_jac_hess) }}
{% endif %}
{{ casadi::external(name=model.dyn_disc_fun_jac) }}
{% if code_gen_options.with_solution_sens_wrt_params_forw %}
{{ casadi::external(name=model.dyn_disc_params_jac) }}
{% endif %}
{{ casadi::external(name=model.dyn_disc_fun) }}
{% endif %}
{% endif %}

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif  // {{ model.name }}_MODEL
