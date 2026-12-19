/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#ifndef {{ model.name }}_CONSTRAINTS
#define {{ model.name }}_CONSTRAINTS

#ifdef __cplusplus
extern "C" {
#endif

{% import "common/casadi_declarations.in.h" as casadi %}

{% if dims.nphi > 0 %}
{{ casadi::casadi(name=model.name ~ "_phi_constraint_fun") }}
{{ casadi::casadi(name=model.name ~ "_phi_constraint_fun_jac_hess") }}
{% endif %}

{% if dims.nphi_e > 0 %}
{{ casadi::casadi(name=model.name ~ "_phi_e_constraint_fun") }}
{{ casadi::casadi(name=model.name ~ "_phi_e_constraint_fun_jac_hess") }}
{% endif %}

{% if dims.nphi_0 > 0 %}
{{ casadi::casadi(name=model.name ~ "_phi_0_constraint_fun") }}
{{ casadi::casadi(name=model.name ~ "_phi_0_constraint_fun_jac_hess") }}
{% endif %}

{% if dims.nh > 0 %}
{{ casadi::casadi(name=model.name ~ "_constr_h_fun_jac_uxt_zt") }}
{{ casadi::casadi(name=model.name ~ "_constr_h_fun") }}
{% if code_gen_options.with_solution_sens_wrt_params_forw %}
{{ casadi::casadi(name=model.name ~ "_constr_h_jac_p_hess_xu_p") }}
{% endif %}
{% if code_gen_options.with_solution_sens_wrt_params_adj %}
{{ casadi::casadi(name=model.name ~ "_constr_h_hess_ux_pdiff_adj_pdiff") }}
{% endif %}
{% if code_gen_options.with_value_sens_wrt_params %}
{{ casadi::casadi(name=model.name ~ "_constr_h_adj_p") }}
{% endif %}
{% if solver_options.hessian_approx == "EXACT" and solver_options.exact_hess_constr == 1 %}
{{ casadi::casadi(name=model.name ~ "_constr_h_fun_jac_uxt_zt_hess") }}
{% endif %}
{% endif %}

{% if dims.nh_0 > 0 %}
{{ casadi::casadi(name=model.name ~ "_constr_h_0_fun_jac_uxt_zt") }}
{{ casadi::casadi(name=model.name ~ "_constr_h_0_fun") }}
{% if code_gen_options.with_solution_sens_wrt_params_forw %}
{{ casadi::casadi(name=model.name ~ "_constr_h_0_jac_p_hess_xu_p") }}
{% endif %}
{% if code_gen_options.with_solution_sens_wrt_params_adj %}
{{ casadi::casadi(name=model.name ~ "_constr_h_0_hess_ux_pdiff_adj_pdiff") }}
{% endif %}
{% if code_gen_options.with_value_sens_wrt_params %}
{{ casadi::casadi(name=model.name ~ "_constr_h_0_adj_p") }}
{% endif %}
{% if solver_options.hessian_approx == "EXACT" and solver_options.exact_hess_constr == 1 %}
{{ casadi::casadi(name=model.name ~ "_constr_h_0_fun_jac_uxt_zt_hess") }}
{% endif %}
{% endif %}

{% if dims.nh_e > 0 %}
{{ casadi::casadi(name=model.name ~ "_constr_h_e_fun_jac_uxt_zt") }}
{{ casadi::casadi(name=model.name ~ "_constr_h_e_fun") }}
{% if code_gen_options.with_solution_sens_wrt_params_forw %}
{{ casadi::casadi(name=model.name ~ "_constr_h_e_jac_p_hess_xu_p") }}
{% endif %}
{% if code_gen_options.with_solution_sens_wrt_params_adj %}
{{ casadi::casadi(name=model.name ~ "_constr_h_e_hess_ux_pdiff_adj_pdiff") }}
{% endif %}
{% if code_gen_options.with_value_sens_wrt_params %}
{{ casadi::casadi(name=model.name ~ "_constr_h_e_adj_p") }}
{% endif %}
{% if solver_options.hessian_approx == "EXACT" and solver_options.exact_hess_constr == 1 %}
{{ casadi::casadi(name=model.name ~ "_constr_h_e_fun_jac_uxt_zt_hess") }}
{% endif %}
{% endif %}

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif  // {{ model.name }}_CONSTRAINTS
