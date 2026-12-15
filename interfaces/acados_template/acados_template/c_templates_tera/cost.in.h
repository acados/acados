/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#ifndef {{ model.name }}_COST
#define {{ model.name }}_COST

#ifdef __cplusplus
extern "C" {
#endif

{% import "common/casadi_declarations.in.h" as casadi %}

{% if model.has_slack_cost_expr.initial %}
{{ casadi::casadi(name=model.name ~ "_cost_slack_penalty_fun_zZ_0") }}
{% if code_gen_options.with_solution_sens_wrt_params_forw %}
{{ casadi::casadi(name=model.name ~ "_cost_slack_penalty_hess_s_p_0") }}
{% endif %}
{% if code_gen_options.with_solution_sens_wrt_params_adj %}
{{ casadi::casadi(name=model.name ~ "_cost_slack_penalty_fun_zZ_adj_p_0") }}
{% endif %}
{% if code_gen_options.with_value_sens_wrt_params %}
{{ casadi::casadi(name=model.name ~ "_cost_slack_penalty_fun_grad_p_0") }}
{% endif %}
{% endif %}

{% if model.has_slack_cost_expr.path %}
{{ casadi::casadi(name=model.name ~ "_cost_slack_penalty_fun_zZ") }}
{% if code_gen_options.with_solution_sens_wrt_params_forw %}
{{ casadi::casadi(name=model.name ~ "_cost_slack_penalty_hess_s_p") }}
{% endif %}
{% if code_gen_options.with_solution_sens_wrt_params_adj %}
{{ casadi::casadi(name=model.name ~ "_cost_slack_penalty_fun_zZ_adj_p") }}
{% endif %}
{% if code_gen_options.with_value_sens_wrt_params %}
{{ casadi::casadi(name=model.name ~ "_cost_slack_penalty_fun_grad_p") }}
{% endif %}
{% endif %}

{% if model.has_slack_cost_expr.terminal %}
{{ casadi::casadi(name=model.name ~ "_cost_slack_penalty_fun_zZ_e") }}
{% if code_gen_options.with_solution_sens_wrt_params_forw %}
{{ casadi::casadi(name=model.name ~ "_cost_slack_penalty_hess_s_p_e") }}
{% endif %}
{% if code_gen_options.with_solution_sens_wrt_params_adj %}
{{ casadi::casadi(name=model.name ~ "_cost_slack_penalty_fun_zZ_adj_p_e") }}
{% endif %}
{% if code_gen_options.with_value_sens_wrt_params %}
{{ casadi::casadi(name=model.name ~ "_cost_slack_penalty_fun_grad_p_e") }}
{% endif %}
{% endif %}

// Cost at initial shooting node
{% if cost.cost_type_0 == "NONLINEAR_LS" %}
{{ casadi::casadi(name=model.name ~ "_cost_y_0_fun") }}
{{ casadi::casadi(name=model.name ~ "_cost_y_0_fun_jac_ut_xt") }}
{% if solver_options.hessian_approx == "EXACT" and solver_options.exact_hess_cost == 1 %}
{{ casadi::casadi(name=model.name ~ "_cost_y_0_hess") }}
{% endif %}
{% elif cost.cost_type_0 == "CONVEX_OVER_NONLINEAR" %}
{{ casadi::casadi(name=model.name ~ "_conl_cost_0_fun") }}
{{ casadi::casadi(name=model.name ~ "_conl_cost_0_fun_jac_hess") }}
{% elif cost.cost_type_0 == "EXTERNAL" %}
{% if cost.cost_ext_fun_type_0 == "casadi" %}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_0_fun") }}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_0_fun_jac_hess") }}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_0_fun_jac") }}
{% if code_gen_options.with_solution_sens_wrt_params_forw %}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_0_hess_xu_p") }}
{% endif %}
{% if code_gen_options.with_solution_sens_wrt_params_adj %}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_0_adj_ux_pdiff") }}
{% endif %}
{% if code_gen_options.with_value_sens_wrt_params %}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_0_grad_p") }}
{% endif %}
{% else %}
{{ casadi::external(name=cost.cost_function_ext_cost_0) }}
{% endif %}
{% endif %}

// Cost at path shooting node
{% if cost.cost_type == "NONLINEAR_LS" %}
{{ casadi::casadi(name=model.name ~ "_cost_y_fun") }}
{{ casadi::casadi(name=model.name ~ "_cost_y_fun_jac_ut_xt") }}
{% if solver_options.hessian_approx == "EXACT" and solver_options.exact_hess_cost == 1 %}
{{ casadi::casadi(name=model.name ~ "_cost_y_hess") }}
{% endif %}
{% elif cost.cost_type == "CONVEX_OVER_NONLINEAR" %}
{{ casadi::casadi(name=model.name ~ "_conl_cost_fun") }}
{{ casadi::casadi(name=model.name ~ "_conl_cost_fun_jac_hess") }}
{% elif cost.cost_type == "EXTERNAL" %}
{% if cost.cost_ext_fun_type == "casadi" %}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_fun") }}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_fun_jac_hess") }}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_fun_jac") }}
{% if code_gen_options.with_solution_sens_wrt_params_forw %}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_hess_xu_p") }}
{% endif %}
{% if code_gen_options.with_solution_sens_wrt_params_adj %}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_adj_ux_pdiff") }}
{% endif %}
{% if code_gen_options.with_value_sens_wrt_params %}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_grad_p") }}
{% endif %}
{% else %}
{{ casadi::external(name=cost.cost_function_ext_cost) }}
{% endif %}
{% endif %}

// Cost at terminal shooting node
{% if cost.cost_type_e == "NONLINEAR_LS" %}
{{ casadi::casadi(name=model.name ~ "_cost_y_e_fun") }}
{{ casadi::casadi(name=model.name ~ "_cost_y_e_fun_jac_ut_xt") }}
{% if solver_options.hessian_approx == "EXACT" and solver_options.exact_hess_cost == 1 %}
{{ casadi::casadi(name=model.name ~ "_cost_y_e_hess") }}
{% endif %}
{% elif cost.cost_type_e == "CONVEX_OVER_NONLINEAR" %}
{{ casadi::casadi(name=model.name ~ "_conl_cost_e_fun") }}
{{ casadi::casadi(name=model.name ~ "_conl_cost_e_fun_jac_hess") }}
{% elif cost.cost_type_e == "EXTERNAL" %}
{% if cost.cost_ext_fun_type_e == "casadi" %}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_e_fun") }}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_e_fun_jac_hess") }}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_e_fun_jac") }}
{% if code_gen_options.with_solution_sens_wrt_params_forw %}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_e_hess_xu_p") }}
{% endif %}
{% if code_gen_options.with_solution_sens_wrt_params_adj %}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_e_adj_ux_pdiff") }}
{% endif %}
{% if code_gen_options.with_value_sens_wrt_params %}
{{ casadi::casadi(name=model.name ~ "_cost_ext_cost_e_grad_p") }}
{% endif %}
{% else %}
{{ casadi::external(name=cost.cost_function_ext_cost_e) }}
{% endif %}
{% endif %}

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif  // {{ model.name }}_COST
