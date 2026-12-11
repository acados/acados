/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */


///
/// \defgroup ocp_nlp_cost ocp_nlp_cost
///

/// \addtogroup ocp_nlp_cost ocp_nlp_cost
/// @{
/// \addtogroup ocp_nlp_cost_common ocp_nlp_cost_common
/// @{

#ifndef ACADOS_OCP_NLP_OCP_NLP_COST_COMMON_H_
#define ACADOS_OCP_NLP_OCP_NLP_COST_COMMON_H_

#ifdef __cplusplus
extern "C" {
#endif

// blasfeo
#include "blasfeo_common.h"

// acados
#include "acados/utils/external_function_generic.h"
#include "acados/utils/types.h"



/************************************************
 * dims
 ************************************************/
typedef struct
{
    int nx;  // number of states
    int nz;  // number of algebraic variables
    int nu;  // number of inputs
    int ny;  // number of outputs
    int ns;  // number of slacks
    int np;
    int np_global;
} ocp_nlp_cost_dims;


acados_size_t ocp_nlp_cost_dims_calculate_size(void *config);

void *ocp_nlp_cost_dims_assign(void *config, void *raw_memory);
//
void ocp_nlp_cost_dims_set(void *config_, void *dims_, const char *field, int* value);
//
void ocp_nlp_cost_dims_get(void *config_, void *dims_, const char *field, int* value);



/************************************************
 * common model
 ************************************************/

/// structure containing model fields shared across cost modules
typedef struct
{
    external_function_generic *slack_penalty_fun_zZ;  // function
    external_function_generic *slack_penalty_hess_s_p;  // Jacobian of slack stationarity wrt p_global
    external_function_generic *slack_penalty_fun_zZ_adj_p;  // adjoint slack stationarity contribution wrt p_global
    external_function_generic *slack_penalty_fun_grad_p;  // gradient of slack penalty value wrt p_global

    struct blasfeo_dvec Z_usr;          ///< user-provided diagonal Hessian of slacks (lower and upper)
    struct blasfeo_dvec z_usr;          ///< user-provided gradient of slacks (lower and upper)
    struct blasfeo_dvec Z_nlp;          ///< NLP-adjusted diagonal Hessian of slacks (lower and upper)
    struct blasfeo_dvec z_nlp;          ///< NLP-adjusted gradient of slacks (lower and upper)
    double scaling;                     ///< cost scaling factor
} ocp_nlp_cost_common_model;

//
acados_size_t ocp_nlp_cost_common_model_calculate_size(ocp_nlp_cost_dims* dims);
//
ocp_nlp_cost_common_model *ocp_nlp_cost_common_model_assign(ocp_nlp_cost_dims* dims, char **c_ptr);
//
int ocp_nlp_cost_common_model_set(ocp_nlp_cost_dims *dims, ocp_nlp_cost_common_model *model, const char *field, void *value_);
//
int ocp_nlp_cost_common_model_get(ocp_nlp_cost_dims *dims, ocp_nlp_cost_common_model *model, const char *field, void *value_);
//


/************************************************
 * cost capsule
 ************************************************/

/// bundles the pointers of a cost module, so that other modules
/// (e.g. dynamics/integrator) can access the cost module via a single pointer.
/// Filled in the precompute function of the cost modules.
typedef struct
{
    void *config;
    void *dims;
    void *model;
    void *opts;
    void *memory;
    void *work;
} ocp_nlp_cost_capsule;



/************************************************
 * common memory
 ************************************************/

/// structure containing memory fields shared across cost modules
typedef struct
{
    ocp_nlp_cost_capsule *capsule;      ///< capsule bundling the module pointers, filled in precompute
    struct blasfeo_dvec grad;           ///< gradient of cost function
    struct blasfeo_dvec *ux;            ///< pointer to ux in nlp_out
    struct blasfeo_dvec *z_alg;         ///< pointer to z in sim_out
    struct blasfeo_dmat *dzdux_tran;    ///< pointer to sensitivity of z wrt ux in sim_out
    struct blasfeo_dmat *RSQrq;         ///< pointer to RSQrq in qp_in
    struct blasfeo_dvec *Z;             ///< pointer to Z in qp_in
    struct blasfeo_dvec *orphan_mask;   ///< pointer to orphan_mask in NLP memory
    struct blasfeo_dvec *seed_ux;    // pointer
    struct blasfeo_dmat *jac_lag_stat_p_global;    // pointer to jacobian of stationarity condition wrt parameters
    struct blasfeo_dvec *adj_lag_p_global;    // pointer to OCP adjoint wrt parameters
    double fun;                         ///< value of the cost function
    double fun_slacks_only;             ///< value of the slack costs
} ocp_nlp_cost_common_memory;

//
acados_size_t ocp_nlp_cost_common_memory_calculate_size(ocp_nlp_cost_dims *dims);
//
ocp_nlp_cost_common_memory *ocp_nlp_cost_common_memory_assign(ocp_nlp_cost_dims *dims, char **c_ptr);
//
double *ocp_nlp_cost_common_memory_get_fun_ptr(ocp_nlp_cost_common_memory *memory);
//
struct blasfeo_dvec *ocp_nlp_cost_common_memory_get_grad_ptr(ocp_nlp_cost_common_memory *memory);
//
int ocp_nlp_cost_common_memory_set(ocp_nlp_cost_common_memory *memory, const char *field, void *value);
//
// returns pointer to the requested field if it is handled by the common memory, NULL if the field is not available.
void *ocp_nlp_cost_common_memory_get(ocp_nlp_cost_common_memory *memory, const char *field);


/************************************************
 * options
 ************************************************/

/// structure containing the options shared across cost modules
typedef struct
{
    int compute_hess;                   ///< if > 0, compute a Hessian approximation of cost (can only be turned off for LLS)
    int exact_hess;                     ///< if > 0, compute exact Hessian instead of Gauss-Newton approximation
    int use_numerical_hessian;          ///< > 0 indicating custom Hessian is used instead of CasADi evaluation (external cost)
    int integrator_cost;                ///< > 0 indicating that cost is propagated within integrator instead of cost module, only add slack contributions
    int with_solution_sens_wrt_params_forw;  ///< > 0 indicating that forward solution sensitivities wrt params can be computed (external cost)
    int with_solution_sens_wrt_params_adj;   ///< > 0 indicating that adjoint solution sensitivities wrt params can be computed (external cost)
    int add_hess_contribution;          ///< if > 0, add Hessian contribution to existing Hessian instead of overwriting it
} ocp_nlp_cost_common_opts;

//
acados_size_t ocp_nlp_cost_common_opts_calculate_size(void *config, void *dims);
//
void *ocp_nlp_cost_common_opts_assign(void *config, void *dims, void *raw_memory);
//
void ocp_nlp_cost_common_opts_initialize_default(void *config, void *dims, void *opts);
//
void ocp_nlp_cost_common_opts_set(void *config, void *opts, const char *field, void *value);
//
void ocp_nlp_cost_common_opts_get(void *config, void *opts, const char *field, void *value);



/************************************************
 * config
 ************************************************/

typedef struct
{
    acados_size_t (*dims_calculate_size)(void *config);
    void *(*dims_assign)(void *config, void *raw_memory);
    void (*dims_set)(void *config_, void *dims_, const char *field, int *value);
    void (*dims_get)(void *config_, void *dims_, const char *field, int *value);
    acados_size_t (*model_calculate_size)(void *config, void *dims);
    void *(*model_assign)(void *config, void *dims, void *raw_memory);
    int (*model_set)(void *config_, void *dims_, void *model_, const char *field, void *value_);
    int (*model_get)(void *config_, void *dims_, void *model_, const char *field, void *value_);
    acados_size_t (*opts_calculate_size)(void *config, void *dims);
    void *(*opts_assign)(void *config, void *dims, void *raw_memory);
    void (*opts_initialize_default)(void *config, void *dims, void *opts);
    void (*opts_update)(void *config, void *dims, void *opts);
    void (*opts_set)(void *config, void *opts, const char *field, void *value);
    void (*opts_get)(void *config, void *opts, const char *field, void *value);
    acados_size_t (*memory_calculate_size)(void *config, void *dims, void *opts);
    void *(*memory_get)(void *memory_, const char *field);
    void (*memory_set)(void *config_, void *dims_, void *memory_, const char *field, void *value);
    void *(*memory_assign)(void *config, void *dims, void *opts, void *raw_memory);
    acados_size_t (*workspace_calculate_size)(void *config, void *dims, void *opts);
    acados_size_t (*get_external_fun_workspace_requirement)(void *config, void *dims, void *opts_, void *in);
    void (*set_external_fun_workspaces)(void *config, void *dims, void *opts_, void *in, void *work_);
    void (*initialize)(void *config_, void *dims, void *model_, void *opts_, void *mem_, void *work_);

    // computes the function value, gradient and hessian (approximation) of the cost function
    void (*update_qp_matrices)(void *config_, void *dims, void *model_, void *opts_, void *mem_, void *work_);
    // updates the gradient after a change of y_ref since the last call to update_qp_matrices,
    // e.g. between the RTI preparation and feedback phase; NULL if not supported
    void (*update_qp_vectors)(void *config_, void *dims, void *model_, void *opts_, void *mem_, void *work_);
    // computes the cost function value only (e.g. for globalization)
    void (*compute_fun)(void *config_, void *dims, void *model_, void *opts_, void *mem_, void *work_);

    /* for cost integration */
    // NOTE: slack contribution and scaling in separate call to update_matrices or compute_fun, called after add_integrator*
    // adds the contribution of one point within integrator to fun, grad, hess, weight is typically b_vec[ii] / num_steps.
    void (*add_integrator_stage_cost_grad_hess)(void *cost_capsule, struct blasfeo_dvec *xt, double *u,
            struct blasfeo_dvec_args *z_alg, struct blasfeo_dmat *S_forw_stage, double t_current,
            double weight, struct blasfeo_dmat *cost_hess);
    // adds the contribution of one point within integrator to fun.
    void (*add_integrator_stage_cost)(void *cost_capsule, struct blasfeo_dvec *xt, double *u,
            struct blasfeo_dvec_args *z_alg, double t_current, double weight);
    // computes the cost jacobian wrt parameters (intended for solution sensitivities)
    void (*compute_jac_p)(void *config_, void *dims, void *model_, void *opts_, void *mem_, void *work_);
    void (*compute_adj_sol_sens_pdiff)(void *config_, void *dims, void *model_, void *opts_, void *mem_, void *work_);
    void (*eval_grad_p)(void *config_, void *dim, void* model, void *opts, void *mem, void *work, struct blasfeo_dvec *out);
    void (*compute_gradient)(void *config_, void *dims, void *model_, void *opts_, void *mem_, void *work_);
    void (*config_initialize_default)(void *config, int stage);
    void (*precompute)(void *config_, void *dims_, void *model_, void *opts_, void *memory_, void *work_);
    // stage information
    int stage;
} ocp_nlp_cost_config;

//
acados_size_t ocp_nlp_cost_config_calculate_size();
//
ocp_nlp_cost_config *ocp_nlp_cost_config_assign(void *raw_memory);


/* common functionality */
void ocp_nlp_cost_common_initialize(ocp_nlp_cost_dims *dims, ocp_nlp_cost_common_model *model, ocp_nlp_cost_common_memory *memory);
void cost_common_add_slack_contributions_to_fun_and_scale(ocp_nlp_cost_dims *dims, ocp_nlp_cost_common_model *model, ocp_nlp_cost_common_memory *memory, struct blasfeo_dvec *tmp_2ns);
void cost_common_update_gradient_with_slacks_and_scale(ocp_nlp_cost_dims *dims, ocp_nlp_cost_common_model *model, ocp_nlp_cost_common_memory *memory);
void ocp_nlp_cost_common_compute_jac_p(ocp_nlp_cost_dims *dims, ocp_nlp_cost_common_model *model, ocp_nlp_cost_common_memory *memory);
void ocp_nlp_cost_common_eval_grad_p(ocp_nlp_cost_dims *dims, ocp_nlp_cost_common_model *model,
                                    ocp_nlp_cost_common_memory *memory, struct blasfeo_dvec *tmp_2ns,
                                    struct blasfeo_dvec *out);
void ocp_nlp_cost_common_compute_adj_sol_sens_pdiff(ocp_nlp_cost_dims *dims, ocp_nlp_cost_common_model *model, ocp_nlp_cost_common_memory *memory,
                                                    struct blasfeo_dvec *tmp_2ns, struct blasfeo_dvec *adj_p);
// fills the cost capsule in the common cost memory with the module pointers.
// common_memory is the common memory of the calling cost module.
void ocp_nlp_cost_common_fill_capsule(ocp_nlp_cost_common_memory *common_memory, void *config_, void *dims_, void *model_, void *opts_, void *memory_, void *work_);


#ifdef __cplusplus
} /* extern "C" */
#endif

#endif  // ACADOS_OCP_NLP_OCP_NLP_COST_COMMON_H_
/// @}
/// @}
