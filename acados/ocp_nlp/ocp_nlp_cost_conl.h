/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */


/// \addtogroup ocp_nlp
/// @{
/// \addtogroup ocp_nlp_cost ocp_nlp_cost
/// @{
/// \addtogroup ocp_nlp_cost_conl ocp_nlp_cost_conl
/// \brief This module implements convex-over-nonlinear costs of the form
/// \f$\min_{x,u,z} \psi(y(x,u,z,p) - y_{\text{ref}}, p)\f$,


#ifndef ACADOS_OCP_NLP_OCP_NLP_COST_CONL_H_
#define ACADOS_OCP_NLP_OCP_NLP_COST_CONL_H_

#ifdef __cplusplus
extern "C" {
#endif

// blasfeo
#include "blasfeo_common.h"

// acados
#include "acados/ocp_nlp/ocp_nlp_cost_common.h"
#include "acados/utils/external_function_generic.h"
#include "acados/utils/types.h"



/************************************************
 * model
 ************************************************/

typedef struct
{
    // slack penalty has the form z^T * s + .5 * s^T * Z * s
    external_function_generic *conl_cost_fun;
    external_function_generic *conl_cost_fun_jac_hess;
    external_function_generic *conl_cost_fun_grad;  // optional: cost value and gradient wrt (u, x, z)
    struct blasfeo_dvec y_ref;
    ocp_nlp_cost_common_model *common;  ///< fields shared across cost modules
    double t; // time (always zero) to match signature of external function wrt cost integration
    int y_ref_changed;  ///< flag indicating whether y_ref has changed since preparation phase
} ocp_nlp_cost_conl_model;

//
acados_size_t ocp_nlp_cost_conl_model_calculate_size(void *config, void *dims);
//
void *ocp_nlp_cost_conl_model_assign(void *config, void *dims, void *raw_memory);
//
int ocp_nlp_cost_conl_model_set(void *config_, void *dims_, void *model_, const char *field, void *value_);



/************************************************
 * options
 ************************************************/

// NOTE: the CONL cost always uses a Gauss-Newton Hessian,
//       the "exact_hess" option is ignored (checked in ocp_nlp_cost_conl_opts_update).
typedef ocp_nlp_cost_common_opts ocp_nlp_cost_conl_opts;

//
void ocp_nlp_cost_conl_opts_update(void *config, void *dims, void *opts);



/************************************************
 * memory
 ************************************************/
typedef struct
{
    ocp_nlp_cost_common_memory *common;  ///< fields shared across cost modules
    struct blasfeo_dmat W_chol;          // cholesky factor of hessian of outer loss function
    struct blasfeo_dmat Jt_ux_tilde;     // inner Jacobian wrt ux (with algebraic elimination if nz > 0)
    struct blasfeo_dvec W_chol_diag;     // cholesky factor of hessian of outer loss function if Hessian is diagonal
    struct blasfeo_dvec y_ref_prep;      // reference from last update_qp_matrices call
    struct blasfeo_dvec outer_grad_prep; // outer loss gradient wrt residual from last update_qp_matrices call
    double outer_hess_is_diag;
} ocp_nlp_cost_conl_memory;

//
acados_size_t ocp_nlp_cost_conl_memory_calculate_size(void *config, void *dims, void *opts);
//
void *ocp_nlp_cost_conl_memory_assign(void *config, void *dims, void *opts, void *raw_memory);
//
void *ocp_nlp_cost_conl_memory_get(void *memory_, const char *field);

/************************************************
 * workspace
 ************************************************/

typedef struct
{
    struct blasfeo_dmat W;             // hessian of outer loss function
    struct blasfeo_dmat Jt_ux;         // jacobian of inner residual function
    struct blasfeo_dmat Jt_z;          // jacobian of inner residual function wrt algebraic variables
    struct blasfeo_dmat tmp_nv_ny;
    struct blasfeo_dmat tmp_nv_ny2;
    struct blasfeo_dmat S_forw_t;      // transposed forward sensitivities, (nx+nu) x nx, for integrator cost
    struct blasfeo_dvec tmp_ny;
    struct blasfeo_dvec tmp_ny2;
    struct blasfeo_dvec tmp_2ns;
    struct blasfeo_dvec tmp_nunxnz;    // cost gradient wrt (u, x, z)
} ocp_nlp_cost_conl_workspace;

//
acados_size_t ocp_nlp_cost_conl_workspace_calculate_size(void *config, void *dims, void *opts);
//
size_t ocp_nlp_cost_conl_get_external_fun_workspace_requirement(void *config_, void *dims_, void *opts_, void *model_);
//
void ocp_nlp_cost_conl_set_external_fun_workspaces(void *config_, void *dims_, void *opts_, void *model_, void *workspace_);


/************************************************
 * functions
 ************************************************/

//
void ocp_nlp_cost_conl_precompute(void *config_, void *dims_, void *model_, void *opts_, void *memory_, void *work_);
//
void ocp_nlp_cost_conl_config_initialize_default(void *config, int stage);
//
void ocp_nlp_cost_conl_initialize(void *config_, void *dims, void *model_, void *opts_, void *mem_, void *work_);
//
void ocp_nlp_cost_conl_update_qp_matrices(void *config_, void *dims, void *model_, void *opts_, void *memory_, void *work_);
//
void ocp_nlp_cost_conl_update_qp_vectors(void *config_, void *dims, void *model_, void *opts_, void *memory_, void *work_);
//
void ocp_nlp_cost_conl_compute_gradient_zero_order(void *config_, void *dims_, void *model_, void *opts_, void *memory_, void *work_);
//
void ocp_nlp_cost_conl_compute_fun(void *config_, void *dims, void *model_, void *opts_, void *memory_, void *work_);
//
void ocp_nlp_cost_conl_compute_jac_p(void *config_, void *dims, void *model_, void *opts_, void *memory_, void *work_);
//
void ocp_nlp_cost_conl_eval_grad_p(void *config_, void *dims, void *model_, void *opts_, void *memory_, void *work_, struct blasfeo_dvec *out);


#ifdef __cplusplus
} /* extern "C" */
#endif

#endif  // ACADOS_OCP_NLP_OCP_NLP_COST_CONL_H_
/// @}
/// @}
/// @}
