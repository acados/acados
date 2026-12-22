/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */


#include "acados/ocp_nlp/ocp_nlp_cost_conl.h"
#include "acados/ocp_nlp/ocp_nlp_cost_common.h"

#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// blasfeo
#include "blasfeo_d_aux.h"
#include "blasfeo_d_blas.h"
#include "blasfeo_common.h"
// acados
#include "acados/utils/mem.h"



/************************************************
 * model
 ************************************************/

acados_size_t ocp_nlp_cost_conl_model_calculate_size(void *config_, void *dims_)
{
    ocp_nlp_cost_dims *dims = dims_;

    int ny = dims->ny;

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_cost_conl_model);

    size += 64;  // blasfeo_mem align

    size += 1 * blasfeo_memsize_dvec(ny);      // y_ref
    size += ocp_nlp_cost_common_model_calculate_size(dims);  // common

    return size;
}



void *ocp_nlp_cost_conl_model_assign(void *config_, void *dims_, void *raw_memory)
{
    ocp_nlp_cost_dims *dims = dims_;

    char *c_ptr = (char *) raw_memory;

    int ny = dims->ny;

    // struct
    ocp_nlp_cost_conl_model *model = (ocp_nlp_cost_conl_model *) c_ptr;
    c_ptr += sizeof(ocp_nlp_cost_conl_model);

    // blasfeo_mem align
    align_char_to(64, &c_ptr);

    // y_ref
    assign_and_advance_blasfeo_dvec_mem(ny, &model->y_ref, &c_ptr);
    blasfeo_dvecse(ny, 0.0, &model->y_ref, 0);

    // common
    model->common = ocp_nlp_cost_common_model_assign(dims, &c_ptr);

    // default initialization
    model->t = 0.0;
    model->y_ref_changed = 0;
    model->conl_cost_fun = NULL;
    model->conl_cost_fun_jac_hess = NULL;
    model->conl_cost_fun_grad = NULL;

    // assert
    assert((char *) raw_memory + ocp_nlp_cost_conl_model_calculate_size(config_, dims) >= c_ptr);

    return model;
}



int ocp_nlp_cost_conl_model_set(void *config_, void *dims_, void *model_,
                                         const char *field, void *value_)
{
    int status = ACADOS_SUCCESS;

    if ( !config_ || !dims_ || !model_ || !value_ )
    {
        printf("ocp_nlp_cost_conl_model_set: got NULL pointer \n");
        exit(1);
    }

    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_conl_model *model = model_;

    int ny = dims->ny;

    if (!strcmp(field, "y_ref") || !strcmp(field, "yref"))
    {
        double *y_ref = (double *) value_;
        blasfeo_pack_dvec(ny, y_ref, 1, &model->y_ref, 0);
        model->y_ref_changed = 1;
    }
    else if (!strcmp(field, "conl_cost_fun_jac_hess"))
    {
        model->conl_cost_fun_jac_hess = (external_function_generic *) value_;
    }
    else if (!strcmp(field, "conl_cost_fun_grad"))
    {
        model->conl_cost_fun_grad = (external_function_generic *) value_;
    }
    else if (!strcmp(field, "conl_cost_fun"))
    {
        model->conl_cost_fun = (external_function_generic *) value_;
    }
    else if (ocp_nlp_cost_common_model_set(dims, model->common, field, value_))
    {
        // common delegation
    }
    else
    {
        printf("\nerror: field %s not available in ocp_nlp_cost_conl_model_set\n", field);
        exit(1);
    }
    return status;
}


int ocp_nlp_cost_conl_model_get(void *config_, void *dims_, void *model_,
                                         const char *field, void *value_)
{
    int status = ACADOS_SUCCESS;

    if ( !config_ || !dims_ || !model_ || !value_ )
    {
        printf("ocp_nlp_cost_conl_model_get: got NULL pointer \n");
        exit(1);
    }

    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_conl_model *model = model_;

    int ny = dims->ny;

    double * value = (double *) value_;

    if (!strcmp(field, "y_ref") || !strcmp(field, "yref"))
    {
        blasfeo_unpack_dvec(ny, &model->y_ref, 0, value, 1);
    }
    else if (ocp_nlp_cost_common_model_get(dims, model->common, field, value_))
    {
        // Zl, Zu, zl, zu, scaling handled by common getter
    }
    else
    {
        printf("\nerror: field %s not available in ocp_nlp_cost_conl_model_get\n", field);
        exit(1);
    }
    return status;
}

/************************************************
 * options
 ************************************************/
void ocp_nlp_cost_conl_opts_update(void *config_, void *dims_, void *opts_)
{
    // NOTE: the CONL cost always uses a Gauss-Newton Hessian
    // ignore "exact_hess" option

    return;
}



/************************************************
 * memory
 ************************************************/

acados_size_t ocp_nlp_cost_conl_memory_calculate_size(void *config_, void *dims_, void *opts_)
{
    ocp_nlp_cost_dims *dims = dims_;

    // extract dims
    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_cost_conl_memory);

    size += ocp_nlp_cost_common_memory_calculate_size(dims);
    size += 64;  // blasfeo_mem align

    size += 1 * blasfeo_memsize_dmat(ny, ny);            // W_chol
    size += 1 * blasfeo_memsize_dmat(nu + nx, ny);       // Jt_ux_tilde
    size += 1 * blasfeo_memsize_dvec(ny);                // W_chol_diag
    size += 1 * blasfeo_memsize_dvec(ny);                // y_ref_prep
    size += 1 * blasfeo_memsize_dvec(ny);                // outer_grad_prep

    return size;
}



void *ocp_nlp_cost_conl_memory_assign(void *config_, void *dims_, void *opts_, void *raw_memory)
{
    ocp_nlp_cost_dims *dims = dims_;

    char *c_ptr = (char *) raw_memory;

    // extract dims
    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;

    // struct
    ocp_nlp_cost_conl_memory *memory = (ocp_nlp_cost_conl_memory *) c_ptr;
    c_ptr += sizeof(ocp_nlp_cost_conl_memory);

    // blasfeo_mem align
    align_char_to(64, &c_ptr);

    // W_chol
    assign_and_advance_blasfeo_dmat_mem(ny, ny, &memory->W_chol, &c_ptr);

    // Jt_ux_tilde
    assign_and_advance_blasfeo_dmat_mem(nu + nx, ny, &memory->Jt_ux_tilde, &c_ptr);

    // W_chol_diag
    assign_and_advance_blasfeo_dvec_mem(ny, &memory->W_chol_diag, &c_ptr);

    // y_ref_prep
    assign_and_advance_blasfeo_dvec_mem(ny, &memory->y_ref_prep, &c_ptr);
    blasfeo_dvecse(ny, 0.0, &memory->y_ref_prep, 0);

    // outer_grad_prep
    assign_and_advance_blasfeo_dvec_mem(ny, &memory->outer_grad_prep, &c_ptr);
    blasfeo_dvecse(ny, 0.0, &memory->outer_grad_prep, 0);

    memory->outer_hess_is_diag = 0.0;

    // common
    memory->common = ocp_nlp_cost_common_memory_assign(dims, &c_ptr);

    assert((char *) raw_memory + ocp_nlp_cost_conl_memory_calculate_size(config_, dims, opts_) >=
           c_ptr);

    return memory;
}



void *ocp_nlp_cost_conl_memory_get(void *memory_, const char *field)
{
    ocp_nlp_cost_conl_memory *memory = memory_;

    void *out = ocp_nlp_cost_common_memory_get(memory->common, field);
    if (out)
    {
        return out;
    }
    else
    {
        printf("\nerror: field %s not available in ocp_nlp_cost_conl_memory_get\n", field);
        exit(1);
    }
}



void ocp_nlp_cost_conl_memory_set(void *config_, void *dims_, void *memory_, const char *field, void *value)
{
    ocp_nlp_cost_conl_memory *memory = memory_;

    if (!ocp_nlp_cost_common_memory_set(memory->common, field, value))
    {
        printf("\nerror: field %s not available in ocp_nlp_cost_conl_memory_set\n", field);
        exit(1);
    }
}



/************************************************
 * workspace
 ************************************************/

acados_size_t ocp_nlp_cost_conl_workspace_calculate_size(void *config_, void *dims_, void *opts_)
{
    ocp_nlp_cost_dims *dims = dims_;

    // extract dims
    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;
    int ny = dims->ny;
    int ns = dims->ns;

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_cost_conl_workspace);

    size += 1 * blasfeo_memsize_dmat(ny, ny);            // W
    size += 1 * blasfeo_memsize_dmat(nu + nx, ny);       // Jt_ux
    size += 1 * blasfeo_memsize_dmat(nz, ny);            // Jt_z
    size += 1 * blasfeo_memsize_dmat(nu + nx, ny);       // tmp_nv_ny
    size += 1 * blasfeo_memsize_dmat(nu + nx, ny);       // tmp_nv_ny2
    size += 1 * blasfeo_memsize_dmat(nx + nu, nx);       // S_forw_t
    size += 1 * blasfeo_memsize_dvec(ny);                // tmp_ny
    size += 1 * blasfeo_memsize_dvec(ny);                // tmp_ny2
    size += 1 * blasfeo_memsize_dvec(2*ns);              // tmp_2ns
    size += 1 * blasfeo_memsize_dvec(nu + nx + nz);      // tmp_nunxnz

    size += 64;  // blasfeo_mem align

    return size;
}



static void ocp_nlp_cost_conl_cast_workspace(void *config_, void *dims_, void *opts_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_conl_workspace *work = work_;

    // extract dims
    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;
    int ny = dims->ny;
    int ns = dims->ns;

    char *c_ptr = (char *) work_;
    c_ptr += sizeof(ocp_nlp_cost_conl_workspace);

    // blasfeo_mem align
    align_char_to(64, &c_ptr);

    // W
    assign_and_advance_blasfeo_dmat_mem(ny, ny, &work->W, &c_ptr);

    // Jt_ux
    assign_and_advance_blasfeo_dmat_mem(nu + nx, ny, &work->Jt_ux, &c_ptr);

    // Jt_z
    assign_and_advance_blasfeo_dmat_mem(nz, ny, &work->Jt_z, &c_ptr);

    // tmp_nv_ny
    assign_and_advance_blasfeo_dmat_mem(nu + nx, ny, &work->tmp_nv_ny, &c_ptr);

    // tmp_nv_ny2
    assign_and_advance_blasfeo_dmat_mem(nu + nx, ny, &work->tmp_nv_ny2, &c_ptr);

    // S_forw_t
    assign_and_advance_blasfeo_dmat_mem(nx + nu, nx, &work->S_forw_t, &c_ptr);

    // tmp_ny
    assign_and_advance_blasfeo_dvec_mem(ny, &work->tmp_ny, &c_ptr);

    // tmp_ny2
    assign_and_advance_blasfeo_dvec_mem(ny, &work->tmp_ny2, &c_ptr);

    // tmp_2ns
    assign_and_advance_blasfeo_dvec_mem(2*ns, &work->tmp_2ns, &c_ptr);

    // tmp_nunxnz
    assign_and_advance_blasfeo_dvec_mem(nu + nx + nz, &work->tmp_nunxnz, &c_ptr);

    assert((char *) work + ocp_nlp_cost_conl_workspace_calculate_size(config_, dims, opts_) >= c_ptr);

    return;
}



/************************************************
 * functions
 ************************************************/

void ocp_nlp_cost_conl_precompute(void *config_, void *dims_, void *model_, void *opts_, void *memory_, void *work_)
{
    ocp_nlp_cost_conl_memory *memory = memory_;
    ocp_nlp_cost_common_fill_capsule(memory->common, config_, dims_, model_, opts_, memory_, work_);
    return;
}

void ocp_nlp_cost_conl_initialize(void *config_, void *dims_, void *model_, void *opts_,
                                  void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_conl_model *model = model_;
    ocp_nlp_cost_conl_memory *memory = memory_;

    ocp_nlp_cost_conl_cast_workspace(config_, dims, opts_, work_);

    ocp_nlp_cost_common_initialize(dims, model->common, memory->common);

    return;
}

// NOTE: it implementing without W_chol should have the same computational complexity.


void ocp_nlp_cost_conl_update_qp_matrices(void *config_, void *dims_, void *model_, void *opts_,
                                         void *memory_, void *work_)
{
    // NOTE: we always use a Gauss-Newton Hessian here (checked in the interface)

    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_conl_model *model = model_;
    ocp_nlp_cost_conl_memory *memory = memory_;
    ocp_nlp_cost_conl_workspace *work = work_;
    ocp_nlp_cost_common_opts *opts = (ocp_nlp_cost_common_opts *) opts_;

    ocp_nlp_cost_conl_cast_workspace(config_, dims, opts_, work_);

    double prev_RSQ_factor = 0.0;
    if (opts->add_hess_contribution)
    {
        prev_RSQ_factor = 1.0;
    }

    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;
    int ny = dims->ny;

    model->y_ref_changed = 0;

    if (opts->integrator_cost == 0)
    {
        ext_fun_arg_t conl_fun_jac_hess_type_in[5];
        void *conl_fun_jac_hess_in[5];
        ext_fun_arg_t conl_fun_jac_hess_type_out[6];
        void *conl_fun_jac_hess_out[6];

        // INPUT
        struct blasfeo_dvec_args x_in;  // input x
        x_in.x = memory->common->ux;
        x_in.xi = nu;

        struct blasfeo_dvec_args u_in;  // input u
        u_in.x = memory->common->ux;
        u_in.xi = 0;

        conl_fun_jac_hess_type_in[0] = BLASFEO_DVEC_ARGS;
        conl_fun_jac_hess_in[0] = &x_in;
        conl_fun_jac_hess_type_in[1] = BLASFEO_DVEC_ARGS;
        conl_fun_jac_hess_in[1] = &u_in;

        conl_fun_jac_hess_type_in[2] = BLASFEO_DVEC;
        conl_fun_jac_hess_in[2] = memory->common->z_alg;
        conl_fun_jac_hess_type_in[3] = BLASFEO_DVEC;
        conl_fun_jac_hess_in[3] = &model->y_ref;

        conl_fun_jac_hess_type_in[4] = COLMAJ;
        conl_fun_jac_hess_in[4] = &model->t;

        // OUTPUT
        conl_fun_jac_hess_type_out[0] = COLMAJ;
        conl_fun_jac_hess_out[0] = &memory->common->fun;         // fun: scalar
        conl_fun_jac_hess_type_out[1] = BLASFEO_DVEC;
        conl_fun_jac_hess_out[1] = &memory->outer_grad_prep;     // grad of outer loss wrt residual, ny
        conl_fun_jac_hess_type_out[2] = BLASFEO_DMAT;
        conl_fun_jac_hess_out[2] = &memory->Jt_ux_tilde;         // inner Jacobian wrt ux, transposed, (nu+nx) x ny
        conl_fun_jac_hess_type_out[3] = BLASFEO_DMAT;
        conl_fun_jac_hess_out[3] = &work->Jt_z;          // inner Jacobian wrt z, transposed, nz x ny
        conl_fun_jac_hess_type_out[4] = BLASFEO_DMAT;
        conl_fun_jac_hess_out[4] = &work->W;             // outer hessian: ny x ny
        conl_fun_jac_hess_type_out[5] = COLMAJ;
        conl_fun_jac_hess_out[5] = &memory->outer_hess_is_diag;   // flag indicates if outer hess is diag

        // evaluate external function
        model->conl_cost_fun_jac_hess->evaluate(model->conl_cost_fun_jac_hess, conl_fun_jac_hess_type_in,
                                                conl_fun_jac_hess_in, conl_fun_jac_hess_type_out, conl_fun_jac_hess_out);

        blasfeo_dveccp(ny, &model->y_ref, 0, &memory->y_ref_prep, 0);

        // factorize hessian of outer loss function
        // TODO: benchmark whether sparse factorization is faster
        if (memory->outer_hess_is_diag)
        {
            // store only diagonal element of W_chol
            for (int i = 0; i < ny; i++)
            {
                BLASFEO_DVECEL(&memory->W_chol_diag, i) = sqrt(BLASFEO_DMATEL(&work->W, i, i));
            }
        }
        else
        {
            blasfeo_dpotrf_l(ny, &work->W, 0, 0, &memory->W_chol, 0, 0);
        }

        if (nz > 0)
        {
            // Jt_ux_tilde = Jt_ux + dzdux_tran * Jt_z
            blasfeo_dgemm_nn(nu + nx, ny, nz, 1.0, memory->common->dzdux_tran, 0, 0,
                    &work->Jt_z, 0, 0, 1.0, &memory->Jt_ux_tilde, 0, 0, &memory->Jt_ux_tilde, 0, 0);
        }

        // grad = Jt_ux_tilde * outer_grad_prep
        blasfeo_dgemv_n(nu + nx, ny, 1.0, &memory->Jt_ux_tilde, 0, 0, &memory->outer_grad_prep, 0,
                        0.0, &memory->common->grad, 0, &memory->common->grad, 0);

        if (memory->outer_hess_is_diag)
        {
            // tmp_nv_ny = Jt_ux_tilde * W_chol_diag
            blasfeo_dgemm_nd(nu + nx, ny, 1.0, &memory->Jt_ux_tilde, 0, 0, &memory->W_chol_diag, 0,
                            0., &work->tmp_nv_ny, 0, 0, &work->tmp_nv_ny, 0, 0);
        }
        else
        {
            // tmp_nv_ny = Jt_ux_tilde * W_chol, where W_chol is lower triangular
            blasfeo_dtrmm_rlnn(nu + nx, ny, 1.0, &memory->W_chol, 0, 0,
                                &memory->Jt_ux_tilde, 0, 0, &work->tmp_nv_ny, 0, 0);
        }
        // RSQrq += scaling * tmp_nv_ny * tmp_nv_ny^T
        blasfeo_dsyrk_ln(nu+nx, ny, model->common->scaling, &work->tmp_nv_ny, 0, 0, &work->tmp_nv_ny, 0, 0,
                        prev_RSQ_factor, memory->common->RSQrq, 0, 0, memory->common->RSQrq, 0, 0);
    }

    // slack update gradient and function value, and scale
    cost_common_update_gradient_with_slacks_and_scale(dims, model->common, memory->common);
    cost_common_add_slack_contributions_to_fun_and_scale(dims, model->common, memory->common, &work->tmp_2ns);

    return;
}




//   cost_fun  += weight * psi(y - y_ref)
//   cost_grad += weight * J_y_tilde^T * grad_outer_loss
//   cost_hess += weight * J_y_tilde^T * W_chol * W_chol^T * J_y_tilde (Gauss-Newton)
// with J_y_tilde = dy_d[u,x] * S_forw_stage.
void ocp_nlp_cost_conl_add_integrator_stage_cost_grad_hess(void *cost_capsule,
        struct blasfeo_dvec *xt, double *u, struct blasfeo_dvec_args *z_alg,
        struct blasfeo_dmat *S_forw_stage, double t_current, double weight,
        struct blasfeo_dmat *cost_hess)
{
    ocp_nlp_cost_capsule *capsule = cost_capsule;
    ocp_nlp_cost_dims *dims = capsule->dims;
    ocp_nlp_cost_conl_model *model = capsule->model;
    ocp_nlp_cost_conl_memory *memory = capsule->memory;
    ocp_nlp_cost_conl_workspace *work = capsule->work;
    ocp_nlp_cost_config *config = capsule->config;

    ocp_nlp_cost_conl_cast_workspace(config, dims, capsule->opts, work);

    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;
    int ny = dims->ny;

    double a;

    ext_fun_arg_t conl_fun_jac_hess_type_in[5];
    void *conl_fun_jac_hess_in[5];
    ext_fun_arg_t conl_fun_jac_hess_type_out[6];
    void *conl_fun_jac_hess_out[6];

    // inputs
    conl_fun_jac_hess_type_in[0] = BLASFEO_DVEC;
    conl_fun_jac_hess_in[0] = xt;
    conl_fun_jac_hess_type_in[1] = COLMAJ;
    conl_fun_jac_hess_in[1] = u;
    conl_fun_jac_hess_type_in[2] = BLASFEO_DVEC_ARGS;
    conl_fun_jac_hess_in[2] = z_alg;
    conl_fun_jac_hess_type_in[3] = BLASFEO_DVEC;
    conl_fun_jac_hess_in[3] = &model->y_ref;
    conl_fun_jac_hess_type_in[4] = COLMAJ;
    conl_fun_jac_hess_in[4] = &t_current;

    // outputs
    conl_fun_jac_hess_type_out[0] = COLMAJ;
    conl_fun_jac_hess_out[0] = &a;         // fun: scalar
    conl_fun_jac_hess_type_out[1] = BLASFEO_DVEC;
    conl_fun_jac_hess_out[1] = &work->tmp_ny;  // grad of outer loss wrt residual, ny
    conl_fun_jac_hess_type_out[2] = BLASFEO_DMAT;
    conl_fun_jac_hess_out[2] = &work->Jt_ux;  // inner Jacobian wrt ux, transposed, (nu+nx) x ny
    conl_fun_jac_hess_type_out[3] = BLASFEO_DMAT;
    conl_fun_jac_hess_out[3] = &work->Jt_z; // inner Jacobian wrt z, transposed, nz x ny
    conl_fun_jac_hess_type_out[4] = BLASFEO_DMAT;
    conl_fun_jac_hess_out[4] = &work->W;    // outer hessian: ny x ny
    conl_fun_jac_hess_type_out[5] = COLMAJ;
    conl_fun_jac_hess_out[5] = &memory->outer_hess_is_diag;   // flag indicates if outer hess is diag

    // evaluate external function
    model->conl_cost_fun_jac_hess->evaluate(model->conl_cost_fun_jac_hess, conl_fun_jac_hess_type_in,
                                            conl_fun_jac_hess_in, conl_fun_jac_hess_type_out, conl_fun_jac_hess_out);

    // factorize hessian of outer loss function
    if (memory->outer_hess_is_diag)
    {
        // store only diagonal element of W_chol
        for (int i = 0; i < ny; i++)
        {
            BLASFEO_DVECEL(&memory->W_chol_diag, i) = sqrt(BLASFEO_DMATEL(&work->W, i, i));
        }
    }
    else
    {
        blasfeo_dpotrf_l(ny, &work->W, 0, 0, &memory->W_chol, 0, 0);
    }
    if (nz > 0) // TODO: test this!
    // TODO use diag hess also here
    {
        // // Jt_ux_tilde = work->Jt_ux + dzdux_tran*Jt_z
        // blasfeo_dgemm_nn(nu + nx, ny, nz, 1.0, memory->common->dzdux_tran, 0, 0,
        //         &work->Jt_z, 0, 0, 1.0, &work->Jt_ux, 0, 0, &work->Jt_ux_tilde, 0, 0);

        // // cost_grad += weight * Jt_ux_tilde * tmp_ny
        // blasfeo_dgemv_n(nu+nx, ny, weight, &work->Jt_ux_tilde, 0, 0, &work->tmp_ny, 0,
        //                 1.0, &memory->common->grad, 0, &memory->common->grad, 0);

        // // tmp_nv_ny = Jt_ux_tilde * W_chol
        // blasfeo_dtrmm_rlnn(nu + nx, ny, 1.0, &memory->W_chol, 0, 0,
        //                 &work->Jt_ux_tilde, 0, 0, &work->tmp_nv_ny, 0, 0);
    }
    else
    {
        /* J_y_tilde^T = (dy_dux * current_forward_sens (in [u,x] form))^T, computed in
         * transposed form ((nu+nx) x ny) to avoid dgemm_tn.
         * NOTE: Jt_ux = dy_dux^T here; S_forw_stage = [dx/dx0, dx/du] (nx x (nx+nu)) */
        // S_forw_t = S_forw_stage^T
        blasfeo_dgetr(nx, nx+nu, S_forw_stage, 0, 0, &work->S_forw_t, 0, 0);
        // u part, in place: Jt_ux[:nu, :] = dy_du^T + (dx/du)^T * dy_dx^T (reads only Jt_ux[nu:, :])
        blasfeo_dgemm_nn(nu, ny, nx, 1.0, &work->S_forw_t, nx, 0, &work->Jt_ux, nu, 0,
                        1.0, &work->Jt_ux, 0, 0, &work->Jt_ux, 0, 0);
        // x part: Jt_ux[nu:, :] = (dx/dx0)^T * dy_dx^T, via tmp_nv_ny since it overwrites its own input rows
        blasfeo_dgemm_nn(nx, ny, nx, 1.0, &work->S_forw_t, 0, 0, &work->Jt_ux, nu, 0,
                        0.0, &work->tmp_nv_ny, nu, 0, &work->tmp_nv_ny, nu, 0);
        blasfeo_dgecp(nx, ny, &work->tmp_nv_ny, nu, 0, &work->Jt_ux, nu, 0);


        if (memory->outer_hess_is_diag)
        {
            // tmp_nv_ny2 = J_y_tilde^T * W_chol_diag ((nx+nu) * ny)
            blasfeo_dgemm_nd(nu+nx, ny, 1.0, &work->Jt_ux, 0, 0, &memory->W_chol_diag, 0, 0., &work->tmp_nv_ny2, 0, 0, &work->tmp_nv_ny2, 0, 0);
        }
        else
        {
            // tmp_nv_ny2 = J_y_tilde^T * W_chol ((nx+nu) * ny)
            blasfeo_dtrmm_rlnn(nu+nx, ny, 1.0, &memory->W_chol, 0, 0, &work->Jt_ux, 0, 0,
                            &work->tmp_nv_ny2, 0, 0);
        }

        // cost_grad += weight * J_y_tilde^T * tmp_ny
        blasfeo_dgemv_n(nu+nx, ny, weight, &work->Jt_ux, 0, 0, &work->tmp_ny, 0,
                        1.0, &memory->common->grad, 0, &memory->common->grad, 0);
    }
    // cost_hess += weight * tmp_nv_ny2 * tmp_nv_ny2^T
    blasfeo_dsyrk_ln(nu+nx, ny, weight, &work->tmp_nv_ny2, 0, 0, &work->tmp_nv_ny2, 0, 0,
            1.0, cost_hess, 0, 0, cost_hess, 0, 0);
    // cost function value
    memory->common->fun += weight * a;
}


void ocp_nlp_cost_conl_add_integrator_stage_cost(void *cost_capsule,
        struct blasfeo_dvec *xt, double *u, struct blasfeo_dvec_args *z_alg,
        double t_current, double weight)
{
    ocp_nlp_cost_capsule *capsule = cost_capsule;
    // ocp_nlp_cost_dims *dims = capsule->dims;
    ocp_nlp_cost_conl_model *model = capsule->model;
    ocp_nlp_cost_conl_memory *memory = capsule->memory;

    double a;

    ext_fun_arg_t conl_fun_type_in[5];
    void *conl_fun_in[5];
    ext_fun_arg_t conl_fun_type_out[1];
    void *conl_fun_out[1];

    // inputs
    conl_fun_type_in[0] = BLASFEO_DVEC;
    conl_fun_in[0] = xt;
    conl_fun_type_in[1] = COLMAJ;
    conl_fun_in[1] = u;
    conl_fun_type_in[2] = BLASFEO_DVEC;
    conl_fun_in[2] = z_alg;
    conl_fun_type_in[3] = BLASFEO_DVEC;
    conl_fun_in[3] = &model->y_ref;
    conl_fun_type_in[4] = COLMAJ;
    conl_fun_in[4] = &t_current;

    // outputs
    conl_fun_type_out[0] = COLMAJ;
    conl_fun_out[0] = &a;  // function: scalar

    // evaluate external function
    model->conl_cost_fun->evaluate(model->conl_cost_fun, conl_fun_type_in, conl_fun_in,
                                conl_fun_type_out, conl_fun_out);

    // cost function value
    memory->common->fun += weight * a;
}


void ocp_nlp_cost_conl_compute_gradient(void *config_, void *dims_, void *model_, void *opts_,
                                         void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_conl_model *model = model_;
    ocp_nlp_cost_conl_memory *memory = memory_;
    ocp_nlp_cost_conl_workspace *work = work_;
    ocp_nlp_cost_common_opts *opts = (ocp_nlp_cost_common_opts *) opts_;

    ocp_nlp_cost_conl_cast_workspace(config_, dims, opts_, work_);

    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;
    int ny = dims->ny;

    if (opts->integrator_cost == 0)
    {
        ext_fun_arg_t conl_fun_jac_hess_type_in[5];
        void *conl_fun_jac_hess_in[5];
        ext_fun_arg_t conl_fun_jac_hess_type_out[6];
        void *conl_fun_jac_hess_out[6];

        // INPUT
        struct blasfeo_dvec_args x_in;  // input x
        x_in.x = memory->common->ux;
        x_in.xi = nu;

        struct blasfeo_dvec_args u_in;  // input u
        u_in.x = memory->common->ux;
        u_in.xi = 0;

        conl_fun_jac_hess_type_in[0] = BLASFEO_DVEC_ARGS;
        conl_fun_jac_hess_in[0] = &x_in;
        conl_fun_jac_hess_type_in[1] = BLASFEO_DVEC_ARGS;
        conl_fun_jac_hess_in[1] = &u_in;

        conl_fun_jac_hess_type_in[2] = BLASFEO_DVEC;
        conl_fun_jac_hess_in[2] = memory->common->z_alg;
        conl_fun_jac_hess_type_in[3] = BLASFEO_DVEC;
        conl_fun_jac_hess_in[3] = &model->y_ref;

        conl_fun_jac_hess_type_in[4] = COLMAJ;
        conl_fun_jac_hess_in[4] = &model->t;

        // OUTPUT
        conl_fun_jac_hess_type_out[0] = COLMAJ;
        conl_fun_jac_hess_out[0] = &memory->common->fun;         // fun: scalar

        if (model->conl_cost_fun_grad != NULL)
        {
            conl_fun_jac_hess_type_out[1] = BLASFEO_DVEC;
            conl_fun_jac_hess_out[1] = &work->tmp_nunxnz;    // gradient wrt (u, x, z)

            // evaluate external function
            model->conl_cost_fun_grad->evaluate(model->conl_cost_fun_grad, conl_fun_jac_hess_type_in,
                                                conl_fun_jac_hess_in, conl_fun_jac_hess_type_out, conl_fun_jac_hess_out);

            // grad = grad_ux + dzdux_tran * grad_z
            blasfeo_dveccp(nu+nx, &work->tmp_nunxnz, 0, &memory->common->grad, 0);
            if (nz > 0)
            {
                blasfeo_dgemv_n(nu+nx, nz, 1.0, memory->common->dzdux_tran, 0, 0, &work->tmp_nunxnz, nu+nx,
                                1.0, &memory->common->grad, 0, &memory->common->grad, 0);
            }
        }
        else
        {
            conl_fun_jac_hess_type_out[1] = BLASFEO_DVEC;
            conl_fun_jac_hess_out[1] = &work->tmp_ny;        // grad of outer loss wrt residual, ny
            conl_fun_jac_hess_type_out[2] = BLASFEO_DMAT;
            conl_fun_jac_hess_out[2] = &work->Jt_ux;         // inner Jacobian wrt ux, transposed, (nu+nx) x ny
            conl_fun_jac_hess_type_out[3] = BLASFEO_DMAT;
            conl_fun_jac_hess_out[3] = &work->Jt_z;          // inner Jacobian wrt z, transposed, nz x ny
            conl_fun_jac_hess_type_out[4] = BLASFEO_DMAT;
            conl_fun_jac_hess_out[4] = &work->W;             // outer hessian: ny x ny
            conl_fun_jac_hess_type_out[5] = COLMAJ;
            conl_fun_jac_hess_out[5] = &memory->outer_hess_is_diag;   // flag indicates if outer hess is diag

            // evaluate external function
            model->conl_cost_fun_jac_hess->evaluate(model->conl_cost_fun_jac_hess, conl_fun_jac_hess_type_in,
                                                    conl_fun_jac_hess_in, conl_fun_jac_hess_type_out, conl_fun_jac_hess_out);

            if (nz > 0)
            {
                // tmp_nv_ny = Jt_ux + dzdux_tran * Jt_z
                blasfeo_dgemm_nn(nu + nx, ny, nz, 1.0, memory->common->dzdux_tran, 0, 0,
                        &work->Jt_z, 0, 0, 1.0, &work->Jt_ux, 0, 0, &work->tmp_nv_ny, 0, 0);

                // grad = tmp_nv_ny * tmp_ny
                blasfeo_dgemv_n(nu+nx, ny, 1.0, &work->tmp_nv_ny, 0, 0, &work->tmp_ny, 0,
                                0.0, &memory->common->grad, 0, &memory->common->grad, 0);
            }
            else
            {
                // grad = Jt_ux * tmp_ny
                blasfeo_dgemv_n(nu+nx, ny, 1.0, &work->Jt_ux, 0, 0, &work->tmp_ny, 0,
                                0.0, &memory->common->grad, 0, &memory->common->grad, 0);
            }
        }
    }

    // slack update gradient
    cost_common_update_gradient_with_slacks_and_scale(dims, model->common, memory->common);

    return;
}


void ocp_nlp_cost_conl_compute_gradient_zero_order(void *config_, void *dims_, void *model_, void *opts_,
                                                    void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_conl_model *model = model_;
    ocp_nlp_cost_conl_memory *memory = memory_;
    ocp_nlp_cost_conl_workspace *work = work_;
    ocp_nlp_cost_common_opts *opts = (ocp_nlp_cost_common_opts *) opts_;

    ocp_nlp_cost_conl_cast_workspace(config_, dims, opts_, work_);

    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;

    if (opts->integrator_cost == 0)
    {
        // delta_r = (y_eval - y_ref) - (y_eval - y_ref_prep) = y_ref_prep - y_ref
        blasfeo_daxpy(ny, -1.0, &model->y_ref, 0, &memory->y_ref_prep, 0, &work->tmp_ny, 0);

        // tmp_ny = W_prep * delta_r
        if (memory->outer_hess_is_diag)
        {
            blasfeo_dvecmul(ny, &memory->W_chol_diag, 0, &work->tmp_ny, 0, &work->tmp_ny2, 0);
            blasfeo_dvecmul(ny, &memory->W_chol_diag, 0, &work->tmp_ny2, 0, &work->tmp_ny, 0);
        }
        else
        {
            blasfeo_dtrmv_ltn(ny, &memory->W_chol, 0, 0, &work->tmp_ny, 0, &work->tmp_ny2, 0);
            blasfeo_dtrmv_lnn(ny, &memory->W_chol, 0, 0, &work->tmp_ny2, 0, &work->tmp_ny, 0);
        }

        // outer_grad_new = outer_grad_prep + W_prep * delta_r
        blasfeo_daxpy(ny, 1.0, &memory->outer_grad_prep, 0, &work->tmp_ny, 0, &work->tmp_ny, 0);

        // grad = Jt_ux_tilde * outer_grad_new
        blasfeo_dgemv_n(nu + nx, ny, 1.0, &memory->Jt_ux_tilde, 0, 0, &work->tmp_ny, 0,
                        0.0, &memory->common->grad, 0, &memory->common->grad, 0);
    }

    // slack update gradient
    cost_common_update_gradient_with_slacks_and_scale(dims, model->common, memory->common);

    return;
}


void ocp_nlp_cost_conl_update_qp_vectors(void *config_, void *dims_, void *model_, void *opts_,
                                         void *memory_, void *work_)
{
    ocp_nlp_cost_conl_model *model = model_;
    ocp_nlp_cost_common_opts *opts = (ocp_nlp_cost_common_opts *) opts_;

    if (!model->y_ref_changed)
    {
        return;
    }

    if (opts->integrator_cost != 0)
    {
#ifndef ACADOS_SILENT
        printf("ocp_nlp_cost_conl_update_qp_vectors: updating y_ref between preparation and feedback phase is not supported with integrator_cost != 0.\n");
#endif
        model->y_ref_changed = 0;
        return;
    }

    model->y_ref_changed = 0;
    ocp_nlp_cost_conl_compute_gradient_zero_order(config_, dims_, model_, opts_, memory_, work_);

    return;
}




void ocp_nlp_cost_conl_compute_fun(void *config_, void *dims_, void *model_,
                                  void *opts_, void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_conl_model *model = model_;
    ocp_nlp_cost_conl_memory *memory = memory_;
    ocp_nlp_cost_conl_workspace *work = work_;
    ocp_nlp_cost_common_opts *opts = opts_;

    ocp_nlp_cost_conl_cast_workspace(config_, dims, opts_, work_);

    int nu = dims->nu;

    struct blasfeo_dvec *ux = memory->common->ux;

    if (opts->integrator_cost == 0)
    {
        /* specify input types and pointers for external cost function */
        ext_fun_arg_t ext_fun_type_in[5];
        void *ext_fun_in[5];
        ext_fun_arg_t ext_fun_type_out[1];
        void *ext_fun_out[1];

        // INPUT
        struct blasfeo_dvec_args x_in;  // input x
        x_in.x = ux;
        x_in.xi = nu;

        struct blasfeo_dvec_args u_in;  // input u
        u_in.x = ux;
        u_in.xi = 0;

        ext_fun_type_in[0] = BLASFEO_DVEC_ARGS;
        ext_fun_in[0] = &x_in;
        ext_fun_type_in[1] = BLASFEO_DVEC_ARGS;
        ext_fun_in[1] = &u_in;
        ext_fun_type_in[2] = BLASFEO_DVEC;
        ext_fun_in[2] = memory->common->z_alg;
        ext_fun_type_in[3] = BLASFEO_DVEC;
        ext_fun_in[3] = &model->y_ref;
        ext_fun_type_in[4] = COLMAJ;
        ext_fun_in[4] = &model->t;

        // OUTPUT
        ext_fun_type_out[0] = COLMAJ;
        ext_fun_out[0] = &memory->common->fun;  // function: scalar

        model->conl_cost_fun->evaluate(model->conl_cost_fun, ext_fun_type_in, ext_fun_in,
                                    ext_fun_type_out, ext_fun_out);
    }

    // slack update function value and scale
    cost_common_add_slack_contributions_to_fun_and_scale(dims, model->common, memory->common, &work->tmp_2ns);

    return;
}


void ocp_nlp_cost_conl_compute_adj_sol_sens_pdiff(void *config_, void *dims_, void *model_,
                                       void *opts_, void *memory_, void *work_)
{
    printf("ocp_nlp_cost_conl_compute_adj_sol_sens_pdiff: not implemented yet.\n");
    exit(1);
}

void ocp_nlp_cost_conl_compute_jac_p(void *config_, void *dims, void *model_,
                                       void *opts_, void *memory_, void *work_)
{
    printf("ocp_nlp_cost_conl_compute_jac_p: not implemented.\n");
    exit(1);
}

void ocp_nlp_cost_conl_eval_grad_p(void *config_, void *dims, void *model_, void *opts_, void *memory_, void *work_, struct blasfeo_dvec *out)
{
    printf("ocp_nlp_cost_conl_eval_grad_p: not implemented.\n");
    exit(1);
}


size_t ocp_nlp_cost_conl_get_external_fun_workspace_requirement(void *config_, void *dims_, void *opts_, void *model_)
{
    ocp_nlp_cost_conl_model *model = model_;

    size_t size = 0;
    size_t tmp_size;

    tmp_size = external_function_get_workspace_requirement_if_defined(model->conl_cost_fun);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->conl_cost_fun_jac_hess);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->conl_cost_fun_grad);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->common->slack_penalty_fun_zZ);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->common->slack_penalty_hess_s_p);
    size = size > tmp_size ? size : tmp_size;

    return size;
}


void ocp_nlp_cost_conl_set_external_fun_workspaces(void *config_, void *dims_, void *opts_, void *model_, void *workspace_)
{
    ocp_nlp_cost_conl_model *model = model_;
    external_function_set_fun_workspace_if_defined(model->conl_cost_fun, workspace_);
    external_function_set_fun_workspace_if_defined(model->conl_cost_fun_jac_hess, workspace_);
    external_function_set_fun_workspace_if_defined(model->conl_cost_fun_grad, workspace_);
    external_function_set_fun_workspace_if_defined(model->common->slack_penalty_fun_zZ, workspace_);
    external_function_set_fun_workspace_if_defined(model->common->slack_penalty_hess_s_p, workspace_);
}


void ocp_nlp_cost_conl_config_initialize_default(void *config_, int stage)
{
    ocp_nlp_cost_config *config = config_;

    config->dims_calculate_size = &ocp_nlp_cost_dims_calculate_size;
    config->dims_assign = &ocp_nlp_cost_dims_assign;
    config->dims_set = &ocp_nlp_cost_dims_set;
    config->dims_get = &ocp_nlp_cost_dims_get;
    config->model_calculate_size = &ocp_nlp_cost_conl_model_calculate_size;
    config->model_assign = &ocp_nlp_cost_conl_model_assign;
    config->model_set = &ocp_nlp_cost_conl_model_set;
    config->model_get = &ocp_nlp_cost_conl_model_get;
    config->opts_calculate_size = &ocp_nlp_cost_common_opts_calculate_size;
    config->opts_assign = &ocp_nlp_cost_common_opts_assign;
    config->opts_initialize_default = &ocp_nlp_cost_common_opts_initialize_default;
    config->opts_update = &ocp_nlp_cost_conl_opts_update;
    config->opts_set = &ocp_nlp_cost_common_opts_set;
    config->opts_get = &ocp_nlp_cost_common_opts_get;
    config->memory_calculate_size = &ocp_nlp_cost_conl_memory_calculate_size;
    config->memory_assign = &ocp_nlp_cost_conl_memory_assign;
    config->memory_get = &ocp_nlp_cost_conl_memory_get;
    config->memory_set = &ocp_nlp_cost_conl_memory_set;
    config->workspace_calculate_size = &ocp_nlp_cost_conl_workspace_calculate_size;
    config->get_external_fun_workspace_requirement = &ocp_nlp_cost_conl_get_external_fun_workspace_requirement;
    config->set_external_fun_workspaces = &ocp_nlp_cost_conl_set_external_fun_workspaces;
    config->initialize = &ocp_nlp_cost_conl_initialize;
    config->update_qp_matrices = &ocp_nlp_cost_conl_update_qp_matrices;
    config->update_qp_vectors = &ocp_nlp_cost_conl_update_qp_vectors;
    config->add_integrator_stage_cost_grad_hess = &ocp_nlp_cost_conl_add_integrator_stage_cost_grad_hess;
    config->add_integrator_stage_cost = &ocp_nlp_cost_conl_add_integrator_stage_cost;
    config->compute_fun = &ocp_nlp_cost_conl_compute_fun;
    config->compute_jac_p = &ocp_nlp_cost_conl_compute_jac_p;
    config->compute_gradient = &ocp_nlp_cost_conl_compute_gradient;
    config->eval_grad_p = &ocp_nlp_cost_conl_eval_grad_p;
    config->compute_adj_sol_sens_pdiff = &ocp_nlp_cost_conl_compute_adj_sol_sens_pdiff;
    config->config_initialize_default = &ocp_nlp_cost_conl_config_initialize_default;
    config->precompute = &ocp_nlp_cost_conl_precompute;
    config->stage = stage;

    return;
}
