/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */


#include "acados/ocp_nlp/ocp_nlp_cost_nls.h"
#include "acados/ocp_nlp/ocp_nlp_cost_common.h"

#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// blasfeo
#include "blasfeo_d_aux.h"
#include "blasfeo_d_blas.h"
// acados
#include "acados/utils/mem.h"



/************************************************
 * model
 ************************************************/

acados_size_t ocp_nlp_cost_nls_model_calculate_size(void *config_, void *dims_)
{
    ocp_nlp_cost_dims *dims = dims_;

    // extract dims
    int ny = dims->ny;

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_cost_nls_model);

    size += 64;  // blasfeo_mem align

    size += 1 * blasfeo_memsize_dmat(ny, ny);  // W
    size += 1 * blasfeo_memsize_dvec(ny);      // y_ref
    size += ocp_nlp_cost_common_model_calculate_size(dims);  // common

    return size;
}



void *ocp_nlp_cost_nls_model_assign(void *config_, void *dims_, void *raw_memory)
{
    ocp_nlp_cost_dims *dims = dims_;

    char *c_ptr = (char *) raw_memory;

    int ny = dims->ny;

    // struct
    ocp_nlp_cost_nls_model *model = (ocp_nlp_cost_nls_model *) c_ptr;
    c_ptr += sizeof(ocp_nlp_cost_nls_model);

    model->nls_y_fun = NULL;
    model->nls_y_fun_jac = NULL;
    model->nls_y_hess = NULL;

    // blasfeo_mem align
    align_char_to(64, &c_ptr);

    // blasfeo_dmat
    // W
    assign_and_advance_blasfeo_dmat_mem(ny, ny, &model->W, &c_ptr);

    // blasfeo_dvec
    // y_ref
    assign_and_advance_blasfeo_dvec_mem(ny, &model->y_ref, &c_ptr);
    blasfeo_dvecse(ny, 0.0, &model->y_ref, 0);

    // common
    model->common = ocp_nlp_cost_common_model_assign(dims, &c_ptr);

    // default initialization
    model->t = 0.0;
    model->outer_hess_is_diag = 0;

    // initialize to 1 to update factorization of W in precompute
    model->W_changed = 1;

    // assert
    assert((char *) raw_memory + ocp_nlp_cost_nls_model_calculate_size(config_, dims) >= c_ptr);

    return model;
}



int ocp_nlp_cost_nls_model_set(void *config_, void *dims_, void *model_,
                                         const char *field, void *value_)
{
    int status = ACADOS_SUCCESS;

    if ( !config_ || !dims_ || !model_ || !value_ )
    {
        printf("ocp_nlp_cost_nls_model_set: got NULL pointer \n");
        exit(1);
    }

    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_nls_model *model = model_;

    int ny = dims->ny;

    if (!strcmp(field, "W"))
    {
        double *W_col_maj = (double *) value_;
        blasfeo_pack_dmat(ny, ny, W_col_maj, ny, &model->W, 0, 0);
        model->W_changed = 1;
        if (ny > 4)
        {
            // detect if outer hess is diag
            model->outer_hess_is_diag = 1.0;
            double tmp;
            for (int i = 0; i < ny; i++)
            {
                for (int j = 0; j < ny; j++)
                {
                    if (j!=i)
                    {
                        tmp = BLASFEO_DMATEL(&model->W, i, j);
                        if (tmp != 0.0)
                        {
                            model->outer_hess_is_diag = 0.0;
                        }
                    }
                }
            }
        }
        else
        {
            // use BLASFEO matrices for small ny.
            model->outer_hess_is_diag = 0.0;
        }
    }
    else if (!strcmp(field, "y_ref") || !strcmp(field, "yref"))
    {
        double *y_ref = (double *) value_;
        blasfeo_pack_dvec(ny, y_ref, 1, &model->y_ref, 0);
    }
    else if (!strcmp(field, "nls_y_fun") || !strcmp(field, "nls_res"))
    {
        model->nls_y_fun = (external_function_generic *) value_;
    }
    else if (!strcmp(field, "nls_y_fun_jac") || !strcmp(field, "nls_res_jac"))
    {
        model->nls_y_fun_jac = (external_function_generic *) value_;
    }
    else if (!strcmp(field, "nls_y_hess") || !strcmp(field, "nls_hess"))
    {
        model->nls_y_hess = (external_function_generic *) value_;
    }
    else if (ocp_nlp_cost_common_model_set(dims, model->common, field, value_))
    {
        // common delegation
    }
    else
    {
        printf("\nerror: field %s not available in ocp_nlp_cost_nls_model_set\n", field);
        exit(1);
    }
    return status;
}


int ocp_nlp_cost_nls_model_get(void *config_, void *dims_, void *model_,
                                         const char *field, void *value_)
{
    int status = ACADOS_SUCCESS;

    if ( !config_ || !dims_ || !model_ || !value_ )
    {
        printf("ocp_nlp_cost_nls_model_set: got NULL pointer \n");
        exit(1);
    }

    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_nls_model *model = model_;

    int ny = dims->ny;

    double * value = (double *) value_;

    if (!strcmp(field, "W"))
    {
        blasfeo_unpack_dmat(ny, ny, &model->W, 0, 0, value, ny);
    }
    else if (!strcmp(field, "y_ref") || !strcmp(field, "yref"))
    {
        blasfeo_unpack_dvec(ny, &model->y_ref, 0, value, 1);
    }
    else if (ocp_nlp_cost_common_model_get(dims, model->common, field, value_))
    {
        // Zl, Zu, zl, zu, scaling handled by common getter
    }
    else
    {
        printf("\nerror: field %s not available in ocp_nlp_cost_nls_model_get\n", field);
        exit(1);
    }
    return status;
}

/************************************************
 * options
 ************************************************/


void ocp_nlp_cost_nls_opts_update(void *config_, void *dims_, void *opts_)
{
    ocp_nlp_cost_nls_opts *opts = opts_;
    ocp_nlp_cost_dims *dims = dims_;

    // exact hessian only implemented for Gauss-Newton Hessian when nz > 0
    if (dims->nz > 0 && opts->exact_hess)
    {
        printf("\nocp_nlp_cost_nls_opts_update: nz > 0 only implemented for Gauss-Newton Hessian (exact_hess = 0).\n");
        exit(1);
    }

    return;
}



/************************************************
 * memory
 ************************************************/

acados_size_t ocp_nlp_cost_nls_memory_calculate_size(void *config_, void *dims_, void *opts_)
{
    // ocp_nlp_cost_config *config = config_;
    ocp_nlp_cost_dims *dims = dims_;
    // ocp_nlp_cost_nls_opts *opts = opts_;

    // extract dims
    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_cost_nls_memory);

    size += 1 * blasfeo_memsize_dmat(ny, ny);            // W_chol
    size += 1 * blasfeo_memsize_dvec(ny);                // W_chol_diag
    size += 1 * blasfeo_memsize_dmat(nu + nx, ny);       // Jt
    size += 1 * blasfeo_memsize_dvec(ny);                // res
    size += 1 * blasfeo_memsize_dvec(ny);                // y_ref_qp
    size += ocp_nlp_cost_common_memory_calculate_size(dims);

    size += 64;  // blasfeo_mem align

    return size;
}



void *ocp_nlp_cost_nls_memory_assign(void *config_, void *dims_, void *opts_, void *raw_memory)
{
    // ocp_nlp_cost_config *config = config_;
    ocp_nlp_cost_dims *dims = dims_;
    // ocp_nlp_cost_nls_opts *opts = opts_;

    char *c_ptr = (char *) raw_memory;

    // extract dims
    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;

    // struct
    ocp_nlp_cost_nls_memory *memory = (ocp_nlp_cost_nls_memory *) c_ptr;
    c_ptr += sizeof(ocp_nlp_cost_nls_memory);

    // blasfeo_mem align
    align_char_to(64, &c_ptr);

    // W_chol
    assign_and_advance_blasfeo_dmat_mem(ny, ny, &memory->W_chol, &c_ptr);
    // Jt
    assign_and_advance_blasfeo_dmat_mem(nu + nx, ny, &memory->Jt, &c_ptr);
    // W_chol_diag
    assign_and_advance_blasfeo_dvec_mem(ny, &memory->W_chol_diag, &c_ptr);
    // res
    assign_and_advance_blasfeo_dvec_mem(ny, &memory->res, &c_ptr);
    // y_ref_qp
    assign_and_advance_blasfeo_dvec_mem(ny, &memory->y_ref_qp, &c_ptr);
    blasfeo_dvecse(ny, 0.0, &memory->y_ref_qp, 0);
    // common
    memory->common = ocp_nlp_cost_common_memory_assign(dims, &c_ptr);

    assert((char *) raw_memory + ocp_nlp_cost_nls_memory_calculate_size(config_, dims, opts_) >=
           c_ptr);

    return memory;
}



void *ocp_nlp_cost_nls_memory_get(void *memory_, const char *field)
{
    ocp_nlp_cost_nls_memory *memory = memory_;

    void *out = ocp_nlp_cost_common_memory_get(memory->common, field);
    if (out)
    {
        return out;
    }
    else
    {
        printf("\nerror: field %s not available in ocp_nlp_cost_nls_memory_get\n", field);
        exit(1);
    }
}



void ocp_nlp_cost_nls_memory_set(void *config_, void *dims_, void *memory_, const char *field, void *value)
{
    ocp_nlp_cost_nls_memory *memory = memory_;

    if (!ocp_nlp_cost_common_memory_set(memory->common, field, value))
    {
        printf("\nerror: field %s not available in ocp_nlp_cost_nls_memory_set\n", field);
        exit(1);
    }
}



/************************************************
 * workspace
 ************************************************/

acados_size_t ocp_nlp_cost_nls_workspace_calculate_size(void *config_, void *dims_, void *opts_)
{
    ocp_nlp_cost_dims *dims = dims_;

    // extract dims
    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;
    int ny = dims->ny;
    int ns = dims->ns;

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_cost_nls_workspace);

    size += 1 * blasfeo_memsize_dmat(nu + nx, ny);       // tmp_nv_ny
    size += 1 * blasfeo_memsize_dmat(nu + nx, nu + nx);  // tmp_nv_nv
    size += 1 * blasfeo_memsize_dmat(nu + nx, ny);  // Cyt_tilde
    size += 1 * blasfeo_memsize_dmat(nx + nu, nx);       // S_forw_t
    size += 1 * blasfeo_memsize_dmat(nz, ny);           // Vz
    size += 1 * blasfeo_memsize_dvec(ny);                // tmp_ny
    size += 1 * blasfeo_memsize_dvec(ny);                // tmp_ny_2
    size += 1 * blasfeo_memsize_dvec(2*ns);              // tmp_2ns
    size += 1 * blasfeo_memsize_dvec(nz);           // tmp_nz

    size += 64;  // blasfeo_mem align

    return size;
}



static void ocp_nlp_cost_nls_cast_workspace(void *config_, void *dims_, void *opts_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_nls_workspace *work = work_;

    // extract dims
    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;
    int nz = dims->nz;
    int ns = dims->ns;

    char *c_ptr = (char *) work_;
    c_ptr += sizeof(ocp_nlp_cost_nls_workspace);

    // blasfeo_mem align
    align_char_to(64, &c_ptr);

    // tmp_nv_ny
    assign_and_advance_blasfeo_dmat_mem(nu + nx, ny, &work->tmp_nv_ny, &c_ptr);

    // tmp_nv_nv
    assign_and_advance_blasfeo_dmat_mem(nu + nx, nu + nx, &work->tmp_nv_nv, &c_ptr);

    // Vz
    assign_and_advance_blasfeo_dmat_mem(nz, ny, &work->Vz, &c_ptr);

    // Cyt_tilde
    assign_and_advance_blasfeo_dmat_mem(nu + nx, ny, &work->Cyt_tilde, &c_ptr);

    // S_forw_t
    assign_and_advance_blasfeo_dmat_mem(nx + nu, nx, &work->S_forw_t, &c_ptr);

    // tmp_ny
    assign_and_advance_blasfeo_dvec_mem(ny, &work->tmp_ny, &c_ptr);

    // tmp_ny_2
    assign_and_advance_blasfeo_dvec_mem(ny, &work->tmp_ny_2, &c_ptr);

    // tmp_2ns
    assign_and_advance_blasfeo_dvec_mem(2*ns, &work->tmp_2ns, &c_ptr);

    // tmp_nz
    assign_and_advance_blasfeo_dvec_mem(nz, &work->tmp_nz, &c_ptr);

    assert((char *) work + ocp_nlp_cost_nls_workspace_calculate_size(config_, dims, opts_) >= c_ptr);

    return;
}



/************************************************
 * functions
 ************************************************/

static void ocp_nlp_cost_nls_update_W_factorization(void *config_, void *dims_, void *model_, void *opts_, void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_nls_model *model = model_;
    ocp_nlp_cost_nls_memory *memory = memory_;

    ocp_nlp_cost_nls_cast_workspace(config_, dims_, opts_, work_);

    int ny = dims->ny;

    if (model->W_changed)
    {
        if (model->outer_hess_is_diag)
        {
            // store only diagonal element of W_chol
            for (int i = 0; i < ny; i++)
            {
                BLASFEO_DVECEL(&memory->W_chol_diag, i) = sqrt(BLASFEO_DMATEL(&model->W, i, i));
            }
        }
        else
        {
            blasfeo_dpotrf_l(ny, &model->W, 0, 0, &memory->W_chol, 0, 0);
        }
        model->W_changed = 0;
    }
    return;
}



void ocp_nlp_cost_nls_precompute(void *config_, void *dims_, void *model_, void *opts_, void *memory_, void *work_)
{
    ocp_nlp_cost_nls_model *model = model_;
    ocp_nlp_cost_nls_memory *memory = memory_;
    ocp_nlp_cost_common_fill_capsule(memory->common, config_, dims_, model_, opts_, memory_, work_);
    model->W_changed = 1;
    ocp_nlp_cost_nls_update_W_factorization(config_, dims_, model_, opts_, memory_, work_);
    return;
}



void ocp_nlp_cost_nls_initialize(void *config_, void *dims_, void *model_, void *opts_,
                                 void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_nls_model *model = model_;
    ocp_nlp_cost_nls_memory *memory = memory_;

    ocp_nlp_cost_nls_cast_workspace(config_, dims_, opts_, work_);
    ocp_nlp_cost_nls_update_W_factorization(config_, dims_, model_, opts_, memory_, work_);

    ocp_nlp_cost_common_initialize(dims, model->common, memory->common);

    return;
}



void ocp_nlp_cost_nls_update_qp_matrices(void *config_, void *dims_, void *model_, void *opts_,
                                         void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_nls_model *model = model_;
    ocp_nlp_cost_common_opts *opts = opts_;
    ocp_nlp_cost_nls_memory *memory = memory_;
    ocp_nlp_cost_nls_workspace *work = work_;

    ocp_nlp_cost_nls_cast_workspace(config_, dims, opts_, work_);

    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;
    int ny = dims->ny;

    ext_fun_arg_t ext_fun_type_in[5];
    void *ext_fun_in[5];
    ext_fun_arg_t ext_fun_type_out[3];
    void *ext_fun_out[3];

    struct blasfeo_dvec_args x_in;  // input x of external fun;
    struct blasfeo_dvec_args u_in;  // input u of external fun;

    double prev_RSQ_factor = 0.0;
    if (opts->add_hess_contribution)
    {
        prev_RSQ_factor = 1.0;
    }

    if (opts->integrator_cost == 0)
    {
        x_in.x = memory->common->ux;
        u_in.x = memory->common->ux;

        x_in.xi = nu;
        u_in.xi = 0;

        ext_fun_type_in[0] = BLASFEO_DVEC_ARGS;
        ext_fun_in[0] = &x_in;
        ext_fun_type_in[1] = BLASFEO_DVEC_ARGS;
        ext_fun_in[1] = &u_in;
        ext_fun_type_in[2] = BLASFEO_DVEC;
        ext_fun_in[2] = memory->common->z_alg;
        ext_fun_type_in[3] = COLMAJ;
        ext_fun_in[3] = &model->t;

        ext_fun_type_out[0] = BLASFEO_DVEC;
        ext_fun_out[0] = &memory->res;  // fun: ny
        ext_fun_type_out[1] = BLASFEO_DMAT;
        ext_fun_out[1] = &memory->Jt;  // jac': (nu+nx) * ny
        ext_fun_type_out[2] = BLASFEO_DMAT;
        ext_fun_out[2] = &work->Vz;  // jac_yexpr_z:  ny * nz

        // evaluate external function
        model->nls_y_fun_jac->evaluate(model->nls_y_fun_jac, ext_fun_type_in, ext_fun_in,
                                    ext_fun_type_out, ext_fun_out);

        /* gradient */
        // res = res - y_ref
        blasfeo_daxpy(ny, -1.0, &model->y_ref, 0, &memory->res, 0, &memory->res, 0);

        // printf("W\n");
        // blasfeo_print_dmat(ny, ny, &model->W, 0, 0);

        // printf("res\n");
        // blasfeo_print_dvec(ny, &memory->res, 0);

        // tmp_ny = W * res
        blasfeo_dsymv_l(ny, 1.0, &model->W, 0, 0, &memory->res, 0,
                        0.0, &model->y_ref, 0, &work->tmp_ny, 0);

        if (nz > 0)
        {
            // Cy_tilde = Jt + dzdux_tran*Vz^T
            blasfeo_dgemm_nt(nu + nx, ny, nz, 1.0, memory->common->dzdux_tran, 0, 0,
                    &work->Vz, 0, 0, 1.0, &memory->Jt, 0, 0, &work->Cyt_tilde, 0, 0);

            // grad = Cyt_tilde * tmp_ny
            blasfeo_dgemv_n(nu+nx, ny, 1.0, &work->Cyt_tilde, 0, 0, &work->tmp_ny, 0,
                            0.0, &memory->common->grad, 0, &memory->common->grad, 0);

            // gauss-newton component update
            if (model->outer_hess_is_diag)
            {
                // tmp_nv_ny = W_chol_diag * Cyt_tilde
                blasfeo_dgemm_nd(nu + nx, ny, 1.0, &work->Cyt_tilde, 0, 0, &memory->W_chol_diag, 0, 0., &work->Cyt_tilde, 0, 0, &work->tmp_nv_ny, 0, 0);
            }
            else
            {
                // tmp_nv_ny = W_chol * Cyt_tilde
                blasfeo_dtrmm_rlnn(nu + nx, ny, 1.0, &memory->W_chol, 0, 0,
                                &work->Cyt_tilde, 0, 0, &work->tmp_nv_ny, 0, 0);
            }
        }
        else
        {
            // grad = Jt * tmp_ny
            blasfeo_dgemv_n(nu+nx, ny, 1.0, &memory->Jt, 0, 0, &work->tmp_ny, 0,
                            0.0, &memory->common->grad, 0, &memory->common->grad, 0);
            // gauss-newton component update
            if (model->outer_hess_is_diag)
            {
                // tmp_nv_ny = Jt * W_chol_diag
                blasfeo_dgemm_nd(nu + nx, ny, 1.0, &memory->Jt, 0, 0, &memory->W_chol_diag, 0, 0., &work->Cyt_tilde, 0, 0, &work->tmp_nv_ny, 0, 0);
            }
            else
            {
                // tmp_nv_ny = Jt * W_chol, where W_chol is lower triangular
                blasfeo_dtrmm_rlnn(nu+nx, ny, 1.0, &memory->W_chol, 0, 0, &memory->Jt, 0, 0,
                                    &work->tmp_nv_ny, 0, 0);
            }
        }

        // function
        memory->common->fun = 0.5 * blasfeo_ddot(ny, &work->tmp_ny, 0, &memory->res, 0);
        // printf("tmp_ny\n");
        // blasfeo_print_dvec(ny, &work->tmp_ny, 0);

        // printf("W_chol\n");
        // blasfeo_print_dmat(ny, ny, &memory->W_chol, 0, 0);

        // printf("Jt\n");
        // blasfeo_print_dmat(nu+nx, ny, &memory->Jt, 0, 0);


        /* hessian */
        if (!opts->exact_hess)
        {
            // RSQrq = scaling * tmp_nv_ny * tmp_nv_ny^T
            blasfeo_dsyrk_ln(nu+nx, ny, model->common->scaling, &work->tmp_nv_ny, 0, 0, &work->tmp_nv_ny, 0, 0,
                            prev_RSQ_factor, memory->common->RSQrq, 0, 0, memory->common->RSQrq, 0, 0);
            // TODO z coontributions?
        }
        else
        {
            // NOTE: only nz = 0 implemented, asserted in opts_update.

            // NOTE(oj): this should add the non-Gauss-Newton term to RSQrq,
            // the product < r, d2_d[x,u] r >, where the cost is 0.5 * norm2(r(x,u))^2
            // exact hessian of ls cost

            // ext_fun_[type_]in 0, 1, 2 are the same as before.
            ext_fun_type_in[3] = BLASFEO_DVEC;
            ext_fun_in[3] = &work->tmp_ny;  // fun: ny
            ext_fun_type_in[4] = COLMAJ;
            ext_fun_in[4] = &model->t;

            ext_fun_type_out[0] = BLASFEO_DMAT;
            ext_fun_out[0] = &work->tmp_nv_nv;   // hess*fun: (nu+nx) * (nu+nx)

            // evaluate external function
            model->nls_y_hess->evaluate(model->nls_y_hess, ext_fun_type_in, ext_fun_in,
                                    ext_fun_type_out, ext_fun_out);

            // RSQrq = scaling * (tmp_nv_nv + tmp_nv_ny * tmp_nv_ny^T)
            blasfeo_dsyrk_ln(nu+nx, ny, model->common->scaling, &work->tmp_nv_ny, 0, 0, &work->tmp_nv_ny, 0, 0,
                            prev_RSQ_factor, memory->common->RSQrq, 0, 0, memory->common->RSQrq, 0, 0);
            blasfeo_dgead(nu+nx, nu+nx, model->common->scaling, &work->tmp_nv_nv, 0, 0, memory->common->RSQrq, 0, 0);
        }
        // store y_ref, to be able to update the gradient if y_ref changes afterwards
        blasfeo_dveccp(ny, &model->y_ref, 0, &memory->y_ref_qp, 0);
    } // end if (opts->integrator_cost == 0)

    // slack update gradient and function value, and scale
    cost_common_update_gradient_with_slacks_and_scale(dims, model->common, memory->common);
    cost_common_add_slack_contributions_to_fun_and_scale(dims, model->common, memory->common, &work->tmp_2ns);

    return;
}



// Updates the gradient for a y_ref that changed since the last call to update_qp_matrices,
// e.g. between the preparation and feedback phase of RTI.
// The Gauss-Newton Hessian does not depend on y_ref. With exact_hess, the second order
// term of the residuals depends on y_ref and is not updated.
// Not supported with integrator_cost or nz > 0, where y_ref changes are only taken
// into account in the next call to update_qp_matrices.
void ocp_nlp_cost_nls_update_qp_vectors(void *config_, void *dims_, void *model_, void *opts_,
                                        void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_nls_model *model = model_;
    ocp_nlp_cost_common_opts *opts = opts_;
    ocp_nlp_cost_nls_memory *memory = memory_;
    ocp_nlp_cost_nls_workspace *work = work_;

    ocp_nlp_cost_nls_cast_workspace(config_, dims, opts_, work_);

    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;
    int ny = dims->ny;

    if (opts->integrator_cost || nz > 0 || ny == 0)
        return;

    // tmp_ny_2 = y_ref_qp - y_ref
    blasfeo_daxpy(ny, -1.0, &model->y_ref, 0, &memory->y_ref_qp, 0, &work->tmp_ny_2, 0);
    double delta_norm;
    blasfeo_dvecnrm_inf(ny, &work->tmp_ny_2, 0, &delta_norm);
    if (delta_norm == 0.0)
        return;

    // tmp_ny = W * (y_ref_qp - y_ref), i.e. the change of W * res
    blasfeo_dsymv_l(ny, 1.0, &model->W, 0, 0, &work->tmp_ny_2, 0,
                    0.0, &work->tmp_ny, 0, &work->tmp_ny, 0);

    // grad += scaling * Jt * tmp_ny
    blasfeo_dgemv_n(nu + nx, ny, model->common->scaling, &memory->Jt, 0, 0, &work->tmp_ny, 0,
                    1.0, &memory->common->grad, 0, &memory->common->grad, 0);

    blasfeo_dveccp(ny, &model->y_ref, 0, &memory->y_ref_qp, 0);
}


//   cost_fun  += weight * 0.5 * res^T W res
//   cost_grad += weight * J_stage^T W res
//   cost_hess += weight * J_stage^T W J_stage
// with res = y(xt, u, z, t) - y_ref and J_stage = dy_d[u,x] * S_forw_stage.
void ocp_nlp_cost_nls_add_integrator_stage_cost_grad_hess(void *cost_capsule,
        struct blasfeo_dvec *xt, double *u, struct blasfeo_dvec_args *z_alg,
        struct blasfeo_dmat *S_forw_stage, double t_current, double weight,
        struct blasfeo_dmat *cost_hess)
{
    ocp_nlp_cost_capsule *capsule = cost_capsule;
    ocp_nlp_cost_dims *dims = capsule->dims;
    ocp_nlp_cost_nls_model *model = capsule->model;
    ocp_nlp_cost_nls_memory *memory = capsule->memory;
    ocp_nlp_cost_nls_workspace *work = capsule->work;

    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;
    ext_fun_arg_t nls_y_fun_jac_type_in[4];
    void *nls_y_fun_jac_in[4];
    ext_fun_arg_t nls_y_fun_jac_type_out[3];
    void *nls_y_fun_jac_out[3];

    nls_y_fun_jac_type_in[0] = BLASFEO_DVEC;
    nls_y_fun_jac_in[0] = xt;
    nls_y_fun_jac_type_in[1] = COLMAJ;
    nls_y_fun_jac_in[1] = u;
    nls_y_fun_jac_type_in[2] = BLASFEO_DVEC_ARGS;
    nls_y_fun_jac_in[2] = z_alg;
    nls_y_fun_jac_type_in[3] = COLMAJ;
    nls_y_fun_jac_in[3] = &t_current;

    nls_y_fun_jac_type_out[0] = BLASFEO_DVEC;
    nls_y_fun_jac_out[0] = &memory->res;  // fun: ny
    nls_y_fun_jac_type_out[1] = BLASFEO_DMAT;
    nls_y_fun_jac_out[1] = &work->Cyt_tilde;;  // jac': (nu+nx) * ny
    // dy_dux^T
    nls_y_fun_jac_type_out[2] = BLASFEO_DMAT;
    nls_y_fun_jac_out[2] = &work->Vz;  // jac_yexpr_z:  ny * nz

    model->nls_y_fun_jac->evaluate(model->nls_y_fun_jac, nls_y_fun_jac_type_in, nls_y_fun_jac_in,
                        nls_y_fun_jac_type_out, nls_y_fun_jac_out);

    // res = res - y_ref
    blasfeo_daxpy(ny, -1.0, &model->y_ref, 0, &memory->res, 0, &memory->res, 0);

    // Chain rule with the forward sensitivities S_forw_stage = [dx/dx0, dx/du] (nx x (nx+nu)),
    // computed in transposed form ((nu+nx) x ny, [u, x] row order) to avoid dgemm_tn:
    // tmp_nv_ny = [dy_du^T + (dx/du)^T * dy_dx^T; (dx/dx0)^T * dy_dx^T]
    // S_forw_t = S_forw_stage^T
    blasfeo_dgetr(nx, nx+nu, S_forw_stage, 0, 0, &work->S_forw_t, 0, 0);
    // u part, in place: dy_du^T += (dx/du)^T * dy_dx^T (reads only the x rows of Cyt_tilde)
    blasfeo_dgemm_nn(nu, ny, nx, 1.0, &work->S_forw_t, nx, 0, &work->Cyt_tilde, nu, 0,
                     1.0, &work->Cyt_tilde, 0, 0, &work->Cyt_tilde, 0, 0);
    // x part: (dx/dx0)^T * dy_dx^T, via tmp_nv_ny since it overwrites its own input rows
    blasfeo_dgemm_nn(nx, ny, nx, 1.0, &work->S_forw_t, 0, 0, &work->Cyt_tilde, nu, 0,
                     0.0, &work->tmp_nv_ny, nu, 0, &work->tmp_nv_ny, nu, 0);
    blasfeo_dgecp(nx, ny, &work->tmp_nv_ny, nu, 0, &work->Cyt_tilde, nu, 0);

    if (model->outer_hess_is_diag)
    {
        // tmp_nv_ny = J^T * W_chol_diag
        blasfeo_dgemm_nd(nu+nx, ny, 1.0, &work->Cyt_tilde, 0, 0, &memory->W_chol_diag, 0,
                         0.0, &work->tmp_nv_ny, 0, 0, &work->tmp_nv_ny, 0, 0);
        // tmp_ny = W_chol_diag * res (componentwise)
        blasfeo_dvecmul(ny, &memory->W_chol_diag, 0, &memory->res, 0, &work->tmp_ny, 0);
    }
    else
    {
        // tmp_nv_ny = J^T * W_chol
        blasfeo_dtrmm_rlnn(nu+nx, ny, 1.0, &memory->W_chol, 0, 0, &work->Cyt_tilde, 0, 0,
                           &work->tmp_nv_ny, 0, 0);
        // tmp_ny = W_chol^T * res, so that ||tmp_ny||^2 = res^T W res
        blasfeo_dtrmv_ltn(ny, &memory->W_chol, 0, 0, &memory->res, 0, &work->tmp_ny, 0);
    }

    // cost_grad += weight * tmp_nv_ny * tmp_ny
    blasfeo_dgemv_n(nx+nu, ny, weight, &work->tmp_nv_ny, 0, 0, &work->tmp_ny, 0,
                    1.0, &memory->common->grad, 0, &memory->common->grad, 0);

    // cost_hess += weight * tmp_nv_ny * tmp_nv_ny^T
    blasfeo_dsyrk_ln(nx+nu, ny, weight, &work->tmp_nv_ny, 0, 0, &work->tmp_nv_ny, 0, 0,
                     1.0, cost_hess, 0, 0, cost_hess, 0, 0);

    // cost function value
    memory->common->fun += 0.5 * weight * blasfeo_ddot(ny, &work->tmp_ny, 0, &work->tmp_ny, 0);
}


// cost_fun += weight * 0.5 * res^T W res, with res = y(xt, u, z, t) - y_ref.
void ocp_nlp_cost_nls_add_integrator_stage_cost(void *cost_capsule,
        struct blasfeo_dvec *xt, double *u, struct blasfeo_dvec_args *z_alg,
        double t_current, double weight)
{
    ocp_nlp_cost_capsule *capsule = cost_capsule;
    ocp_nlp_cost_dims *dims = capsule->dims;
    ocp_nlp_cost_nls_model *model = capsule->model;
    ocp_nlp_cost_nls_memory *memory = capsule->memory;
    ocp_nlp_cost_nls_workspace *work = capsule->work;

    int ny = dims->ny;

    ext_fun_arg_t nls_y_fun_type_in[4];
    void *nls_y_fun_in[4];
    ext_fun_arg_t nls_y_fun_type_out[1];
    void *nls_y_fun_out[1];

    nls_y_fun_type_in[0] = BLASFEO_DVEC;
    nls_y_fun_in[0] = xt;
    nls_y_fun_type_in[1] = COLMAJ;
    nls_y_fun_in[1] = u;
    nls_y_fun_type_in[2] = BLASFEO_DVEC_ARGS;
    nls_y_fun_in[2] = z_alg;
    nls_y_fun_type_in[3] = COLMAJ;
    nls_y_fun_in[3] = &t_current;

    nls_y_fun_type_out[0] = BLASFEO_DVEC;
    nls_y_fun_out[0] = &memory->res;  // fun: ny

    if (model->nls_y_fun == 0)
    {
        printf("ocp_nlp_cost_nls_add_integrator_stage_cost: nls_y_fun is not provided. Exiting.\n");
        exit(1);
    }
    // evaluate external function
    model->nls_y_fun->evaluate(model->nls_y_fun, nls_y_fun_type_in, nls_y_fun_in,
                            nls_y_fun_type_out, nls_y_fun_out);

    // res = res - y_ref
    blasfeo_daxpy(ny, -1.0, &model->y_ref, 0, &memory->res, 0, &memory->res, 0);

    if (model->outer_hess_is_diag)
    {
        // tmp_ny = W_chol_diag * res (componentwise)
        blasfeo_dvecmul(ny, &memory->W_chol_diag, 0, &memory->res, 0, &work->tmp_ny, 0);
    }
    else
    {
        // tmp_ny = W_chol^T * res, so that ||tmp_ny||^2 = res^T W res
        blasfeo_dtrmv_ltn(ny, &memory->W_chol, 0, 0, &memory->res, 0, &work->tmp_ny, 0);
    }

    // cost function value
    memory->common->fun += 0.5 * weight * blasfeo_ddot(ny, &work->tmp_ny, 0, &work->tmp_ny, 0);
}


void ocp_nlp_cost_nls_compute_gradient(void *config_, void *dims_, void *model_, void *opts_,
                                 void *memory_, void *work_)
{
    printf("\nocp_nlp_cost_nls_compute_gradient not implemented.\n\n");
    exit(1);
}



void ocp_nlp_cost_nls_compute_fun(void *config_, void *dims_, void *model_,
                                  void *opts_, void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_nls_model *model = model_;
    ocp_nlp_cost_common_opts *opts = opts_;
    ocp_nlp_cost_nls_memory *memory = memory_;
    ocp_nlp_cost_nls_workspace *work = work_;

    struct blasfeo_dvec *ux = memory->common->ux;

    ocp_nlp_cost_nls_cast_workspace(config_, dims, opts_, work_);

    int nu = dims->nu;
    int ny = dims->ny;

    if (opts->integrator_cost == 0)
    {
        ext_fun_arg_t nls_y_fun_type_in[4];
        void *nls_y_fun_in[4];
        ext_fun_arg_t nls_y_fun_type_out[1];
        void *nls_y_fun_out[1];

        struct blasfeo_dvec_args x_in;  // input x of external fun;
        struct blasfeo_dvec_args u_in;  // input u of external fun;

        x_in.x = ux;
        x_in.xi = nu;

        u_in.x = ux;
        u_in.xi = 0;

        nls_y_fun_type_in[0] = BLASFEO_DVEC_ARGS;
        nls_y_fun_in[0] = &x_in;

        nls_y_fun_type_in[1] = BLASFEO_DVEC_ARGS;
        nls_y_fun_in[1] = &u_in;

        nls_y_fun_type_in[2] = BLASFEO_DVEC;
        nls_y_fun_in[2] = memory->common->z_alg;

        nls_y_fun_type_in[3] = COLMAJ;
        nls_y_fun_in[3] = &model->t;

        nls_y_fun_type_out[0] = BLASFEO_DVEC;
        nls_y_fun_out[0] = &memory->res;  // fun: ny

        if (model->nls_y_fun == 0)
        {
            printf("ocp_nlp_cost_nls_compute_fun: nls_y_fun is not provided. Exiting.\n");
            exit(1);
        }
        // evaluate external function
        model->nls_y_fun->evaluate(model->nls_y_fun, nls_y_fun_type_in, nls_y_fun_in,
                                nls_y_fun_type_out, nls_y_fun_out);

        // res = res - y_ref
        blasfeo_daxpy(ny, -1.0, &model->y_ref, 0, &memory->res, 0, &memory->res, 0);

        if (model->outer_hess_is_diag)
        {
            // tmp_ny = W_chol_diag * nls_res (componentwise)
            blasfeo_dvecmul(ny, &memory->W_chol_diag, 0, &memory->res, 0, &work->tmp_ny, 0);
        }
        else
        {
            // tmp_ny = W_chol * nls_res
            blasfeo_dtrmv_ltn(ny, &memory->W_chol, 0, 0, &memory->res, 0, &work->tmp_ny, 0);
        }

        memory->common->fun = 0.5 * blasfeo_ddot(ny, &work->tmp_ny, 0, &work->tmp_ny, 0);
    }

    // slack update function value and scale
    cost_common_add_slack_contributions_to_fun_and_scale(dims, model->common, memory->common, &work->tmp_2ns);

    return;

}

void ocp_nlp_cost_nls_compute_adj_sol_sens_pdiff(void *config_, void *dims_, void *model_,
                                       void *opts_, void *memory_, void *work_)
{
    printf("ocp_nlp_cost_nls_compute_adj_sol_sens_pdiff: not implemented yet.\n");
    exit(1);
}

void ocp_nlp_cost_nls_compute_jac_p(void *config_, void *dims, void *model_, void *opts_, void *memory_, void *work_)
{
    printf("ocp_nlp_cost_nls_compute_jac_p: not implemented.\n");
    exit(1);
}


void ocp_nlp_cost_nls_eval_grad_p(void *config_, void *dims, void *model_, void *opts_, void *memory_, void *work_, struct blasfeo_dvec *out)
{
    printf("ocp_nlp_cost_nls_eval_grad_p: not implemented.\n");
    exit(1);
}


size_t ocp_nlp_cost_nls_get_external_fun_workspace_requirement(void *config_, void *dims_, void *opts_, void *model_)
{
    ocp_nlp_cost_nls_model *model = model_;

    size_t size = 0;
    size_t tmp_size;

    tmp_size = external_function_get_workspace_requirement_if_defined(model->nls_y_fun);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->nls_y_fun_jac);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->nls_y_hess);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->common->slack_penalty_fun_zZ);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->common->slack_penalty_hess_s_p);
    size = size > tmp_size ? size : tmp_size;

    return size;
}


void ocp_nlp_cost_nls_set_external_fun_workspaces(void *config_, void *dims_, void *opts_, void *model_, void *workspace_)
{
    ocp_nlp_cost_nls_model *model = model_;
    external_function_set_fun_workspace_if_defined(model->nls_y_fun, workspace_);
    external_function_set_fun_workspace_if_defined(model->nls_y_fun_jac, workspace_);
    external_function_set_fun_workspace_if_defined(model->nls_y_hess, workspace_);
    external_function_set_fun_workspace_if_defined(model->common->slack_penalty_fun_zZ, workspace_);
    external_function_set_fun_workspace_if_defined(model->common->slack_penalty_hess_s_p, workspace_);
}


void ocp_nlp_cost_nls_config_initialize_default(void *config_, int stage)
{
    ocp_nlp_cost_config *config = config_;

    config->dims_calculate_size = &ocp_nlp_cost_dims_calculate_size;
    config->dims_assign = &ocp_nlp_cost_dims_assign;
    config->dims_set = &ocp_nlp_cost_dims_set;
    config->dims_get = &ocp_nlp_cost_dims_get;
    config->model_calculate_size = &ocp_nlp_cost_nls_model_calculate_size;
    config->model_assign = &ocp_nlp_cost_nls_model_assign;
    config->model_set = &ocp_nlp_cost_nls_model_set;
    config->model_get = &ocp_nlp_cost_nls_model_get;
    config->opts_calculate_size = &ocp_nlp_cost_common_opts_calculate_size;
    config->opts_assign = &ocp_nlp_cost_common_opts_assign;
    config->opts_initialize_default = &ocp_nlp_cost_common_opts_initialize_default;
    config->opts_update = &ocp_nlp_cost_nls_opts_update;
    config->opts_set = &ocp_nlp_cost_common_opts_set;
    config->opts_get = &ocp_nlp_cost_common_opts_get;
    config->memory_calculate_size = &ocp_nlp_cost_nls_memory_calculate_size;
    config->memory_assign = &ocp_nlp_cost_nls_memory_assign;
    config->memory_get = &ocp_nlp_cost_nls_memory_get;
    config->memory_set = &ocp_nlp_cost_nls_memory_set;
    config->workspace_calculate_size = &ocp_nlp_cost_nls_workspace_calculate_size;
    config->get_external_fun_workspace_requirement = &ocp_nlp_cost_nls_get_external_fun_workspace_requirement;
    config->set_external_fun_workspaces = &ocp_nlp_cost_nls_set_external_fun_workspaces;
    config->initialize = &ocp_nlp_cost_nls_initialize;
    config->update_qp_matrices = &ocp_nlp_cost_nls_update_qp_matrices;
    config->add_integrator_stage_cost_grad_hess = &ocp_nlp_cost_nls_add_integrator_stage_cost_grad_hess;
    config->add_integrator_stage_cost = &ocp_nlp_cost_nls_add_integrator_stage_cost;
    config->update_qp_vectors = &ocp_nlp_cost_nls_update_qp_vectors;
    config->compute_fun = &ocp_nlp_cost_nls_compute_fun;
    config->compute_jac_p = &ocp_nlp_cost_nls_compute_jac_p;
    config->compute_gradient = &ocp_nlp_cost_nls_compute_gradient;
    config->eval_grad_p = &ocp_nlp_cost_nls_eval_grad_p;
    config->compute_adj_sol_sens_pdiff = &ocp_nlp_cost_nls_compute_adj_sol_sens_pdiff;
    config->config_initialize_default = &ocp_nlp_cost_nls_config_initialize_default;
    config->precompute = &ocp_nlp_cost_nls_precompute;
    config->stage = stage;

    return;
}
