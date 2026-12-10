/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */


/*
 * Description: linear least-squares (LLS) cost module (ocp_nlp)
 *
 * min_w (Vx*x + Vu*u + Vz*z - yref)^T * W * (Vx*x + Vu*u + Vz*z - yref),
 *
 */

#include "acados/ocp_nlp/ocp_nlp_cost_ls.h"
#include "acados/ocp_nlp/ocp_nlp_cost_common.h"

#include <assert.h>
#include <stdlib.h>
#include <string.h>

// blasfeo
#include "blasfeo_d_aux.h"
#include "blasfeo_d_blas.h"
// acados
#include "acados/utils/mem.h"


/************************************************
 * model
 ************************************************/

acados_size_t ocp_nlp_cost_ls_model_calculate_size(void *config_, void *dims_)
{
    ocp_nlp_cost_dims *dims = dims_;

    // extract dims
    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;
    int ny = dims->ny;

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_cost_ls_model);

    size += 1 * 64;  // blasfeo_mem align

    size += 1 * blasfeo_memsize_dmat(ny, ny);           // W
    size += 1 * blasfeo_memsize_dmat(nu + nx, ny);      // Cyt
    size += 1 * blasfeo_memsize_dmat(nz, ny);           // Vz
    size += 1 * blasfeo_memsize_dvec(ny);               // y_ref
    size += ocp_nlp_cost_common_model_calculate_size(dims);  // common
    make_int_multiple_of(8, &size);

    return size;
}



void *ocp_nlp_cost_ls_model_assign(void *config_, void *dims_, void *raw_memory)
{
    ocp_nlp_cost_dims *dims = dims_;

    char *c_ptr = (char *) raw_memory;

    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;
    int ny = dims->ny;

    // struct
    ocp_nlp_cost_ls_model *model = (ocp_nlp_cost_ls_model *) c_ptr;
    c_ptr += sizeof(ocp_nlp_cost_ls_model);

    // blasfeo_mem align
    align_char_to(64, &c_ptr);

    // blasfeo_dmat
    // W
    assign_and_advance_blasfeo_dmat_mem(ny, ny, &model->W, &c_ptr);

    // Cyt
    assign_and_advance_blasfeo_dmat_mem(nu + nx, ny, &model->Cyt, &c_ptr);
    blasfeo_dgese(nu+nx, ny, 0.0, &model->Cyt, 0, 0);

    // Vz
    assign_and_advance_blasfeo_dmat_mem(ny, nz, &model->Vz, &c_ptr);
    blasfeo_dgese(ny, nz, 0.0, &model->Vz, 0, 0);

    // blasfeo_dvec
    // y_ref
    assign_and_advance_blasfeo_dvec_mem(ny, &model->y_ref, &c_ptr);
    blasfeo_dvecse(ny, 0.0, &model->y_ref, 0);

    // common
    model->common = ocp_nlp_cost_common_model_assign(dims, &c_ptr);

    // initialize to 1 to update Hessian in precompute
    model->W_changed = 1;
    model->Cyt_or_scaling_changed = 0;

    // assert
    assert((char *) raw_memory +
        ocp_nlp_cost_ls_model_calculate_size(config_, dims) >= c_ptr);

    return model;
}



int ocp_nlp_cost_ls_model_set(void *config_, void *dims_, void *model_,
                                 const char *field, void *value_)
{
    int status = ACADOS_SUCCESS;

    if ( !config_ || !dims_ || !model_ || !value_ )
    {
        printf("ocp_nlp_cost_ls_model_set: got NULL pointer, setting field %s\n", field);
        printf("config %p, dims %p model %p, value %p \n", config_, dims_, model_, value_);
        exit(1);
    }

    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_ls_model *model = model_;

    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;
    int nz = dims->nz;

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
    else if (!strcmp(field, "Cyt"))
    {
        double *Cyt_col_maj = (double *) value_;
        blasfeo_pack_dmat(nx + nu, dims->ny, Cyt_col_maj, nx + nu,
            &model->Cyt, 0, 0);
        model->Cyt_or_scaling_changed = 1;
    }
    else if (!strcmp(field, "Vx"))
    {
        double *Vx_col_maj = (double *) value_;
        blasfeo_pack_tran_dmat(ny, nx, Vx_col_maj, ny, &model->Cyt, nu, 0);
        model->Cyt_or_scaling_changed = 1;
    }
    else if (!strcmp(field, "Vu"))
    {
        double *Vu_col_maj = (double *) value_;
        blasfeo_pack_tran_dmat(ny, nu, Vu_col_maj, ny, &model->Cyt, 0, 0);
        model->Cyt_or_scaling_changed = 1;
    }
    // TODO(andrea): inconsistent order x, u, z. Make x, z, u later!
    else if (!strcmp(field, "Vz"))
    {
        double *Vz_col_maj = (double *) value_;
        blasfeo_pack_dmat(ny, nz, Vz_col_maj, ny, &model->Vz, 0, 0);
    }
    else if (!strcmp(field, "y_ref") || !strcmp(field, "yref"))
    {
        double *y_ref = (double *) value_;
        blasfeo_pack_dvec(ny, y_ref, 1, &model->y_ref, 0);
    }
    else if (!strcmp(field, "scaling"))
    {
        ocp_nlp_cost_common_model_set(dims, model->common, field, value_);
        model->Cyt_or_scaling_changed = 1;
    }
    else if (ocp_nlp_cost_common_model_set(dims, model->common, field, value_))
    {
        // Zl, Zu, z, zl, zu handled by common setter
    }
    else
    {
        printf("\nerror: field %s not available in ocp_nlp_cost_ls_model_set\n", field);
        exit(1);
    }
    return status;
}


int ocp_nlp_cost_ls_model_get(void *config_, void *dims_, void *model_,
                                 const char *field, void *value_)
{
    int status = ACADOS_SUCCESS;

    if ( !config_ || !dims_ || !model_ || !value_ )
    {
        printf("ocp_nlp_cost_ls_model_set: got NULL pointer, setting field %s\n", field);
        printf("config %p, dims %p model %p, value %p \n", config_, dims_, model_, value_);
        exit(1);
    }

    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_ls_model *model = model_;

    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;
    int nz = dims->nz;

    double * value = (double *) value_;

    if (!strcmp(field, "W"))
    {
        blasfeo_unpack_dmat(ny, ny, &model->W, 0, 0, value, ny);
    }
    else if (!strcmp(field, "Cyt"))
    {
        blasfeo_unpack_dmat(nx+nu, ny,  &model->Cyt, 0, 0, value, nx+nu);
    }
    else if (!strcmp(field, "Vx"))
    {
        blasfeo_unpack_tran_dmat(nx, ny, &model->Cyt, nu, 0, value, ny);
    }
    else if (!strcmp(field, "Vu"))
    {
        blasfeo_unpack_tran_dmat(nu, ny, &model->Cyt, 0, 0, value, ny);
    }
    // TODO(andrea): inconsistent order x, u, z. Make x, z, u later!
    else if (!strcmp(field, "Vz"))
    {
        blasfeo_unpack_dmat(ny, nz, &model->Vz, 0, 0, value, ny);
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
        printf("\nerror: field %s not available in ocp_nlp_cost_ls_model_get\n", field);
        exit(1);
    }
    return status;
}


/************************************************
 * options
 ************************************************/
// NOTE: the exact hessian is always computed for the ls cost,
//       the "exact_hess" option is ignored (checked in ocp_nlp_cost_ls_opts_update).


void ocp_nlp_cost_ls_opts_update(void *config_, void *dims_, void *opts_)
{
    // NOTE: the LLS cost always uses a Gauss-Newton Hessian approximation which is exact
    // ignore "exact_hess" option

    return;
}


/************************************************
 * memory
 ************************************************/


acados_size_t ocp_nlp_cost_ls_memory_calculate_size(void *config_,
    void *dims_, void *opts_)
{
    ocp_nlp_cost_dims *dims = dims_;

    // extract dims
    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_cost_ls_memory);

    size += 1 * blasfeo_memsize_dmat(nu + nx, nu + nx);  // hess
    size += 1 * blasfeo_memsize_dmat(ny, ny);            // W_chol
    size += 1 * blasfeo_memsize_dvec(ny);                // res
    size += 1 * blasfeo_memsize_dvec(ny);                // y_eval
    size += 1 * blasfeo_memsize_dvec(ny);                // y_ref_used
    size += ocp_nlp_cost_common_memory_calculate_size(dims);
    size += 1 * blasfeo_memsize_dvec(ny);                // W_chol_diag

    size += 1 * 64;  // blasfeo_mem align

    return size;
}



void *ocp_nlp_cost_ls_memory_assign(void *config_, void *dims_, void *opts_,
    void *raw_memory)
{
    ocp_nlp_cost_dims *dims = dims_;

    char *c_ptr = (char *) raw_memory;

    // extract dims
    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;

    // struct
    ocp_nlp_cost_ls_memory *memory = (ocp_nlp_cost_ls_memory *) c_ptr;
    c_ptr += sizeof(ocp_nlp_cost_ls_memory);

    // blasfeo_mem align
    align_char_to(64, &c_ptr);

    // hess
    assign_and_advance_blasfeo_dmat_mem(nu + nx, nu + nx, &memory->hess, &c_ptr);
    // W_chol
    assign_and_advance_blasfeo_dmat_mem(ny, ny, &memory->W_chol, &c_ptr);
    // W_chol_diag
    assign_and_advance_blasfeo_dvec_mem(ny, &memory->W_chol_diag, &c_ptr);
    // res
    assign_and_advance_blasfeo_dvec_mem(ny, &memory->res, &c_ptr);
    // y_eval
    assign_and_advance_blasfeo_dvec_mem(ny, &memory->y_eval, &c_ptr);
    blasfeo_dvecse(ny, 0.0, &memory->y_eval, 0);
    // y_ref_used
    assign_and_advance_blasfeo_dvec_mem(ny, &memory->y_ref_used, &c_ptr);
    blasfeo_dvecse(ny, 0.0, &memory->y_ref_used, 0);
    // common
    memory->common = ocp_nlp_cost_common_memory_assign(dims, &c_ptr);

    assert((char *) raw_memory +
        ocp_nlp_cost_ls_memory_calculate_size(config_, dims, opts_) >= c_ptr);

    return memory;
}



void *ocp_nlp_cost_ls_memory_get(void *memory_, const char *field)
{
    ocp_nlp_cost_ls_memory *memory = memory_;

    void *out = ocp_nlp_cost_common_memory_get(memory->common, field);
    if (out)
    {
        return out;
    }

    printf("\nerror: field %s not available in ocp_nlp_cost_ls_memory_get\n", field);
    exit(1);
}

void ocp_nlp_cost_ls_memory_set(void *config_, void *dims_, void *memory_, const char *field, void *value)
{
    ocp_nlp_cost_ls_memory *memory = memory_;

    if (!ocp_nlp_cost_common_memory_set(memory->common, field, value))
    {
        printf("\nerror: field %s not available in ocp_nlp_cost_ls_memory_set\n", field);
        exit(1);
    }
}



/************************************************
 * workspace
 ************************************************/



acados_size_t ocp_nlp_cost_ls_workspace_calculate_size(void *config_,
    void *dims_, void *opts_)
{
    ocp_nlp_cost_dims *dims = dims_;

    // extract dims
    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;
    int ns = dims->ns;
    int nz = dims->nz;

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_cost_ls_workspace);

    size += 1 * blasfeo_memsize_dmat(nu + nx, ny);  // tmp_nv_ny
    size += 1 * blasfeo_memsize_dmat(nu + nx, ny);  // Cyt_tilde
    size += 1 * blasfeo_memsize_dmat(nu + nx, nz);  // dzdux_tran
    size += 1 * blasfeo_memsize_dvec(ny);           // tmp_ny
    size += 1 * blasfeo_memsize_dvec(2*ns);         // tmp_2ns
    size += 1 * blasfeo_memsize_dvec(nz);           // tmp_nz
    size += 1 * blasfeo_memsize_dvec(ny);           // y_ref_tilde

    size += 1 * 64;  // blasfeo_mem align

    return size;
}



static void ocp_nlp_cost_ls_cast_workspace(void *config_,
    void *dims_, void *opts_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_ls_workspace *work = work_;

    // extract dims
    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;
    int ns = dims->ns;
    int nz = dims->nz;

    char *c_ptr = (char *) work_;
    c_ptr += sizeof(ocp_nlp_cost_ls_workspace);

    // blasfeo_mem align
    align_char_to(64, &c_ptr);

    // tmp_nv_ny
    assign_and_advance_blasfeo_dmat_mem(nu + nx, ny, &work->tmp_nv_ny, &c_ptr);

    // Cyt_tilde
    assign_and_advance_blasfeo_dmat_mem(nu + nx, ny, &work->Cyt_tilde, &c_ptr);

    // dzdux_tran
    assign_and_advance_blasfeo_dmat_mem(nu + nx, nz, &work->dzdux_tran, &c_ptr);

    // tmp_ny
    assign_and_advance_blasfeo_dvec_mem(ny, &work->tmp_ny, &c_ptr);

    // tmp_2ns
    assign_and_advance_blasfeo_dvec_mem(2*ns, &work->tmp_2ns, &c_ptr);

    // tmp_nz
    assign_and_advance_blasfeo_dvec_mem(nz, &work->tmp_nz, &c_ptr);

    // y_ref_tilde
    assign_and_advance_blasfeo_dvec_mem(ny, &work->y_ref_tilde, &c_ptr);

    assert((char *) work + ocp_nlp_cost_ls_workspace_calculate_size(config_, dims, opts_) >= c_ptr);

    return;
}



/************************************************
 * functions
 ************************************************/



static void ocp_nlp_cost_ls_update_W_factorization(void *config_, void *dims_, void *model_, void *opts_, void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_ls_model *model = model_;
    ocp_nlp_cost_ls_memory *memory = memory_;
    ocp_nlp_cost_ls_workspace *work = work_;

    ocp_nlp_cost_ls_cast_workspace(config_, dims, opts_, work_);

    int nx = dims->nx;
    int nu = dims->nu;
    int ny = dims->ny;

    // refactorize Hessian only if W has changed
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
        model->Cyt_or_scaling_changed = 1; // execute lower part
    }
    if (model->Cyt_or_scaling_changed)
    {
        if (model->outer_hess_is_diag)
        {
            // tmp_nv_ny = W_chol_diag * Cyt
            blasfeo_dgemm_nd(nu + nx, ny, 1.0, &model->Cyt, 0, 0, &memory->W_chol_diag, 0, 0., &model->Cyt, 0, 0, &work->tmp_nv_ny, 0, 0);
        }
        else
        {
            // tmp_nv_ny = W_chol * Cyt
            blasfeo_dtrmm_rlnn(nu + nx, ny, 1.0, &memory->W_chol, 0, 0,
                            &model->Cyt, 0, 0, &work->tmp_nv_ny, 0, 0);
        }

        // hess = scaling * tmp_nv_ny * tmp_nv_ny^T
        blasfeo_dsyrk_ln(nu+nx, ny, model->common->scaling, &work->tmp_nv_ny, 0, 0,
            &work->tmp_nv_ny, 0, 0, 0.0, &memory->hess, 0, 0, &memory->hess, 0, 0);

        model->Cyt_or_scaling_changed = 0;
    }
    return;
}



void ocp_nlp_cost_ls_precompute(void *config_, void *dims_, void *model_, void *opts_, void *memory_, void *work_)
{
    ocp_nlp_cost_ls_model *model = model_;
    ocp_nlp_cost_ls_memory *memory = memory_;
    ocp_nlp_cost_common_fill_capsule(memory->common, config_, dims_, model_, opts_, memory_, work_);
    model->W_changed = 1;
    ocp_nlp_cost_ls_update_W_factorization(config_, dims_, model_, opts_, memory_, work_);
    return;
}



void ocp_nlp_cost_ls_initialize(void *config_, void *dims_, void *model_,
    void *opts_, void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_ls_model *model = model_;
    ocp_nlp_cost_ls_memory *memory = memory_;

    ocp_nlp_cost_ls_cast_workspace(config_, dims_, opts_, work_);
    ocp_nlp_cost_ls_update_W_factorization(config_, dims_, model_, opts_, memory_, work_);

    ocp_nlp_cost_common_initialize(dims, model->common, memory->common);

    return;
}



void ocp_nlp_cost_ls_update_qp_matrices(void *config_, void *dims_,
    void *model_, void *opts_, void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_ls_model *model = model_;
    // ocp_nlp_cost_ls_opts *opts = opts_;
    ocp_nlp_cost_ls_memory *memory = memory_;
    ocp_nlp_cost_ls_workspace *work = work_;

    ocp_nlp_cost_ls_cast_workspace(config_, dims, opts_, work_);

    int nx = dims->nx;
    int nu = dims->nu;
    int nz = dims->nz;
    int ny = dims->ny;

    struct blasfeo_dmat *Cyt = &model->Cyt;
    ocp_nlp_cost_common_opts *opts = opts_;

    blasfeo_dveccp(ny, &model->y_ref, 0, &memory->y_ref_used, 0);

    if (opts->integrator_cost)
    {
        cost_common_update_gradient_with_slacks_and_scale(dims, model->common, memory->common);
        cost_common_add_slack_contributions_to_fun_and_scale(dims, model->common,
                memory->common, &work->tmp_2ns);
        return;
    }

    if (nz > 0)
    { // eliminate algebraic variables and update Cyt and y_ref

        // Cyt_tilde = Cyt + dzdux_tran*Vz^T
        blasfeo_dgemm_nt(nu + nx, ny, nz, 1.0, memory->common->dzdux_tran, 0, 0,
                &model->Vz, 0, 0, 1.0, &model->Cyt, 0, 0, &work->Cyt_tilde, 0, 0);

        // tmp_nz = (dzdx*x + dzdu*u - z)
        blasfeo_dgemv_t(nx + nu, nz, 1.0, memory->common->dzdux_tran,
                0, 0, memory->common->ux, 0, -1.0, memory->common->z_alg, 0, &work->tmp_nz, 0);
        // y_ref_tilde = y_ref + Vz * tmp_nz
        blasfeo_dgemv_n(ny, nz, +1.0, &model->Vz,
                0, 0, &work->tmp_nz, 0, 1.0, &model->y_ref, 0, &work->y_ref_tilde, 0);

        // tmp_nv_ny = W_chol * Cyt_tilde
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

        // add hessian of the cost contribution
        double prev_RSQ_factor = 0.0;
        if (opts->add_hess_contribution)
        {
            prev_RSQ_factor = 1.0;
        }
        if (opts->compute_hess)
        {
            // RSQrq = scaling * tmp_nv_ny * tmp_nv_ny^T
            blasfeo_dsyrk_ln(nu + nx, ny, model->common->scaling, &work->tmp_nv_ny, 0, 0, &work->tmp_nv_ny,
                                0, 0, prev_RSQ_factor, memory->common->RSQrq, 0, 0, memory->common->RSQrq, 0, 0);
        }

        // compute gradient, function
        // y_eval = Cyt_tilde^T * ux - Vz * tmp_nz
        blasfeo_dgemv_n(ny, nz, -1.0, &model->Vz, 0, 0, &work->tmp_nz, 0,
                0.0, &memory->y_eval, 0, &memory->y_eval, 0);
        blasfeo_dgemv_t(nu + nx, ny, 1.0, &work->Cyt_tilde, 0, 0, memory->common->ux,
                0, 1.0, &memory->y_eval, 0, &memory->y_eval, 0);
        // res = y_eval - y_ref
        blasfeo_daxpy(ny, -1.0, &model->y_ref, 0, &memory->y_eval, 0, &memory->res, 0);

        Cyt = &work->Cyt_tilde;
        // TODO what about the exact hessian in the case of nz>0 ???
    }
    else // nz == 0
    {
        if (opts->compute_hess)
        {
            if (opts->add_hess_contribution)
            {
                // add
                blasfeo_dgead(nx + nu, nx + nu, 1.0, &memory->hess, 0, 0, memory->common->RSQrq, 0, 0);
            }
            else
            {
                // write cost contribution into hessian
                blasfeo_dgecp(nx + nu, nx + nu, &memory->hess, 0, 0, memory->common->RSQrq, 0, 0);
            }
        }

        // compute gradient, function
        // y_eval = Cyt^T * ux
        blasfeo_dgemv_t(nu + nx, ny, 1.0, &model->Cyt, 0, 0, memory->common->ux, 0,
                        0.0, &memory->y_eval, 0, &memory->y_eval, 0);
        // res = y_eval - y_ref
        blasfeo_daxpy(ny, -1.0, &model->y_ref, 0, &memory->y_eval, 0, &memory->res, 0);

    }
    // tmp_ny = W * res
    blasfeo_dsymv_l(ny, 1.0, &model->W, 0, 0, &memory->res, 0,
                    0.0, &model->y_ref, 0, &work->tmp_ny, 0);

    // grad = Cyt_tilde * tmp_ny
    blasfeo_dgemv_n(nu + nx, ny, 1.0, Cyt, 0, 0, &work->tmp_ny, 0,
                    0.0, memory->common->ux, 0, &memory->common->grad, 0);

    memory->common->fun = 0.5 * blasfeo_ddot(ny, &work->tmp_ny, 0, &memory->res, 0);

    cost_common_update_gradient_with_slacks_and_scale(dims, model->common, memory->common);
    cost_common_add_slack_contributions_to_fun_and_scale(dims, model->common, memory->common, &work->tmp_2ns);

    return;
}


void ocp_nlp_cost_ls_update_qp_vectors(void *config_, void *dims_,
    void *model_, void *opts_, void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_ls_model *model = model_;
    ocp_nlp_cost_common_opts *opts = opts_;
    ocp_nlp_cost_ls_memory *memory = memory_;
    ocp_nlp_cost_ls_workspace *work = work_;

    int nx = dims->nx;
    int nu = dims->nu;
    int nz = dims->nz;
    int ny = dims->ny;

    bool y_ref_changed = false;
    for (int i = 0; i < ny; i++)
    {
        if (BLASFEO_DVECEL(&model->y_ref, i) != BLASFEO_DVECEL(&memory->y_ref_used, i))
        {
            y_ref_changed = true;
            break;
        }
    }
    if (!y_ref_changed)
    {
        return;
    }

    if (opts->integrator_cost)
    {
#ifndef ACADOS_SILENT
        printf("ocp_nlp_cost_ls_update_qp_vectors: updating y_ref between preparation and feedback phase is not supported with integrator_cost != 0.\n");
#endif
        return;
    }

    ocp_nlp_cost_ls_cast_workspace(config_, dims, opts_, work_);

    struct blasfeo_dmat *Cyt = &model->Cyt;
    if (nz > 0)
    {
        // Cyt_tilde = Cyt + dzdux_tran * Vz^T
        blasfeo_dgemm_nt(nu + nx, ny, nz, 1.0, memory->common->dzdux_tran, 0, 0,
                &model->Vz, 0, 0, 1.0, &model->Cyt, 0, 0, &work->Cyt_tilde, 0, 0);
        Cyt = &work->Cyt_tilde;
    }

    // res = y_eval - y_ref
    blasfeo_daxpy(ny, -1.0, &model->y_ref, 0, &memory->y_eval, 0, &memory->res, 0);
    blasfeo_dveccp(ny, &model->y_ref, 0, &memory->y_ref_used, 0);

    // tmp_ny = W * res
    blasfeo_dsymv_l(ny, 1.0, &model->W, 0, 0, &memory->res, 0,
                    0.0, &model->y_ref, 0, &work->tmp_ny, 0);

    // grad = Cyt * tmp_ny
    blasfeo_dgemv_n(nu + nx, ny, 1.0, Cyt, 0, 0, &work->tmp_ny, 0,
                    0.0, memory->common->ux, 0, &memory->common->grad, 0);

    memory->common->fun = 0.5 * blasfeo_ddot(ny, &work->tmp_ny, 0, &memory->res, 0);

    cost_common_update_gradient_with_slacks_and_scale(dims, model->common, memory->common);
    cost_common_add_slack_contributions_to_fun_and_scale(dims, model->common, memory->common, &work->tmp_2ns);

    return;
}


void ocp_nlp_cost_ls_compute_gradient(void *config_, void *dims_, void *model_, void *opts_,
                                 void *memory_, void *work_)
{
    printf("\nocp_nlp_cost_ls_compute_gradient not implemented.\n\n");
    exit(1);
}


void ocp_nlp_cost_ls_compute_fun(void *config_, void *dims_, void *model_, void *opts_,
                                 void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_ls_model *model = model_;
    // ocp_nlp_cost_ls_opts *opts = opts_;
    ocp_nlp_cost_ls_memory *memory = memory_;
    ocp_nlp_cost_ls_workspace *work = work_;

    ocp_nlp_cost_ls_cast_workspace(config_, dims, opts_, work_);
    int nx = dims->nx;
    int nu = dims->nu;
    int nz = dims->nz;
    int ny = dims->ny;
    ocp_nlp_cost_common_opts *opts = opts_;

    struct blasfeo_dvec *ux = memory->common->ux;

    if (opts->integrator_cost)
    {
        cost_common_add_slack_contributions_to_fun_and_scale(dims, model->common,
                memory->common, &work->tmp_2ns);
        return;
    }

    // TODO should this overwrite memory->{res,fun,...} (as now) or not ????
    if (nz > 0)
    {
        // update Cyt: Cyt_tilde = Cyt + dzdux_tran*Vz^T
        blasfeo_dgemm_nt(nu + nx, ny, nz, 1.0, memory->common->dzdux_tran, 0, 0,
                &model->Vz, 0, 0, 1.0, &model->Cyt, 0, 0, &work->Cyt_tilde, 0, 0);

        // tmp_nz = (dzdx*x + dzdu*u - z)
        blasfeo_dgemv_t(nx + nu, nz, 1.0, memory->common->dzdux_tran,
                0, 0, memory->common->ux, 0, -1.0, memory->common->z_alg, 0, &work->tmp_nz, 0);
        // y_ref_tilde = y_ref + Vz * tmp_nz
        blasfeo_dgemv_n(ny, nz, +1.0, &model->Vz,
                0, 0, &work->tmp_nz, 0, 1.0, &model->y_ref, 0, &work->y_ref_tilde, 0);

        // res = \tilde{V}_x * x + \tilde{V}_u * u - y_ref_tilde
        blasfeo_dgemv_t(nu + nx, ny, 1.0, &work->Cyt_tilde, 0, 0, memory->common->ux,
                0, -1.0, &work->y_ref_tilde, 0, &memory->res, 0);

        // printf("ls cost: Cyt_tilde\n");
        // blasfeo_print_exp_dmat(nu + nx, ny, &work->Cyt_tilde, 0, 0);
        // printf("ls cost: z\n");
        // blasfeo_print_exp_dvec(nz, memory->common->z_alg, 0);
        // printf("ls cost: dzdux_tran\n");
        // blasfeo_print_exp_dmat(nx + nu, nz, memory->common->dzdux_tran, 0, 0);
    }
    else
    {
        // res = Cy * ux - yref
        blasfeo_dgemv_t(nu+nx, ny, 1.0, &model->Cyt, 0, 0, ux, 0, -1.0,
                        &model->y_ref, 0, &memory->res, 0);
    }

    // tmp_ny = W_chol^T * res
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
    // fun = .5 * tmp_ny^T * tmp_ny
    memory->common->fun = 0.5 * blasfeo_ddot(ny, &work->tmp_ny, 0, &work->tmp_ny, 0);

    cost_common_add_slack_contributions_to_fun_and_scale(dims, model->common, memory->common, &work->tmp_2ns);

    // printf("in ocp_nlp_cost_ls_compute_fun DONE, result: %e\n", memory->common->fun);

    return;
}


void ocp_nlp_cost_ls_compute_jac_p(void *config_, void *dims_, void *model_,
                                       void *opts_, void *memory_, void *work_)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_ls_model *model = model_;
    ocp_nlp_cost_ls_memory *memory = memory_;

    ocp_nlp_cost_common_compute_jac_p(dims, model->common, memory->common);
}



void ocp_nlp_cost_ls_compute_adj_sol_sens_pdiff(void *config_, void *dims_, void *model_,
                                       void *opts_, void *memory_, void *work_)
{
    printf("ocp_nlp_cost_ls_compute_adj_sol_sens_pdiff: not implemented yet.\n");
    exit(1);
}


void ocp_nlp_cost_ls_eval_grad_p(void *config_, void *dims_, void *model_, void *opts_, void *memory_, void *work_, struct blasfeo_dvec *out)
{
    ocp_nlp_cost_dims *dims = dims_;
    ocp_nlp_cost_ls_model *model = model_;
    ocp_nlp_cost_ls_memory *memory = memory_;
    ocp_nlp_cost_ls_workspace *work = work_;

    ocp_nlp_cost_ls_cast_workspace(config_, dims_, opts_, work_);
    ocp_nlp_cost_common_eval_grad_p(dims, model->common, memory->common, &work->tmp_2ns, out);
}


size_t ocp_nlp_cost_ls_get_external_fun_workspace_requirement(void *config_, void *dims_, void *opts_, void *model_)
{
    ocp_nlp_cost_ls_model *model = model_;

    size_t size = 0;
    size_t tmp_size;

    tmp_size = external_function_get_workspace_requirement_if_defined(model->common->slack_penalty_fun_zZ);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->common->slack_penalty_hess_s_p);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->common->slack_penalty_fun_zZ_adj_p);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->common->slack_penalty_fun_grad_p);
    size = size > tmp_size ? size : tmp_size;

    return size;
}


void ocp_nlp_cost_ls_set_external_fun_workspaces(void *config_, void *dims_, void *opts_, void *model_, void *workspace_)
{
    ocp_nlp_cost_ls_model *model = model_;
    external_function_set_fun_workspace_if_defined(model->common->slack_penalty_fun_zZ, workspace_);
    external_function_set_fun_workspace_if_defined(model->common->slack_penalty_hess_s_p, workspace_);
    external_function_set_fun_workspace_if_defined(model->common->slack_penalty_fun_zZ_adj_p, workspace_);
    external_function_set_fun_workspace_if_defined(model->common->slack_penalty_fun_grad_p, workspace_);
}


void ocp_nlp_cost_ls_config_initialize_default(void *config_, int stage)
{
    ocp_nlp_cost_config *config = config_;

    config->dims_calculate_size = &ocp_nlp_cost_dims_calculate_size;
    config->dims_assign = &ocp_nlp_cost_dims_assign;
    config->dims_set = &ocp_nlp_cost_dims_set;
    config->dims_get = &ocp_nlp_cost_dims_get;
    config->model_calculate_size = &ocp_nlp_cost_ls_model_calculate_size;
    config->model_assign = &ocp_nlp_cost_ls_model_assign;
    config->model_set = &ocp_nlp_cost_ls_model_set;
    config->model_get = &ocp_nlp_cost_ls_model_get;
    config->opts_calculate_size = &ocp_nlp_cost_common_opts_calculate_size;
    config->opts_assign = &ocp_nlp_cost_common_opts_assign;
    config->opts_initialize_default = &ocp_nlp_cost_common_opts_initialize_default;
    config->opts_update = &ocp_nlp_cost_ls_opts_update;
    config->opts_set = &ocp_nlp_cost_common_opts_set;
    config->opts_get = &ocp_nlp_cost_common_opts_get;
    config->memory_calculate_size = &ocp_nlp_cost_ls_memory_calculate_size;
    config->memory_assign = &ocp_nlp_cost_ls_memory_assign;
    config->memory_get = &ocp_nlp_cost_ls_memory_get;
    config->memory_set = &ocp_nlp_cost_ls_memory_set;
    config->workspace_calculate_size = &ocp_nlp_cost_ls_workspace_calculate_size;
    config->get_external_fun_workspace_requirement = &ocp_nlp_cost_ls_get_external_fun_workspace_requirement;
    config->set_external_fun_workspaces = &ocp_nlp_cost_ls_set_external_fun_workspaces;
    config->initialize = &ocp_nlp_cost_ls_initialize;
    config->update_qp_matrices = &ocp_nlp_cost_ls_update_qp_matrices;
    config->update_qp_vectors = &ocp_nlp_cost_ls_update_qp_vectors;
    config->compute_fun = &ocp_nlp_cost_ls_compute_fun;
    config->compute_jac_p = &ocp_nlp_cost_ls_compute_jac_p;
    config->compute_gradient = &ocp_nlp_cost_ls_compute_gradient;
    config->eval_grad_p = &ocp_nlp_cost_ls_eval_grad_p;
    config->compute_adj_sol_sens_pdiff = &ocp_nlp_cost_ls_compute_adj_sol_sens_pdiff;
    config->config_initialize_default = &ocp_nlp_cost_ls_config_initialize_default;
    config->precompute = &ocp_nlp_cost_ls_precompute;
    config->stage = stage;

    return;
}
