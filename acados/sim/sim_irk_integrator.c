/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */


#include "acados/sim/sim_irk_integrator.h"

// standard
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

// acados
#include "acados/utils/mem.h"
#include "acados/utils/print.h"
#include "acados/utils/math.h"
#include "acados/ocp_nlp/ocp_nlp_cost_common.h"

#include "acados/sim/sim_common.h"

#include "blasfeo_d_aux.h"
#include "blasfeo_d_blas.h"
#include "blasfeo_common.h"


/************************************************
 * dims
 ************************************************/

acados_size_t sim_irk_dims_calculate_size()
{
    acados_size_t size = sizeof(sim_irk_dims);

    return size;
}

void *sim_irk_dims_assign(void *config_, void *raw_memory)
{
    char *c_ptr = raw_memory;

    sim_irk_dims *dims = (sim_irk_dims *) c_ptr;
    c_ptr += sizeof(sim_irk_dims);

    dims->nx = 0;
    dims->nu = 0;
    dims->nz = 0;
    dims->np = 0;

    assert((char *) raw_memory + sim_irk_dims_calculate_size() >= c_ptr);

    return dims;
}



void sim_irk_dims_set(void *config_, void *dims_, const char *field, const int *value)
{
    sim_irk_dims *dims = dims_;

    if (!strcmp(field, "nx"))
    {
        dims->nx = *value;
    }
    else if (!strcmp(field, "nu"))
    {
        dims->nu = *value;
    }
    else if (!strcmp(field, "nz"))
    {
        dims->nz = *value;
    }
    else if (!strcmp(field, "np"))
    {
        dims->np = *value;
    }
    else if (!strcmp(field, "np_global"))
    {
        // np_global dimension not needed
    }
    else
    {
        printf("\nerror: sim_irk_dims_set: field not available: %s\n", field);
        exit(1);
    }
}



void sim_irk_dims_get(void *config_, void *dims_, const char *field, int *value)
{
    sim_irk_dims *dims = dims_;

    if (!strcmp(field, "nx"))
    {
        *value = dims->nx;
    }
    else if (!strcmp(field, "nu"))
    {
        *value = dims->nu;
    }
    else if (!strcmp(field, "nz"))
    {
        *value = dims->nz;
    }
    else if (!strcmp(field, "np"))
    {
        *value = dims->np;
    }
    else
    {
        printf("\nerror: sim_irk_dims_get: field not available: %s\n", field);
        exit(1);
    }
}



/************************************************
 * model
 ************************************************/

acados_size_t sim_irk_model_calculate_size(void *config, void *dims)
{
    acados_size_t size = 0;

    size += sizeof(irk_model);

    return size;
}



void *sim_irk_model_assign(void *config, void *dims, void *raw_memory)
{
    char *c_ptr = (char *) raw_memory;

    irk_model *model = (irk_model *) c_ptr;
    c_ptr += sizeof(irk_model);

    model->impl_ode_fun = NULL;
    model->impl_ode_fun_jac_x_xdot_z = NULL;
    model->impl_ode_jac_x_xdot_u_z = NULL;
    model->impl_dae_jac_p = NULL;
    model->impl_ode_hess = NULL;

    assert((char *) raw_memory + sim_irk_model_calculate_size(config, dims) >= c_ptr);

    return model;
}



int sim_irk_model_set(void *model_, const char *field, void *value)
{
    irk_model *model = model_;

    if (!strcmp(field, "impl_ode_fun") || !strcmp(field, "impl_dae_fun"))
    {
        model->impl_ode_fun = value;
    }
    else if (!strcmp(field, "impl_ode_fun_jac_x_xdot_z") || !strcmp(field, "impl_dae_fun_jac_x_xdot_z") || !strcmp(field, "impl_ode_fun_jac_x_xdot") || !strcmp(field, "impl_dae_fun_jac_x_xdot"))
    {
        // TODO(oj): deprecate / remove the aliases without _z.
        model->impl_ode_fun_jac_x_xdot_z = value;
    }
    else if (!strcmp(field, "impl_ode_jac_x_xdot_u_z") || !strcmp(field, "impl_dae_jac_x_xdot_u_z") || !strcmp(field, "impl_ode_jac_x_xdot_u") || !strcmp(field, "impl_dae_jac_x_xdot_u"))
    {
        // TODO(oj): deprecate / remove the aliases without _z.
        model->impl_ode_jac_x_xdot_u_z = value;
    }
    else if (!strcmp(field, "impl_dae_jac_p"))
    {
        model->impl_dae_jac_p = value;
    }
    else if (!strcmp(field, "impl_ode_hes") || !strcmp(field, "impl_ode_hess") || !strcmp(field, "impl_dae_hess"))
    {
        model->impl_ode_hess = value;
    }
    else
    {
        printf("\nerror: sim_irk_model_set: wrong field: %s\n", field);
        exit(1);
    }

    return ACADOS_SUCCESS;
}



/************************************************
 * opts
 ************************************************/

void sim_irk_opts_initialize_default(void *config_, void *dims_, void *opts_)
{
    sim_irk_dims *dims = (sim_irk_dims *) dims_;
    sim_opts *opts = opts_;

    // default options
    opts->newton_iter = 3;
    // opts->scheme = NULL;
    opts->num_steps = 2;
    opts->num_forw_sens = dims->nx + dims->nu;
    opts->sens_forw = true;
    opts->sens_adj = false;
    opts->sens_hess = false;
    opts->jac_reuse = true;
    opts->exact_z_output = false;
    opts->ns = 3;
    opts->collocation_type = GAUSS_LEGENDRE;
    opts->newton_tol = 0.0;
    opts->jac_reuse_refresh_ratio = 0.0;

    assert(opts->ns <= NS_MAX && "ns > NS_MAX!");

    // butcher tableau
    calculate_butcher_tableau(opts->ns, opts->collocation_type, opts->c_vec, opts->b_vec, opts->A_mat, opts->work);
    // for consistency check
    opts->tableau_size = opts->ns;
    opts->cost_computation = false;

    // TODO(oj): check if constr h or cost depend on z, turn on in this case only.
    if (dims->nz > 0)
    {
        opts->output_z = true;
        opts->sens_algebraic = true;
    }
    else
    {
        opts->output_z = false;
        opts->sens_algebraic = false;
    }

    return;
}



void sim_irk_opts_update(void *config_, void *dims, void *opts_)
{
    sim_opts *opts = opts_;

    assert(opts->ns <= NS_MAX && "ns > NS_MAX!");

    calculate_butcher_tableau(opts->ns, opts->collocation_type, opts->c_vec, opts->b_vec, opts->A_mat, opts->work);

    opts->tableau_size = opts->ns;

    // for debugging: print butcher tableau
    // printf("Butcher tableau\n");
    // printf("\nc_vec:\n");
    // for (int i = 0; i < opts->ns; i++)
    // {
    //     printf("%f\t", opts->c_vec[i]);
    // }
    // printf("\nb_vec:\n");
    // for (int i = 0; i < opts->ns; i++)
    // {
    //     printf("%f\t", opts->b_vec[i]);
    // }
    // printf("\nA_mat:\n");
    // d_print_mat(opts->ns, opts->ns, opts->A_mat, opts->ns);

    return;
}



void sim_irk_opts_set(void *config_, void *opts_, const char *field, void *value)
{
    sim_opts *opts = (sim_opts *) opts_;
    sim_opts_set_(opts, field, value);
}



void sim_irk_opts_get(void *config_, void *opts_, const char *field, void *value)
{
    sim_opts *opts = (sim_opts *) opts_;
    sim_opts_get_(config_, opts, field, value);
}



/************************************************
 * memory
 ************************************************/

acados_size_t sim_irk_memory_calculate_size(void *config, void *dims_, void *opts_)
{
    // typecast
    sim_irk_dims *dims = (sim_irk_dims *) dims_;
    sim_opts *opts = opts_;

    // necessary integers
    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;

    acados_size_t size = sizeof(sim_irk_memory);

    size += nx * sizeof(double); // xdot
    size += nz * sizeof(double); // z
    size += 8;  // corresponds to memory alignment

    if (opts->cost_computation)
    {
        size += 1 * sizeof(struct blasfeo_dmat);  // cost_hess
        size += 1 * blasfeo_memsize_dmat(nx+nu, nx+nu);  // cost_hess
        size += 64;
    }

    if (opts->sens_forw_p)
    {
        size += 1 * blasfeo_memsize_dmat(nx, dims->np);
        size += 1 * sizeof(struct blasfeo_dmat);
        size += 64;
    }

    make_int_multiple_of(8, &size);

    return size;
}


void *sim_irk_memory_assign(void *config, void *dims_, void *opts_, void *raw_memory)
{
    char *c_ptr = (char *) raw_memory;

    // typecast
    sim_irk_dims *dims = (sim_irk_dims *) dims_;
    sim_opts *opts = opts_;

    // necessary integers
    int nx = dims->nx;
    int nu = dims->nu;
    int nz = dims->nz;

    // struct
    sim_irk_memory *mem = (sim_irk_memory *) c_ptr;
    c_ptr += sizeof(sim_irk_memory);

    align_char_to(8, &c_ptr);
    if (opts->cost_computation)
    {
        assign_and_advance_blasfeo_dmat_structs(1, &mem->cost_hess, &c_ptr);
    }

    mem->S_p = NULL;

    if (opts->sens_forw_p)
    {
        assign_and_advance_blasfeo_dmat_structs(1, &mem->S_p, &c_ptr);
        align_char_to(64, &c_ptr);
        assign_and_advance_blasfeo_dmat_mem(nx, dims->np, mem->S_p, &c_ptr);
        blasfeo_dgese(nx, dims->np, 0.0, mem->S_p, 0, 0);
    }

    // assign doubles
    assign_and_advance_double(nz, &mem->z, &c_ptr);
    assign_and_advance_double(nx, &mem->xdot, &c_ptr);

    if (opts->cost_computation)
    {
        align_char_to(64, &c_ptr);
        assign_and_advance_blasfeo_dmat_mem(nx+nu, nx+nu, mem->cost_hess, &c_ptr);
    }

    // initialization of xdot, z is 0 if not changed
    for (int ii = 0; ii < nx; ii++)
        mem->xdot[ii] = 0.0;
    for (int ii = 0; ii < nz; ii++)
        mem->z[ii] = 0.0;

    return mem;
}



int sim_irk_memory_set(void *config_, void *dims_, void *mem_, const char *field, void *value)
{
    sim_config *config = config_;
    sim_irk_memory *mem = (sim_irk_memory *) mem_;

    int status = ACADOS_SUCCESS;

    if (!strcmp(field, "xdot"))
    {
        int nx;
        config->dims_get(config_, dims_, "nx", &nx);
        double *xdot = value;
        for (int ii=0; ii < nx; ii++)
            mem->xdot[ii] = xdot[ii];
    }
    else if (!strcmp(field, "z"))
    {
        int nz;
        config->dims_get(config_, dims_, "nz", &nz);
        double *z = value;
        for (int ii=0; ii < nz; ii++)
            mem->z[ii] = z[ii];
    }
    else if (!strcmp(field, "cost_capsule_ptr"))
    {
        mem->cost_capsule = value;
    }
    else if (!strcmp(field, "guesses_blasfeo"))
    {
        int nx, nz;
        config->dims_get(config_, dims_, "nx", &nx);
        config->dims_get(config_, dims_, "nz", &nz);

        struct blasfeo_dvec *sim_guess = (struct blasfeo_dvec *) value;
        blasfeo_unpack_dvec(nx, sim_guess, 0, mem->xdot, 1);
        blasfeo_unpack_dvec(nz, sim_guess, nx, mem->z, 1);
    }
    else
    {
        printf("sim_irk_memory_set: field %s is not supported! \n", field);
        exit(1);
    }

    return status;
}



int sim_irk_memory_set_to_zero(void *config_, void * dims_, void *opts_, void *mem_)
{
    sim_config *config = config_;
    sim_irk_memory *mem = (sim_irk_memory *) mem_;

    int status = ACADOS_SUCCESS;

    int nx, nz;
    config->dims_get(config_, dims_, "nz", &nz);
    config->dims_get(config_, dims_, "nx", &nx);

    for (int ii=0; ii < nz; ii++)
        mem->z[ii] = 0.0;
    for (int ii=0; ii < nx; ii++)
        mem->xdot[ii] = 0.0;

    return status;
}



void sim_irk_memory_get(void *config_, void *dims_, void *mem_, const char *field, void *value)
{
    sim_irk_memory *mem = mem_;

    if (!strcmp(field, "time_sim"))
    {
        double *ptr = value;
        *ptr = mem->time_sim;
    }
    else if (!strcmp(field, "time_sim_ad"))
    {
        double *ptr = value;
        *ptr = mem->time_ad;
    }
    else if (!strcmp(field, "time_sim_la"))
    {
        double *ptr = value;
        *ptr = mem->time_la;
    }
    else if (!strcmp(field, "cost_hess"))
    {
        struct blasfeo_dmat **ptr = value;
        *ptr = mem->cost_hess;
    }
    else if (!strcmp(field, "S_p"))
    {
        sim_irk_dims *dims = (sim_irk_dims *) dims_;

        if (dims->np == 0)
            return;

        if (mem->S_p == NULL)
        {
            printf("sim_irk_memory_get field %s requested but not allocated! Enable sens_forw_p.\n", field);
            exit(1);
        }

        blasfeo_unpack_dmat(dims->nx, dims->np, mem->S_p, 0, 0, value, dims->nx);
    }
    else
    {
        printf("sim_irk_memory_get field %s is not supported! \n", field);
        exit(1);
    }
}



/************************************************
 * workspace
 ************************************************/

acados_size_t sim_irk_workspace_calculate_size(void *config_, void *dims_, void *opts_)
{
    sim_irk_dims *dims = (sim_irk_dims *) dims_;
    sim_opts *opts = opts_;

    int ns = opts->ns;

    int nx = dims->nx;
    int nu = dims->nu;
    int nz = dims->nz;

    int nK = (nx + nz) * ns;

    int steps = opts->num_steps;

    acados_size_t size = sizeof(sim_irk_workspace);

    if (opts->sens_algebraic || opts->output_z)
    {
        size += (nx + nz) * sizeof(int);    // ipiv_one_stage
        size += ns * sizeof(double);        // Z_work
    }

    /* blasfeo structs */
    size += 4 * sizeof(struct blasfeo_dvec);          // rG, K, xt, xn

    if (is_dirk_tableau(opts->collocation_type))
    {
        size += sizeof(struct blasfeo_dmat); // Mszt
    }
    size += sizeof(struct blasfeo_dmat); // zero

    if (opts->sens_adj || opts->sens_hess){
        size += 2 * steps * sizeof(struct blasfeo_dvec);  // **xn_traj, **K_traj
    }

    size += 2 * sizeof(struct blasfeo_dvec);  // lambda, lambdaK
    if (!opts->sens_hess)
    {
        size += 4 * sizeof(struct blasfeo_dmat);  // dG_dxu, dG_dK, dK_dxu, S_forw
    }
    else
    {
        size += (4 * steps + 1) * sizeof(struct blasfeo_dmat);  // dG_dxu, dG_dK, dK_dxu, S_forw
    }

    if (opts->sens_forw_p)
    {
        size += 2 * sizeof(struct blasfeo_dmat);
    }

    if (opts->cost_computation)
    {
        size += 1 * sizeof(struct blasfeo_dmat);  // S_forw_stage
    }

    /* blasfeo mem */
    if (opts->cost_computation)
    {
        size += 1 * blasfeo_memsize_dmat(nx, nx + nu);  // S_forw_stage
    }

    size += blasfeo_memsize_dvec(nK);   // K
    size += blasfeo_memsize_dvec(nK);   // rG
    size += 3 * blasfeo_memsize_dvec(nx);           // xt, xn, xtdot
    size += 1 * blasfeo_memsize_dvec(nx + nu);      // lambda
    size += 1 * blasfeo_memsize_dvec(nK);           // lambdaK
    if (is_dirk_tableau(opts->collocation_type))
    {
        size += blasfeo_memsize_dmat(nx+nz,nx+nu); // Mxut
    }
    size += blasfeo_memsize_dvec(nx); // zero


    if (!opts->sens_hess){
        size += 1 * blasfeo_memsize_dmat(nK, nx + nu);  // dG_dxu
        size += 1 * blasfeo_memsize_dmat(nK, nK);       // dG_dK
        size += 1 * blasfeo_memsize_dmat(nK, nx + nu);  // dK_dxu
        size += 1 * blasfeo_memsize_dmat(nx, nx + nu);  // S_forw
        size += nK * sizeof(int);  // ipiv
    }
    else
    {
        size += steps * blasfeo_memsize_dmat(nK, nx + nu);      // dG_dxu
        size += steps * blasfeo_memsize_dmat(nK, nK);           // dG_dK
        size += steps * blasfeo_memsize_dmat(nK, nx + nu);      // dK_dxu
        size += (steps + 1) * blasfeo_memsize_dmat(nx, nx + nu);      // S_forw
        size += steps * nK * sizeof(int);  // ipiv
        size += steps * sizeof(bool);      // single_lu_traj

        size += 1 * blasfeo_memsize_dmat(2*nx+nz+nu, 2*nx+nz+nu);  // f_hess
        size += 2 * blasfeo_memsize_dmat(2*nx+nz+nu, nx+nu);  // dxkzu_dw0, tmp_dxkzu_dw0
        size += 1 * blasfeo_memsize_dmat(nx + nu, nx + nu);  // Hess
    }

    if (opts->sens_forw_p) {
        size += 1 * blasfeo_memsize_dmat(nK, dims->np);
        size += 1 * blasfeo_memsize_dmat(nx + dims->nz, dims->np);
    }

    if ( opts->sens_adj || opts->sens_hess ){
        size += steps * blasfeo_memsize_dvec(nx);       // for xn_traj
        size += steps * blasfeo_memsize_dvec(nK);       // for K_traj
    }

    size += 2 * blasfeo_memsize_dmat(nx + nz, nx);  // df_dx, df_dxdot
    size += blasfeo_memsize_dmat(nx + nz, nu);      // df_du
    size += blasfeo_memsize_dmat(nx + nz, nz);      // df_dz

    if (opts->exact_z_output && (opts->sens_algebraic || opts->output_z))
    {
        size += blasfeo_memsize_dmat(nx + nz, nx + nz);  // df_dxdotz
    }

    if (opts->sens_algebraic && opts->exact_z_output)
    {
        size += blasfeo_memsize_dmat(nx + nz, nx + nu);  // dk0_dxu
    }

    size += 1 * 8; // initial alignment
    make_int_multiple_of(64, &size);
    size += 1 * 64;

    return size;
}

static void *sim_irk_workspace_cast(void *config_, void *dims_, void *opts_, void *raw_memory)
{
    sim_opts *opts = opts_;
    sim_irk_dims *dims = (sim_irk_dims *) dims_;

    int ns = opts->ns;

    int nx = dims->nx;
    int nu = dims->nu;
    int nz = dims->nz;
    int nK = (nx + nz) * ns;

    int steps = opts->num_steps;

    char *c_ptr = (char *) raw_memory;

    // initial align
    align_char_to(8, &c_ptr);

    sim_irk_workspace *ws = (sim_irk_workspace *) c_ptr;
    c_ptr += sizeof(sim_irk_workspace);

    if ( opts->sens_adj || opts->sens_hess ){
        assign_and_advance_blasfeo_dvec_structs(steps, &ws->xn_traj, &c_ptr);
        assign_and_advance_blasfeo_dvec_structs(steps, &ws->K_traj, &c_ptr);
    }

    assign_and_advance_blasfeo_dvec_structs(1, &ws->rG, &c_ptr);
    assign_and_advance_blasfeo_dvec_structs(1, &ws->K, &c_ptr);
    assign_and_advance_blasfeo_dvec_structs(1, &ws->lambda, &c_ptr);
    assign_and_advance_blasfeo_dvec_structs(1, &ws->lambdaK, &c_ptr);
    if (is_dirk_tableau(opts->collocation_type))
    {
        assign_and_advance_blasfeo_dmat_structs(1, &ws->Mxut, &c_ptr);
    }
    assign_and_advance_blasfeo_dvec_structs(1, &ws->zero, &c_ptr);


    // dG_dxu, dG_dK, dK_dxu, S_forw
    if (!opts->sens_hess){
        assign_and_advance_blasfeo_dmat_structs(1, &ws->dG_dxu, &c_ptr);
        assign_and_advance_blasfeo_dmat_structs(1, &ws->dG_dK, &c_ptr);
        assign_and_advance_blasfeo_dmat_structs(1, &ws->dK_dxu, &c_ptr);
        assign_and_advance_blasfeo_dmat_structs(1, &ws->S_forw, &c_ptr);
    } else {
        assign_and_advance_blasfeo_dmat_structs(steps, &ws->dG_dxu, &c_ptr);
        assign_and_advance_blasfeo_dmat_structs(steps, &ws->dG_dK, &c_ptr);
        assign_and_advance_blasfeo_dmat_structs(steps, &ws->dK_dxu, &c_ptr);
        assign_and_advance_blasfeo_dmat_structs(steps + 1, &ws->S_forw, &c_ptr);
    }
    if (opts->sens_forw_p)
    {
        assign_and_advance_blasfeo_dmat_structs(1, &ws->dK_dp, &c_ptr); // dK_dp
        assign_and_advance_blasfeo_dmat_structs(1, &ws->df_dp, &c_ptr); // df_dp
    }
    assign_and_advance_blasfeo_dvec_structs(1, &ws->xt, &c_ptr);
    assign_and_advance_blasfeo_dvec_structs(1, &ws->xn, &c_ptr);

    if (opts->cost_computation)
    {
        assign_and_advance_blasfeo_dmat_structs(1, &ws->S_forw_stage, &c_ptr);
    }

    /* align c_ptr to 64 blasfeo_dmat_mem has to be assigned directly after that  */
    align_char_to(64, &c_ptr);

    if (opts->cost_computation)
    {
        assign_and_advance_blasfeo_dmat_mem(nx, nx+nu, ws->S_forw_stage, &c_ptr);
    }

    if (!opts->sens_hess){
        assign_and_advance_blasfeo_dmat_mem(nK, nx + nu, ws->dG_dxu, &c_ptr);
        assign_and_advance_blasfeo_dmat_mem(nK, nK,      ws->dG_dK, &c_ptr);
        assign_and_advance_blasfeo_dmat_mem(nK, nx + nu, ws->dK_dxu, &c_ptr);
        assign_and_advance_blasfeo_dmat_mem(nx, nx + nu, ws->S_forw, &c_ptr);
    }
    else
    {
        for (int ii = 0; ii < steps; ii++) {
            assign_and_advance_blasfeo_dmat_mem(nK, nx + nu, &ws->dG_dxu[ii], &c_ptr);
            assign_and_advance_blasfeo_dmat_mem(nK, nK, &ws->dG_dK[ii], &c_ptr);
            assign_and_advance_blasfeo_dmat_mem(nK, nx + nu, &ws->dK_dxu[ii], &c_ptr);
            assign_and_advance_blasfeo_dmat_mem(nx, nx + nu, &ws->S_forw[ii], &c_ptr);
        }
        assign_and_advance_blasfeo_dmat_mem(nx, nx + nu, &ws->S_forw[steps], &c_ptr);

        assign_and_advance_blasfeo_dmat_mem(2*nx+nz+nu, 2*nx+nz+nu, &ws->f_hess, &c_ptr);
        assign_and_advance_blasfeo_dmat_mem(2*nx+nz+nu, nx+nu, &ws->dxkzu_dw0, &c_ptr);
        assign_and_advance_blasfeo_dmat_mem(2*nx+nz+nu, nx+nu, &ws->tmp_dxkzu_dw0, &c_ptr);
        assign_and_advance_blasfeo_dmat_mem(nx + nu, nx + nu, &ws->Hess, &c_ptr);
    }

    if (opts->sens_forw_p)
    {
        assign_and_advance_blasfeo_dmat_mem(nK, dims->np, ws->dK_dp, &c_ptr);
        assign_and_advance_blasfeo_dmat_mem(nx + dims->nz, dims->np, ws->df_dp, &c_ptr);
    }

    assign_and_advance_blasfeo_dmat_mem(nx + nz, nx, &ws->df_dx, &c_ptr);
    assign_and_advance_blasfeo_dmat_mem(nx + nz, nx, &ws->df_dxdot, &c_ptr);
    assign_and_advance_blasfeo_dmat_mem(nx + nz, nu, &ws->df_du, &c_ptr);
    assign_and_advance_blasfeo_dmat_mem(nx + nz, nz, &ws->df_dz, &c_ptr);

    if (opts->exact_z_output && (opts->sens_algebraic || opts->output_z))
    {
        assign_and_advance_blasfeo_dmat_mem(nx + nz, nx + nz, &ws->df_dxdotz, &c_ptr);
    }

    if (opts->sens_algebraic && opts->exact_z_output)
    {
        assign_and_advance_blasfeo_dmat_mem(nx + nz, nx + nu, &ws->dk0_dxu, &c_ptr);
    }

    assign_and_advance_blasfeo_dvec_mem(nK, ws->rG, &c_ptr);
    assign_and_advance_blasfeo_dvec_mem(nK, ws->K, &c_ptr);
    assign_and_advance_blasfeo_dvec_mem(nx, ws->xt, &c_ptr);
    assign_and_advance_blasfeo_dvec_mem(nx, ws->xn, &c_ptr);
    assign_and_advance_blasfeo_dvec_mem(nx, &ws->xtdot, &c_ptr);
    assign_and_advance_blasfeo_dvec_mem(nx + nu, ws->lambda, &c_ptr);
    assign_and_advance_blasfeo_dvec_mem(nK, ws->lambdaK, &c_ptr);
    if (is_dirk_tableau(opts->collocation_type))
    {
        assign_and_advance_blasfeo_dmat_mem(nx+nz, nx+nu, ws->Mxut, &c_ptr);
    }
    assign_and_advance_blasfeo_dvec_mem(nx, ws->zero, &c_ptr);

    if ( opts->sens_adj || opts->sens_hess ){
        for (int i = 0; i < steps; i++)
        {
            assign_and_advance_blasfeo_dvec_mem(nx, &ws->xn_traj[i], &c_ptr);
            assign_and_advance_blasfeo_dvec_mem(nK, &ws->K_traj[i], &c_ptr);
        }
    }

    if (opts->sens_algebraic || opts->output_z){
        assign_and_advance_double(ns, &ws->Z_work, &c_ptr);
        assign_and_advance_int((nx + nz), &ws->ipiv_one_stage, &c_ptr);
    }

    if (!opts->sens_hess){
        assign_and_advance_int(nK, &ws->ipiv, &c_ptr);
        ws->single_lu_traj = NULL;
        ws->single_lu_ss = &ws->single_lu_factor;
    } else {
        assign_and_advance_int(steps * nK, &ws->ipiv, &c_ptr);
        assign_and_advance_bool(steps, &ws->single_lu_traj, &c_ptr);
        ws->single_lu_ss = ws->single_lu_traj;
    }

    // printf("\npointer moved - size calculated = %d bytes\n", c_ptr- (char*)raw_memory -
    // sim_irk_calculate_workspace_size(dims, opts_));

    assert((char *) raw_memory + sim_irk_workspace_calculate_size(config_, dims, opts_) >= c_ptr);

    return (void *) ws;
}


size_t sim_irk_get_external_fun_workspace_requirement(void *config_, void *dims_, void *opts_, void *model_)
{
    irk_model *model = model_;

    size_t size = 0;
    size_t tmp_size;

    tmp_size = external_function_get_workspace_requirement_if_defined(model->impl_ode_fun);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->impl_ode_fun_jac_x_xdot_z);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->impl_ode_hess);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->impl_ode_jac_x_xdot_u_z);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->impl_dae_jac_p);
    size = size > tmp_size ? size : tmp_size;

    return size;
}


void sim_irk_set_external_fun_workspaces(void *config_, void *dims_, void *opts_, void *model_, void *workspace_)
{
    irk_model *model = model_;

    external_function_set_fun_workspace_if_defined(model->impl_ode_fun, workspace_);
    external_function_set_fun_workspace_if_defined(model->impl_ode_fun_jac_x_xdot_z, workspace_);
    external_function_set_fun_workspace_if_defined(model->impl_ode_hess, workspace_);
    external_function_set_fun_workspace_if_defined(model->impl_dae_jac_p, workspace_);
    external_function_set_fun_workspace_if_defined(model->impl_ode_jac_x_xdot_u_z, workspace_);
}


int sim_irk_precompute(void *config_, sim_in *in, sim_out *out, void *opts_, void *mem_,
                       void *work_)
{
    return ACADOS_SUCCESS;
}



static inline void sim_irk_interpolate_z_and_alg_sens_step0(sim_irk_dims *dims, sim_opts *opts, sim_out *out, sim_irk_workspace *ws)
{
    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;
    int ns = opts->ns;

    double *Z_work = ws->Z_work;
    double *S_algebraic = out->S_algebraic;
    struct blasfeo_dvec *K = ws->K;
    struct blasfeo_dvec *xtdot = &ws->xtdot;

    struct blasfeo_dmat *dK_dxu_ss = opts->sens_hess ? &ws->dK_dxu[0] : ws->dK_dxu;
    bool is_dirk = is_dirk_tableau(opts->collocation_type);

    if (opts->sens_algebraic && !opts->exact_z_output)
    {
        double interpolated_value;
        for (int jj = 0; jj < nx+nu; jj++)
        {
            for (int ii = 0; ii < nz; ii++)
            {
                for (int kk = 0; kk < ns; kk++)
                {
                    int row = is_dirk ? (kk * (nx + nz) + nx + ii) : (nx * ns + kk * nz + ii);
                    Z_work[kk] = blasfeo_dgeex1(dK_dxu_ss, row, jj);
                }
                neville_algorithm(0.0, ns - 1, opts->c_vec, Z_work, &interpolated_value);
                // eval polynomial through vals in Z_work at 0.
                S_algebraic[ii+jj*nz] = -interpolated_value;
            }
        }
    }

    if (opts->output_z || opts->sens_algebraic)
    {
        for (int ii = 0; ii < nz; ii++)
        {
            for (int jj = 0; jj < ns; jj++)
            {
                int idx = is_dirk ? (jj * (nx + nz) + nx + ii) : (nx * ns + nz * jj + ii);
                Z_work[jj] = blasfeo_dvecex1(K, idx);
                // copy values of z_ii in first step, into Z_work
            }
            neville_algorithm(0.0, ns - 1, opts->c_vec, Z_work, &out->zn[ii]);
            // eval polynomial through (c_jj, z_jj) at 0.
        }

        if (opts->exact_z_output && !is_dirk)
        {
            // initial guess for xdot0 from first step
            for (int ii = 0; ii < nx; ii++)
            {
                double interpolated_value;
                for (int jj = 0; jj < ns; jj++)
                {
                    // copy values of k_ii in first step, into Z_work
                    int idx = is_dirk ? (jj * (nx + nz) + ii) : (nx * jj + ii);
                    Z_work[jj] = blasfeo_dvecex1(K, idx);
                }
                neville_algorithm(0.0, ns - 1, opts->c_vec, Z_work, &interpolated_value);
                // eval polynomial through (c_jj, k_jj) at 0.
                blasfeo_pack_dvec(1, &interpolated_value, 1, xtdot, ii);
            }
        }
    }
}


void sim_irk_compute_z_and_algebraic_sens(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_out *out, sim_irk_memory *mem, sim_irk_workspace *ws, irk_model *model)
{
    int nx = dims->nx;
    int nz = dims->nz;
    int nu = dims->nu;

    double *u = in->u;
    double t0 = in->t0;

    double *S_algebraic = out->S_algebraic;

    struct blasfeo_dmat *df_dx = &ws->df_dx;
    struct blasfeo_dmat *df_dxdot = &ws->df_dxdot;
    struct blasfeo_dmat *df_du = &ws->df_du;
    struct blasfeo_dmat *df_dz = &ws->df_dz;

    struct blasfeo_dmat *df_dxdotz = &ws->df_dxdotz;
    struct blasfeo_dmat *dk0_dxu = &ws->dk0_dxu;

    int *ipiv_one_stage = ws->ipiv_one_stage;
    struct blasfeo_dvec *xtdot = &ws->xtdot;

    struct blasfeo_dvec *rG = ws->rG;

    if (opts->exact_z_output && (opts->output_z || opts->sens_algebraic))
    {
        // INPUT: impl_ode
        // set input for impl_ode
        ws->impl_ode_type_in[0] = COLMAJ;
        ws->impl_ode_type_in[1] = BLASFEO_DVEC;
        ws->impl_ode_type_in[2] = COLMAJ;
        ws->impl_ode_type_in[3] = COLMAJ;
        ws->impl_ode_type_in[4] = COLMAJ;

        ws->impl_ode_in[0] = in->x;
        ws->impl_ode_in[1] = xtdot;
        ws->impl_ode_in[2] = u;
        ws->impl_ode_in[3] = &out->zn[0];
        ws->impl_ode_in[4] = &t0;

        // impl_ode_fun_jac_x_xdot_z
        ws->impl_ode_res_out.x = rG;
        ws->impl_ode_res_out.xi = 0;

        ws->impl_ode_fun_jac_x_xdot_z_type_out[0] = BLASFEO_DVEC_ARGS;
        ws->impl_ode_fun_jac_x_xdot_z_out[0] = &ws->impl_ode_res_out;
        ws->impl_ode_fun_jac_x_xdot_z_type_out[1] = BLASFEO_DMAT;
        ws->impl_ode_fun_jac_x_xdot_z_out[1] = df_dx;
        ws->impl_ode_fun_jac_x_xdot_z_type_out[2] = BLASFEO_DMAT;
        ws->impl_ode_fun_jac_x_xdot_z_out[2] = df_dxdot;
        ws->impl_ode_fun_jac_x_xdot_z_type_out[3] = BLASFEO_DMAT;
        ws->impl_ode_fun_jac_x_xdot_z_out[3] = df_dz;

        // impl_ode_jac_x_xdot_u_z
        ws->impl_ode_jac_x_xdot_u_z_type_out[0] = BLASFEO_DMAT;
        ws->impl_ode_jac_x_xdot_u_z_out[0] = df_dx;
        ws->impl_ode_jac_x_xdot_u_z_type_out[1] = BLASFEO_DMAT;
        ws->impl_ode_jac_x_xdot_u_z_out[1] = df_dxdot;
        ws->impl_ode_jac_x_xdot_u_z_type_out[2] = BLASFEO_DMAT;
        ws->impl_ode_jac_x_xdot_u_z_out[2] = df_du;
        ws->impl_ode_jac_x_xdot_u_z_type_out[3] = BLASFEO_DMAT;
        ws->impl_ode_jac_x_xdot_u_z_out[3] = df_dz;
        // perform extra newton iterations to get xdot0, z0 more precisely.
        for (int ii = 0; ii < opts->newton_iter; ii++)
        {
            if (ii == 0 || !opts->jac_reuse)
            {
                // evaluate the residual and Jacobians at the current values.
                acados_tic(&ws->timer_ad);
                model->impl_ode_fun_jac_x_xdot_z->evaluate(
                    model->impl_ode_fun_jac_x_xdot_z, ws->impl_ode_type_in, ws->impl_ode_in,
                    ws->impl_ode_fun_jac_x_xdot_z_type_out, ws->impl_ode_fun_jac_x_xdot_z_out);
                ws->timing_ad += acados_toc(&ws->timer_ad);

                // set up df_dxdotz
                blasfeo_dgecp(nx + nz, nx, df_dxdot, 0, 0, df_dxdotz, 0, 0);
                blasfeo_dgecp(nx + nz, nz, df_dz,    0, 0, df_dxdotz, 0, nx);
                // factorize
                blasfeo_dgetrf_rp(nx + nz, nx + nz, df_dxdotz, 0, 0, df_dxdotz, 0, 0,
                                  ipiv_one_stage);
            }
            else
            {
                // evaluate the residual only
                acados_tic(&ws->timer_ad);
                model->impl_ode_fun->evaluate(
                    model->impl_ode_fun, ws->impl_ode_type_in, ws->impl_ode_in,
                    ws->impl_ode_fun_type_out, ws->impl_ode_fun_out);
                ws->timing_ad += acados_toc(&ws->timer_ad);
            }

            // permute rhs
            blasfeo_dvecpe(nx + nz, ipiv_one_stage, rG, 0);
            // backsolve
            blasfeo_dtrsv_lnu(nx + nz, df_dxdotz, 0, 0, rG, 0, rG, 0);
            blasfeo_dtrsv_unn(nx + nz, df_dxdotz, 0, 0, rG, 0, rG, 0);

            // xtdot = xtdot - rG_x, out->zn = out->zn - rG_z
            blasfeo_daxpy(nx, -1.0, rG, 0, xtdot, 0, xtdot, 0);
            for (int jj = 0; jj < nz; jj++)
            {
                out->zn[jj] -= BLASFEO_DVECEL(rG, nx + jj);
            }
        }

        if (opts->sens_algebraic)
        {
            /* implicit function theorem to get S_alg */
            // eval jacobians at interpolated values
            acados_tic(&ws->timer_ad);
            model->impl_ode_jac_x_xdot_u_z->evaluate(
                model->impl_ode_jac_x_xdot_u_z, ws->impl_ode_type_in, ws->impl_ode_in,
                ws->impl_ode_jac_x_xdot_u_z_type_out, ws->impl_ode_jac_x_xdot_u_z_out);
            ws->timing_ad += acados_toc(&ws->timer_ad);

            // set up df_dxdotz
            blasfeo_dgecp(nx + nz, nx, df_dxdot, 0, 0, df_dxdotz, 0, 0);
            blasfeo_dgecp(nx + nz, nz, df_dz,    0, 0, df_dxdotz, 0, nx);
            // set up right hand side dk0_dxu
            blasfeo_dgecp(nx + nz, nx, df_dx, 0, 0, dk0_dxu, 0, 0);
            blasfeo_dgecp(nx + nz, nu, df_du, 0, 0, dk0_dxu, 0, nx);

            // solve linear system
            acados_tic(&ws->timer_la);
            blasfeo_dgetrf_rp(nx + nz, nx + nz, df_dxdotz, 0, 0, df_dxdotz, 0, 0, ipiv_one_stage);
            blasfeo_drowpe(nx + nz, ipiv_one_stage, nx + nu, dk0_dxu, 0, 0);
            blasfeo_dtrsm_llnu(nx + nz, nx + nu, 1.0, df_dxdotz, 0, 0,
                               dk0_dxu, 0, 0, dk0_dxu, 0, 0);
            blasfeo_dtrsm_lunn(nx + nz, nx + nu, 1.0, df_dxdotz, 0, 0,
                               dk0_dxu, 0, 0, dk0_dxu, 0, 0);
            ws->timing_la += acados_toc(&ws->timer_la);

            // solution has different sign
            blasfeo_dgesc(nx + nz, nx + nu, -1.0, dk0_dxu, 0, 0);

            // extract output
            blasfeo_unpack_dmat(nz, nx + nu, dk0_dxu, nx, 0, S_algebraic, nz);
        } // if sens_algebraic
    } // if exact_z_output
    out->info->LAtime += ws->timing_la;
    out->info->ADtime += ws->timing_ad;
}


/************************************************
 * integrator
 ************************************************/

// Note: These macros should be defined _only_ in this translation unit, so they are not prefixed.
//       We #undef them at the end of the file in case someone is doing the silly thing of #include-ing source.
#define NX dims->nx
#define NU dims->nu
#define NZ dims->nz
#define NP dims->np
#define NF_P opts->sens_forw_p ? NP : 0
#define NS opts->ns
#define NK ((NX + NZ) * NS)

void sim_irk_initialize_functions(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_out *out, sim_irk_memory *mem, sim_irk_workspace *ws, irk_model *model)
{
    // SET FUNCTION IN- & OUTPUT TYPES
    // INPUT: impl_ode
    ws->impl_ode_type_in[0] = BLASFEO_DVEC;      // xt
    ws->impl_ode_type_in[1] = BLASFEO_DVEC_ARGS; // k_i or xt
    ws->impl_ode_type_in[2] = COLMAJ;            // u
    ws->impl_ode_type_in[3] = BLASFEO_DVEC_ARGS; // z_i
    ws->impl_ode_type_in[4] = COLMAJ;            // t

    ws->impl_ode_in[0] = ws->xt;                // 1st input is xt in case of FIRK and part of K[ss] in case of DIRK (copied)
    ws->impl_ode_in[1] = &ws->impl_ode_xdot_in; // 2nd input is part of K[ss] in case of FIRK or a zero vector in case of DIRK
                                                // always update impl_ode_xdot_in
    ws->impl_ode_in[2] = in->u;                 // 3rd input is u (always)
    ws->impl_ode_in[3] = &ws->impl_ode_z_in;    // 4th input is part of Z[ss]
    ws->impl_ode_in[4] = &ws->t_current;        // current time

    // OUTPUT:
    // impl_ode_fun
    ws->impl_ode_fun_type_out[0] = BLASFEO_DVEC_ARGS;
    ws->impl_ode_fun_out[0] = &ws->impl_ode_res_out;
    ws->impl_ode_res_out.x = ws->rG;

    // impl_ode_fun_jac_x_xdot_z

    ws->impl_ode_fun_jac_x_xdot_z_type_out[0] = BLASFEO_DVEC_ARGS;
    ws->impl_ode_fun_jac_x_xdot_z_out[0] = &ws->impl_ode_res_out;
    ws->impl_ode_fun_jac_x_xdot_z_type_out[1] = BLASFEO_DMAT;
    ws->impl_ode_fun_jac_x_xdot_z_out[1] = &ws->df_dx;
    ws->impl_ode_fun_jac_x_xdot_z_type_out[2] = BLASFEO_DMAT;
    ws->impl_ode_fun_jac_x_xdot_z_out[2] = &ws->df_dxdot;
    ws->impl_ode_fun_jac_x_xdot_z_type_out[3] = BLASFEO_DMAT;
    ws->impl_ode_fun_jac_x_xdot_z_out[3] = &ws->df_dz;

    // impl_ode_jac_x_xdot_u_z
    ws->impl_ode_jac_x_xdot_u_z_type_out[0] = BLASFEO_DMAT;
    ws->impl_ode_jac_x_xdot_u_z_out[0] = &ws->df_dx;
    ws->impl_ode_jac_x_xdot_u_z_type_out[1] = BLASFEO_DMAT;
    ws->impl_ode_jac_x_xdot_u_z_out[1] = &ws->df_dxdot;
    ws->impl_ode_jac_x_xdot_u_z_type_out[2] = BLASFEO_DMAT;
    ws->impl_ode_jac_x_xdot_u_z_out[2] = &ws->df_du;
    ws->impl_ode_jac_x_xdot_u_z_type_out[3] = BLASFEO_DMAT;
    ws->impl_ode_jac_x_xdot_u_z_out[3] = &ws->df_dz;

    // impl_dae_jac_p
    ws->impl_dae_jac_p_type_out[0] = BLASFEO_DMAT;
    ws->impl_dae_jac_p_out[0] = ws->df_dp;

    // impl_ode_hess
    // INPUT: impl_ode_hess
    ws->impl_ode_hess_type_in[0] = BLASFEO_DVEC;            // xt
    ws->impl_ode_hess_in[0] = ws->xt;                       // 1st input is xt or part of K (copied)
    ws->impl_ode_hess_type_in[1] = BLASFEO_DVEC_ARGS;       // k_i
    ws->impl_ode_hess_in[1] =  &ws->impl_ode_xdot_in;       // 2nd input is part of K[ss]
    ws->impl_ode_hess_type_in[2] = COLMAJ;                  // u
    ws->impl_ode_hess_in[2] = in->u;                        // 3rd input is u (always)
    ws->impl_ode_hess_type_in[3] = BLASFEO_DVEC_ARGS;       // z_i
    ws->impl_ode_hess_in[3] = &ws->impl_ode_z_in;           // 4th input is part of Z[ss]
    ws->impl_ode_hess_type_in[4] = BLASFEO_DVEC_ARGS;       // lambdaK component, direction
    ws->impl_ode_hess_in[4] = &ws->impl_ode_hess_lambda_in; // 5th input is part of lambdaK[ss]
    ws->impl_ode_hess_type_in[5] = COLMAJ;                  // t
    ws->impl_ode_hess_in[5] = &ws->t_current;               // current time

    // OUTPUT
    ws->impl_ode_hess_type_out[0] = BLASFEO_DMAT;
    ws->impl_ode_hess_out[0] = &ws->f_hess;
}

void sim_irk_initialize_K_dirk(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_memory *mem, sim_irk_workspace *ws)
{
    // initialize integration variables
    for (int i = 0; i < NS; ++i)
    {
        int ai = i * (NX + NZ);
        // state derivatives
        blasfeo_pack_dvec(NX, in->x, 1, ws->K, ai);
        // algebraic variables
        blasfeo_pack_dvec(NZ, mem->z, 1, ws->K, ai+NX);
    }
}

void sim_irk_initialize_K_dense(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_memory *mem, sim_irk_workspace *ws)
{
    // initialize integration variables
    for (int i = 0; i < NS; ++i)
    {
        // state derivatives
        blasfeo_pack_dvec(NX, mem->xdot, 1, ws->K, NX*i);
        // algebraic variables
        blasfeo_pack_dvec(NZ, mem->z, 1, ws->K, NX*NS + i*NZ);
    }
    // printf("sim_irk: K initialization\n");
    // blasfeo_print_exp_dvec(NK, K, 0);
    // exit(1);
}

void sim_irk_initialize_K(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_memory *mem, sim_irk_workspace *ws)
{
    if (is_dirk_tableau(opts->collocation_type))
    {
        sim_irk_initialize_K_dirk(dims, opts, in, mem, ws);
    }
    else
    {
        sim_irk_initialize_K_dense(dims, opts, in, mem, ws);
    }
}

void sim_irk_initialize(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_out *out, sim_irk_memory *mem, sim_irk_workspace *ws, irk_model *model)
{
    /* Initialize functions */
    sim_irk_initialize_functions(dims, opts, in, out, mem, ws, model);

    /* Initialize & Pack */
    // initialize times
    out->info->LAtime = 0.0;
    out->info->ADtime = 0.0;

    // initialize counts
    out->info->n_factor = 0;
    out->info->n_backsolve = 0;

    if (NF_P > 0)
    {
        if (model->impl_dae_jac_p == NULL)
        {
            printf("sim IRK: impl_dae_jac_p is not provided but sens_forw_p=true.\n");
            exit(1);
        }
        blasfeo_dgese(NX, NP, 0.0, mem->S_p, 0, 0);
    }

    blasfeo_dvecse(NK, 0.0, ws->lambdaK, 0);
    if (opts->sens_hess){
        blasfeo_dgese(NX + NU, NX + NU, 0.0, &ws->Hess, 0, 0);
    }
    blasfeo_pack_dvec(NX, in->x, 1, ws->xn, 0);
    blasfeo_pack_dmat(NX, NX + NU, in->S_forw, NX, ws->S_forw, 0, 0);

    blasfeo_pack_dvec(NX + NU, in->S_adj, 1, ws->lambda, 0);
    blasfeo_dvecse(NU, 0.0, ws->lambda, NX);
    sim_irk_initialize_K(dims, opts, in, mem, ws);

    // initialize_cost_model
    ocp_nlp_cost_capsule *cost_capsule = mem->cost_capsule;
    if (opts->cost_computation)
    {
        ocp_nlp_cost_config *cost_config = cost_capsule->config;
        struct blasfeo_dvec *cost_grad = cost_config->memory_get(cost_capsule->memory, "grad");
        double *cost_fun = cost_config->memory_get(cost_capsule->memory, "fun");

        // initialize cost_fun, cost_grad, cost_hess
        blasfeo_dvecse(NX+NU, 0.0, cost_grad, 0);
        blasfeo_dgese(NX+NU, NX+NU, 0.0, mem->cost_hess, 0, 0);
        *cost_fun = 0.0;
        if (NZ > 0)
        {
            printf("\nIRK cost_computation not implemented for NZ>0!\n\n");
            exit(1);
        }
    }

    // initialize step pointers
    ws->dK_dxu_ss = ws->dK_dxu;
    ws->dG_dK_ss = ws->dG_dK;
    ws->dG_dxu_ss = ws->dG_dxu;
    ws->ipiv_ss = ws->ipiv;
    ws->S_forw_ss = ws->S_forw;

    // in DIRK zero out the nx part of dG_dxu
    if (is_dirk_tableau(opts->collocation_type))
    {
        blasfeo_dgese(NK,NX, 0.0, ws->dG_dxu_ss, 0, 0);
    }
    *ws->single_lu_ss = false;
    // zero out the zero vector!
    blasfeo_dvecse(NX, 0.0, ws->zero, 0);
}

static inline void sim_irk_eval_x_ii_integral(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, int ii, struct blasfeo_dvec *x0, struct blasfeo_dvec *K)
{
    blasfeo_dveccp(NX, K, ii * (NX+NZ), ws->xt, 0);
}

static inline void sim_irk_eval_x_ii_implicit(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, int ii, struct blasfeo_dvec *x0, struct blasfeo_dvec *K)
{
    // calculate into ws->xt the ii-th stage value
    double a;
    double step = in->T / opts->num_steps;

    blasfeo_dveccp(NX, x0, 0, ws->xt, 0);
    for (int jj = 0; jj < NS; jj++)
    {
        a = opts->A_mat[ii + NS * jj] * step;
        // xt = xt + T_int * a[i,j]*K_j
        blasfeo_daxpy(NX, a, K, jj * NX, ws->xt, 0, ws->xt, 0);
    }
}

static inline void sim_irk_eval_x_ii(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, int ii, struct blasfeo_dvec *x0, struct blasfeo_dvec *K)
{
    // compute the sparsity pattern of the A matrix
    if (is_dirk_tableau(opts->collocation_type))
    {
        sim_irk_eval_x_ii_integral(dims, opts, in, ws, ii, x0, K);
    }
    else
    {
        sim_irk_eval_x_ii_implicit(dims, opts, in, ws, ii, x0, K);
    }
}

static inline int sim_irk_jj_max(sim_opts *opts, int ii)
{
    // compute the sparsity pattern of the A matrix
    if (opts->collocation_type == SDIRK || opts->collocation_type == DIRK)
    {
        return ii+1;
    }
    else if (opts->collocation_type == ESDIRK)
    {
        return ii==0 ? 0 : ii+1;
    }
    else
    {
        return NS;
    }
}

static inline void sim_irk_setup_impl_ode_args(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, int ss, int ii, struct blasfeo_dvec *x0, struct blasfeo_dvec *K)
{
    double step = in->T / opts->num_steps;
    // Set up values for stage ii
    // set up input for impl_ode
    if (is_dirk_tableau(opts->collocation_type)) // integral type
    {
        blasfeo_dveccp(NX, K, ii * (NX+NZ), ws->xt, 0);
        // use z_i of K = (k_1,..., k_{NS}, z_1,..., z_{NS})
        ws->impl_ode_z_in.xi = ii * (NX + NZ) + NX;
    }
    else
    {
        // use k_i of K = (k_1,..., k_{NS}, z_1,..., z_{NS})
        ws->impl_ode_xdot_in.xi = ii * NX;
        // use z_i of K = (k_1,..., k_{NS}, z_1,..., z_{NS})
        ws->impl_ode_z_in.xi    = NS * NX + ii * NZ;
        // build stage value
        sim_irk_eval_x_ii(dims, opts, in, ws, ii, x0, K);
    }
    // set up current time
    ws->t_current = in->t0 + ss * step + opts->c_vec[ii] * step;
    // set up output to rG
    ws->impl_ode_res_out.xi = ii * (NX + NZ);
}

static inline void sim_irk_build_jacG_integral(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, int ii)
{
    // Assume the df_d* has been evaluated already
    double step = in->T / opts->num_steps;
    double a = opts->A_mat[ii + NS * ii];
    int nxz = NX+NZ;

    // Build diagonal contribution for dG_dx0
    double sum_a = a;
    for (int jj = ii-1; jj >= 0; jj--)
    {
        sum_a += opts->A_mat[ii + NS * jj];
    }
    // First clear diagonal
    // TODO(@anton) There is no diase, which takes no vector. This is a bit annoying.
    blasfeo_ddiain(NX, 0.0, ws->xt, 0, ws->dG_dxu_ss, ii * (nxz), 0);
    // set diagonal
    blasfeo_ddiare(NX, -sum_a, ws->dG_dxu_ss, ii * (nxz), 0);
    // Dense contribution for dG_du
    blasfeo_dgecpsc(nxz, NU, step, &ws->df_du, 0, 0, ws->dG_dxu_ss, ii * (nxz), NX);

    // Always add the diagonal part
    // TODO(@anton) do a microbenchmark here. This could be bad for cache misses
    blasfeo_dgecpsc(nxz, NX, step, &ws->df_dx, 0, 0,
                    ws->dG_dK_ss, 0, ii * nxz);
    blasfeo_dgecpsc(nxz, NZ, step, &ws->df_dz, 0, 0,
                    ws->dG_dK_ss, 0, ii * nxz + NX);

    // Add the A matrix contribution
    blasfeo_ddiare(NX, a, ws->dG_dK_ss, 0, ii * nxz);
    // In the integral case, do not actually populate the off-diagonal blocks
    // as they are all just constant times identity.
}

static inline void sim_irk_build_jacG_implicit(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, int ii)
{
    // Assume the df_d* has been evaluated already
    double a;
    double step = in->T / opts->num_steps;

    blasfeo_dgecp(NX + NZ, NX, &ws->df_dx, 0, 0, ws->dG_dxu_ss, ii * (NX + NZ), 0);
    blasfeo_dgecp(NX + NZ, NU, &ws->df_du, 0, 0, ws->dG_dxu_ss, ii * (NX + NZ), NX);

    // Always add the diagonal part
    blasfeo_dgead(NX + NZ, NX, 1, &ws->df_dxdot, 0, 0,
                  ws->dG_dK_ss, ii * (NX + NZ), ii * NX);
    blasfeo_dgead(NX + NZ, NZ, 1, &ws->df_dz,    0, 0,
                  ws->dG_dK_ss, ii * (NX + NZ), (NX * NS) + ii * NZ);

    int jj_max = sim_irk_jj_max(opts, ii);
    // compute the blocks of dG_dK_ss
    for (int jj = 0; jj < jj_max; jj++)
    {  // compute the block (ii,jj)th block of dG_dK_ss
        a = opts->A_mat[ii + NS * jj] * step;
        blasfeo_dgead(NX + NZ, NX, a, &ws->df_dx, 0, 0,
                      ws->dG_dK_ss, ii * (NX + NZ), jj * NX);
    }  // end jj
}

static inline void sim_irk_build_jacG(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, int ii)
{
    if (is_dirk_tableau(opts->collocation_type)) // integral type
    {
        sim_irk_build_jacG_integral(dims, opts, in, ws, ii);
    }
    else
    {
        sim_irk_build_jacG_implicit(dims, opts, in, ws, ii);
    }
}

void sim_irk_eval_jacG(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, irk_model *model, int ss, struct blasfeo_dvec *x0, struct blasfeo_dvec *K)
{
    // initialize dG_dK_ss with zeros
    if (!is_dirk_tableau(opts->collocation_type))
    {
        blasfeo_dgese(NK, NK, 0.0, ws->dG_dK_ss, 0, 0);
    }
    // zero out xt
    blasfeo_dvecse(NX, 0.0, ws->xt, 0);

    // evaluate dG_dK_ss(xn,Kn)
    for (int ii = 0; ii < NS; ii++)
    {
        // Set up values for stage ii
        sim_irk_setup_impl_ode_args(dims, opts, in, ws, ss, ii, x0, K);

        acados_tic(&ws->timer_ad);
        model->impl_ode_jac_x_xdot_u_z->evaluate(
            model->impl_ode_jac_x_xdot_u_z, ws->impl_ode_type_in, ws->impl_ode_in,
            ws->impl_ode_jac_x_xdot_u_z_type_out, ws->impl_ode_jac_x_xdot_u_z_out);
        ws->timing_ad += acados_toc(&ws->timer_ad);

        sim_irk_build_jacG(dims, opts, in, ws, ii);
    }  // end ii
}

void sim_irk_eval_G(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, irk_model *model, int ss, struct blasfeo_dvec *x0, struct blasfeo_dvec *K)
{
    double step = in->T / opts->num_steps;

    double a;

    // zero out xt!
    blasfeo_dvecse(NX, 0.0, ws->xt, 0);
    for (int ii = 0; ii < NS; ii++)
    {
        int ai = ii * (NX + NZ);

        // Set up values for stage ii
        sim_irk_setup_impl_ode_args(dims, opts, in, ws, ss, ii, x0, K);

        acados_tic(&ws->timer_ad);
        model->impl_ode_fun->evaluate(model->impl_ode_fun, ws->impl_ode_type_in,
                                      ws->impl_ode_in, ws->impl_ode_fun_type_out,
                                      ws->impl_ode_fun_out);
        ws->timing_ad += acados_toc(&ws->timer_ad);

        if (is_dirk_tableau(opts->collocation_type)) // integral type
        {
            // multiply rg by step
            blasfeo_dvecsc(NX + NZ, step, ws->rG, ai);

            // subtract out the contribution from the current state:
            for (int jj = 0; jj<=ii; jj++)
            {
                a = opts->A_mat[ii + NS * jj];
                blasfeo_dvecad(NX, -a, ws->xn, 0, ws->rG, ai);
                blasfeo_dvecad(NX, a, ws->K, jj * (NX + NZ), ws->rG, ai);
            }
        }
    }
}

void sim_irk_eval_G_jacG(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, irk_model *model, int ss, struct blasfeo_dvec *x0, struct blasfeo_dvec *K)
{
    double step = in->T / opts->num_steps;
    double a;

    // initialize dG_dK_ss with zeros
    acados_tic(&ws->timer_aux1);
    if (!is_dirk_tableau(opts->collocation_type))
    {
        blasfeo_dgese(NK, NK, 0.0, ws->dG_dK_ss, 0, 0);
    }
    //blasfeo_dgese(NK, NX+NU, 0.0, ws->dG_dxu_ss, 0, 0);
    // zero out xt
    blasfeo_dvecse(NX, 0.0, ws->xt, 0);
    ws->T1 += acados_toc(&ws->timer_aux1);

    if (is_singly_implicit(opts->collocation_type) && opts->exploit_singly_implicit)
    {
        // take z at first abcissa
        ws->impl_ode_z_in.xi = NX;
        // setup x as xn
        blasfeo_dveccp(NX, x0, 0, ws->xt, 0);
        // set up current time
        ws->t_current = in->t0 + ss * step;
        // set up output to rG
        ws->impl_ode_res_out.xi = 0;

        // evaluate the ode function & jacobian w.r.t. x, xdot;
        // &  compute jacobian dG_dK_ss;
        acados_tic(&ws->timer_ad);
        model->impl_ode_fun_jac_x_xdot_z->evaluate(
            model->impl_ode_fun_jac_x_xdot_z, ws->impl_ode_type_in, ws->impl_ode_in,
            ws->impl_ode_fun_jac_x_xdot_z_type_out, ws->impl_ode_fun_jac_x_xdot_z_out);
        ws->timing_ad += acados_toc(&ws->timer_ad);

        // build in first jacG
        sim_irk_build_jacG(dims, opts, in, ws, 0);

        // eval G
        sim_irk_eval_G(dims, opts, in, ws, model, ss, x0, K);
    }
    else
    {
        for (int ii = 0; ii < NS; ii++)
        {
            int ai = ii * (NX + NZ);
            // Set up values for stage ii
            sim_irk_setup_impl_ode_args(dims, opts, in, ws, ss, ii, x0, K);

            // evaluate the ode function & jacobian w.r.t. x, xdot;
            // &  compute jacobian dG_dK_ss;
            acados_tic(&ws->timer_ad);
            model->impl_ode_fun_jac_x_xdot_z->evaluate(
                model->impl_ode_fun_jac_x_xdot_z, ws->impl_ode_type_in, ws->impl_ode_in,
                ws->impl_ode_fun_jac_x_xdot_z_type_out, ws->impl_ode_fun_jac_x_xdot_z_out);
            ws->timing_ad += acados_toc(&ws->timer_ad);

            sim_irk_build_jacG(dims, opts, in, ws, ii);
            if (is_dirk_tableau(opts->collocation_type)) // integral type
            {
                // multiply rg by step
                blasfeo_dvecsc(NX + NZ, step, ws->rG, ai);

                // subtract out the contribution from the current state:
                for (int jj = 0; jj<=ii; jj++)
                {
                    a = opts->A_mat[ii + NS * jj];
                    blasfeo_dvecad(NX, -a, ws->xn, 0, ws->rG, ai);
                    blasfeo_dvecad(NX, a, ws->K, jj * (NX + NZ), ws->rG, ai);
                }
            }
        } // end ii
    }
}


void sim_irk_factorize_jacG_dirk(sim_irk_dims *dims, sim_opts *opts, sim_irk_workspace *ws, bool newton)
{
    int nxz = NX + NZ;

    // Factorize the blocks on the diagonal in a DIRK method
    if (newton && is_singly_implicit(opts->collocation_type) && opts->exploit_singly_implicit)
    {
        // reuse of the diagonal block to minimize function eval.
        acados_tic(&ws->timer_la);
        blasfeo_dgetrf_rp(nxz, nxz, ws->dG_dK_ss, 0, 0,
                          ws->dG_dK_ss, 0, 0, ws->ipiv_ss);
        ws->timing_la += acados_toc(&ws->timer_la);
        *ws->single_lu_ss = true;
    }
    else
    {
        acados_tic(&ws->timer_la);
        for (int ii = 0; ii < NS; ii++)
        {
            int ai = ii * nxz;
            // Factorize the ii-th block
            blasfeo_dgetrf_rp(nxz, nxz, ws->dG_dK_ss, 0, ai,
                              ws->dG_dK_ss, 0, ai, ws->ipiv_ss + ai);
        }
        ws->timing_la += acados_toc(&ws->timer_la);
        *ws->single_lu_ss = false;
    }
}

void sim_irk_factorize_jacG_dense(sim_irk_dims *dims, sim_opts *opts, sim_irk_workspace *ws)
{
    // DGETRF computes an LU factorization of a general M-by-N matrix A
    // using partial pivoting with row interchanges.
    acados_tic(&ws->timer_la);
    blasfeo_dgetrf_rp(NK, NK, ws->dG_dK_ss, 0, 0, ws->dG_dK_ss, 0, 0, ws->ipiv_ss);
    ws->timing_la += acados_toc(&ws->timer_la);
}

void sim_irk_factorize_jacG(sim_irk_dims *dims, sim_opts *opts, sim_irk_workspace *ws, bool newton)
{
    if (is_dirk_tableau(opts->collocation_type))
    {
        sim_irk_factorize_jacG_dirk(dims, opts, ws, newton);
    }
    else
    {
        sim_irk_factorize_jacG_dense(dims, opts, ws);
    }
}

void sim_irk_backsolve_jacG_dirk(sim_irk_dims *dims, sim_opts *opts, sim_irk_workspace *ws)
{
    // TODO(@anton) I should probably write a block diagonal blasfeo kernel!
    //              For maximum HP.

    double a;
    int nxz = NX + NZ;
    acados_tic(&ws->timer_la);
    for (int ii = 0; ii < NS; ii++)
    {
        int ai = ii * nxz;

        // Add multiples of all prior solution to current rhs.
        for (int jj = 0; jj < ii; jj++)
        {
            int aj = jj * nxz;
            a = opts->A_mat[ii + NS * jj];
            blasfeo_dvecad(NX, -a, ws->rG, aj, ws->rG, ai);
        }


        if (*ws->single_lu_ss)
        {
            // permute the rhs
            blasfeo_dvecpe(nxz, ws->ipiv_ss, ws->rG, ai);
            // solve dG_dK_ss * y = rG, dG_dK_ss on the (l)eft, (l)ower-trian, (n)o-trans
            // (u)nit trian
            blasfeo_dtrsv_lnu(nxz, ws->dG_dK_ss, 0, 0, ws->rG, ai, ws->rG, ai);

            // solve dG_dK_ss * x = rG, dG_dK_ss on the (l)eft, (u)pper-trian, (n)o-trans
            // (n)o unit trian , and store x in rG
            blasfeo_dtrsv_unn(nxz, ws->dG_dK_ss, 0, 0, ws->rG, ai, ws->rG, ai);
        }
        else
        {
            // permute the rhs
            blasfeo_dvecpe(nxz, ws->ipiv_ss + ai, ws->rG, ai);
            
            // solve dG_dK_ss * y = rG, dG_dK_ss on the (l)eft, (l)ower-trian, (n)o-trans
            // (u)nit trian
            blasfeo_dtrsv_lnu(nxz, ws->dG_dK_ss, 0, ai, ws->rG, ai, ws->rG, ai);

            // solve dG_dK_ss * x = rG, dG_dK_ss on the (l)eft, (u)pper-trian, (n)o-trans
            // (n)o unit trian , and store x in rG
            blasfeo_dtrsv_unn(nxz, ws->dG_dK_ss, 0, ai, ws->rG, ai, ws->rG, ai);
        }

    }
    ws->timing_la += acados_toc(&ws->timer_la);
}

void sim_irk_backsolve_jacG_dense(sim_irk_dims *dims, sim_opts *opts, sim_irk_workspace *ws)
{
    acados_tic(&ws->timer_la);
    // permute also the r.h.s
    blasfeo_dvecpe(NK, ws->ipiv_ss, ws->rG, 0);

    // solve dG_dK_ss * y = rG, dG_dK_ss on the (l)eft, (l)ower-trian, (n)o-trans
    // (u)nit trian
    blasfeo_dtrsv_lnu(NK, ws->dG_dK_ss, 0, 0, ws->rG, 0, ws->rG, 0);

    // solve dG_dK_ss * x = rG, dG_dK_ss on the (l)eft, (u)pper-trian, (n)o-trans
    // (n)o unit trian , and store x in rG
    blasfeo_dtrsv_unn(NK, ws->dG_dK_ss, 0, 0, ws->rG, 0, ws->rG, 0);
    ws->timing_la += acados_toc(&ws->timer_la);
}

void sim_irk_backsolve_jacG(sim_irk_dims *dims, sim_opts *opts, sim_irk_workspace *ws)
{
    if (is_dirk_tableau(opts->collocation_type))
    {
        sim_irk_backsolve_jacG_dirk(dims, opts, ws);
    }
    else
    {
        sim_irk_backsolve_jacG_dense(dims, opts, ws);
    }
}

void sim_irk_backsolve_jacG_T_dirk(sim_irk_dims *dims, sim_opts *opts, sim_irk_workspace *ws)
{
    // TODO(@anton) I should probably write a block diagonal blasfeo kernel!
    //              For maximum HP.

    double a;
    int nxz = NX + NZ;
    acados_tic(&ws->timer_la);
    for (int ii = NS-1; ii >= 0; ii--)
    {
        // First backsolve everything w.r.t U
        int ai = ii * nxz;
        if (*ws->single_lu_ss)
        {
            blasfeo_dtrsv_utn(nxz, ws->dG_dK_ss, 0, 0, ws->lambdaK, ai, ws->lambdaK, ai);
            blasfeo_dtrsv_ltu(nxz, ws->dG_dK_ss, 0, 0, ws->lambdaK, ai, ws->lambdaK, ai);
            blasfeo_dvecpei(nxz, ws->ipiv_ss, ws->lambdaK, ai);
        }
        else
        {
            blasfeo_dtrsv_utn(nxz, ws->dG_dK_ss, 0, ai, ws->lambdaK, ai, ws->lambdaK, ai);
            blasfeo_dtrsv_ltu(nxz, ws->dG_dK_ss, 0, ai, ws->lambdaK, ai, ws->lambdaK, ai);
            blasfeo_dvecpei(nxz, ws->ipiv_ss+ai, ws->lambdaK, ai);
        }
        for (int jj = ii-1; jj >= 0; jj--)
        {
            int aj = jj * nxz;
            a = opts->A_mat[ii + NS * jj];
            blasfeo_dvecad(NX, -a, ws->lambdaK, ai, ws->lambdaK, aj);
        }

    }
    ws->timing_la += acados_toc(&ws->timer_la);
}

void sim_irk_backsolve_jacG_T_dense(sim_irk_dims *dims, sim_opts *opts, sim_irk_workspace *ws)
{
    // obtain lambdaK by solving linear system lambdaK <- (dG_dK)^(-T) lambdaK;
    acados_tic(&ws->timer_la);
    // solve linear system
    blasfeo_dtrsv_utn(NK, ws->dG_dK_ss, 0, 0, ws->lambdaK, 0, ws->lambdaK, 0);
    blasfeo_dtrsv_ltu(NK, ws->dG_dK_ss, 0, 0, ws->lambdaK, 0, ws->lambdaK, 0);
    blasfeo_dvecpei(NK, ws->ipiv_ss, ws->lambdaK, 0);
    ws->timing_la += acados_toc(&ws->timer_la);
}

void sim_irk_backsolve_jacG_T(sim_irk_dims *dims, sim_opts *opts, sim_irk_workspace *ws)
{
    if (is_dirk_tableau(opts->collocation_type))
    {
        sim_irk_backsolve_jacG_T_dirk(dims, opts, ws);
    }
    else
    {
        sim_irk_backsolve_jacG_T_dense(dims, opts, ws);
    }
}

void sim_irk_backsolve_jacG_mat_dirk(sim_irk_dims *dims, sim_opts *opts, sim_irk_workspace *ws, int m, struct blasfeo_dmat* rhs, struct blasfeo_dmat* out)
{
    double a;
    int nxz = NX + NZ;
    acados_tic(&ws->timer_la);
    for (int ii = 0; ii < NS; ii++)
    {
        int ai = ii * nxz;
        // TODO(@anton) remove once dtrsm/v doesn't call reference implementation
        blasfeo_dgecp(nxz, m, rhs, ai, 0, ws->Mxut, 0, 0);
        for (int jj = 0; jj < ii; jj++)
        {
            int aj = jj * nxz;
            a = opts->A_mat[ii + NS * jj];
            // Build the rhs from prior stage solutions
            blasfeo_dgead(NX, m, -a, out, aj, 0, ws->Mxut, 0, 0);
        }
        // permute the rhs
        if (*ws->single_lu_ss)
        {
            blasfeo_drowpe(nxz, ws->ipiv_ss, m, ws->Mxut, 0, 0);
            // backsolve
            blasfeo_dtrsm_llnu(nxz, m, 1.0, ws->dG_dK_ss, 0, 0, ws->Mxut, 0, 0, ws->Mxut, 0, 0);
            blasfeo_dtrsm_lunn(nxz, m, 1.0, ws->dG_dK_ss, 0, 0, ws->Mxut, 0, 0, ws->Mxut, 0, 0);
        }
        else
        {
            blasfeo_drowpe(nxz, ws->ipiv_ss + ai, m, ws->Mxut, 0, 0);
            // backsolve
            blasfeo_dtrsm_llnu(nxz, m, 1.0, ws->dG_dK_ss, 0, ai, ws->Mxut, 0, 0, ws->Mxut, 0, 0);
            blasfeo_dtrsm_lunn(nxz, m, 1.0, ws->dG_dK_ss, 0, ai, ws->Mxut, 0, 0, ws->Mxut, 0, 0);
        }
        blasfeo_dgecp(nxz, m, ws->Mxut, 0, 0, out, ai, 0);
    }
    ws->timing_la += acados_toc(&ws->timer_la);
}

void sim_irk_backsolve_jacG_mat_dense(sim_irk_dims *dims, sim_opts *opts, sim_irk_workspace *ws, int m, struct blasfeo_dmat* rhs, struct blasfeo_dmat* out)
{
    acados_tic(&ws->timer_la);
    blasfeo_drowpe(NK, ws->ipiv_ss, m, rhs, 0, 0);
    blasfeo_dtrsm_llnu(NK, m, 1.0, ws->dG_dK_ss, 0, 0, rhs, 0, 0, out, 0, 0);
    blasfeo_dtrsm_lunn(NK, m, 1.0, ws->dG_dK_ss, 0, 0, rhs, 0, 0, out, 0, 0);
    ws->timing_la += acados_toc(&ws->timer_la);
}

static inline void sim_irk_backsolve_jacG_mat(sim_irk_dims *dims, sim_opts *opts, sim_irk_workspace *ws, int m, struct blasfeo_dmat* rhs, struct blasfeo_dmat* out)
{
    if (is_dirk_tableau(opts->collocation_type))
    {
        sim_irk_backsolve_jacG_mat_dirk(dims, opts, ws, m, rhs, out);
    }
    else
    {
        sim_irk_backsolve_jacG_mat_dense(dims, opts, ws, m, rhs, out);
    }
}

void sim_irk_solve(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_out *out, sim_irk_memory *mem, sim_irk_workspace *ws, irk_model *model, int ss)
{
    double prev_step_norm = -1.0;
    bool refresh_jac = false;
    for (int iter = 0; iter < opts->newton_iter; iter++)
    {
        if ((opts->jac_reuse && (ss == 0) && (iter == 0)) || (!opts->jac_reuse) || refresh_jac)
        {
            sim_irk_eval_G_jacG(dims, opts, in, ws, model, ss, ws->xn, ws->K);
            acados_tic(&ws->timer_aux3);
            sim_irk_factorize_jacG(dims, opts, ws, true);
            ws->T3 += acados_toc(&ws->timer_aux3);
            ws->n_factor++;
        }
        else
        {
            sim_irk_eval_G(dims, opts, in, ws, model, ss, ws->xn, ws->K);
        }

        acados_tic(&ws->timer_aux2);
        sim_irk_backsolve_jacG(dims, opts, ws);
        ws->T2 += acados_toc(&ws->timer_aux2);
        ws->n_backsolve++;

        // scale and add a generic strmat into a generic strmat // K = K - rG, where rG is
        // [DeltaK, DeltaZ]
        blasfeo_daxpy(NK, -1.0, ws->rG, 0, ws->K, 0, ws->K, 0);

        if (opts->jac_reuse && opts->jac_reuse_refresh_ratio > 0.0)
        {
            double step_norm;
            blasfeo_dvecnrm_inf(NK, ws->rG, 0, &step_norm);
            // not for steps at rounding level, which need no new Jacobian
            refresh_jac = prev_step_norm > 0.0 && step_norm > 1e-10
                          && step_norm > opts->jac_reuse_refresh_ratio * prev_step_norm;
            prev_step_norm = step_norm;
        }

        // check early termination based on tolerance
        if (opts->newton_tol > 0)
        {
            double norm;
            blasfeo_dvecnrm_inf(NK, ws->rG, 0, &norm);
            if (norm < opts->newton_tol)
            {
                break;
            }
        }
    } // end newton_iter
}

void sim_irk_compute_cost(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_memory *mem, sim_irk_workspace *ws, int ss)
{
    // NOTE(@anton) this assumes that ws->dK_dxu_ss is correct if forward sensitivities are required.
    // Cost integration
    ocp_nlp_cost_capsule *cost_capsule = mem->cost_capsule;
    ocp_nlp_cost_config *cost_config = cost_capsule->config;
    int num_steps = opts->num_steps;
    double step = in->T / num_steps;
    double a;

    for (int ii = 0; ii < NS; ii++)
    {
        // compute t_ii and x_ii
        sim_irk_eval_x_ii(dims, opts, in, ws, ii, ws->xn, ws->K);
        ws->t_current = in->t0 + ss * step + opts->c_vec[ii] * step;

        if (is_dirk_tableau(opts->collocation_type))
        {
            ws->impl_ode_z_in.xi = ii * (NX + NZ) + NX;
        }
        else
        {
            ws->impl_ode_z_in.xi = NS * NX + ii * NZ;
        }

        // compute sensitivity (S_forw_stage)
        if ( opts->sens_forw || opts->sens_hess || opts->sens_forw_p )
        {
            if (is_dirk_tableau(opts->collocation_type))
            {
                double sum_a = 0.0;
                for (int jj = 0; jj <= ii; jj++)
                {
                    sum_a += opts->A_mat[ii + NS * jj];
                }
                blasfeo_dgecpsc(NX, NX + NU, 1.0 - sum_a, ws->S_forw_ss, 0, 0, ws->S_forw_stage, 0, 0);
                for (int jj = 0; jj <= ii; jj++)
                {
                    a = opts->A_mat[ii + NS * jj];
                    blasfeo_dgead(NX, NX + NU, -a, ws->dK_dxu_ss, jj * (NX + NZ), 0, ws->S_forw_stage, 0, 0);
                }
            }
            else
            {
                blasfeo_dgecp(NX, NX+NU, ws->S_forw_ss, 0, 0, ws->S_forw_stage, 0, 0);
                for (int jj = 0; jj < NS; jj++)
                {
                    a = opts->A_mat[ii + NS * jj] * step;
                    // NOTE(oj): dK_dxu_ss is actually -dK_dxu_ss, because alpha = -1.0 was not supported by blasfeo initially
                    blasfeo_dgead(NX, NX+NU, -a, ws->dK_dxu_ss, jj*NX, 0, ws->S_forw_stage, 0, 0);
                }
            }
            cost_config->add_integrator_stage_cost_grad_hess(cost_capsule, ws->xt, in->u, &ws->impl_ode_z_in, ws->S_forw_stage, ws->t_current, opts->b_vec[ii]/num_steps, mem->cost_hess);
        }
        else
        {
            cost_config->add_integrator_stage_cost(cost_capsule, ws->xt, in->u, &ws->impl_ode_z_in, ws->t_current, opts->b_vec[ii]/num_steps);
        }
    }
}

void sim_irk_build_dK_dxu_dirk(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, int ss)
{
    // NOTE(@anton): this is currently identical to the dense case
    //               however, we could exploit structure in dG_dxu_ss to improve this.
    //               This contributes a very low order term to the number of flops however.
    if (in->identity_seed && ss == 0) // omit matrix multiplication for identity seed
    {
        blasfeo_dgecp(NK, NX + NU, ws->dG_dxu_ss, 0, 0, ws->dK_dxu_ss, 0, 0);
    }
    else
    {
        // dK_dw = 0 * dK_dw + 1 * dG_dx * S_forw_old
        blasfeo_dgemm_nn(NK, NX + NU, NX, 1.0, ws->dG_dxu_ss, 0, 0, ws->S_forw_ss, 0,
                         0, 0.0, ws->dK_dxu_ss, 0, 0, ws->dK_dxu_ss, 0, 0);
        // dK_du = dK_du + 1 * dG_du
        blasfeo_dgead(NK, NU, 1.0, ws->dG_dxu_ss, 0, NX, ws->dK_dxu_ss, 0, NX);
    }
}

void sim_irk_build_dK_dxu_dense(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, int ss)
{
    if (in->identity_seed && ss == 0) // omit matrix multiplication for identity seed
    {
        blasfeo_dgecp(NK, NX + NU, ws->dG_dxu_ss, 0, 0, ws->dK_dxu_ss, 0, 0);
    }
    else
    {
        // dK_dw = 0 * dK_dw + 1 * dG_dx * S_forw_old
        blasfeo_dgemm_nn(NK, NX + NU, NX, 1.0, ws->dG_dxu_ss, 0, 0, ws->S_forw_ss, 0,
                         0, 0.0, ws->dK_dxu_ss, 0, 0, ws->dK_dxu_ss, 0, 0);
        // dK_du = dK_du + 1 * dG_du
        blasfeo_dgead(NK, NU, 1.0, ws->dG_dxu_ss, 0, NX, ws->dK_dxu_ss, 0, NX);
    }
}

static inline void sim_irk_update_sensitivities_dirk(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, double step)
{
    // NOTE(oj): dK_dxu_ss is actually -dK_dxu_ss, because alpha = -1.0
    // was not supported by blasfeos backsolve initially.
    if (is_stiffly_accurate(opts->collocation_type, NS))
    {
        blasfeo_dgecpsc(NX, NX + NU, -1.0, ws->dK_dxu_ss, (NS - 1) * (NX + NZ), 0, ws->S_forw_ss, 0, 0);
    }
    else
    {
        // Add contributions1 x(n+1) = x(n) + b_1(s_1 - x(n)) + b_2(s_2 - x(n)) + ...
        double sum_b = 1.0;
        for (int jj = 0; jj < NS; jj++)
        {
            sum_b -= opts->b_vec[jj];
        }
        blasfeo_dgesc(NX, NX + NU, sum_b, ws->S_forw_ss, 0, 0);
        for (int jj = 0; jj < NS; jj++)
        {
            blasfeo_dgead(NX, NX + NU, -opts->b_vec[jj], ws->dK_dxu_ss, jj * (NX + NZ), 0,
                          ws->S_forw_ss, 0, 0);
        }
    }
}

static inline void sim_irk_update_sensitivities_dense(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, double step)
{
    // NOTE(oj): dK_dxu_ss is actually -dK_dxu_ss, because alpha = -1.0
    // was not supported by blasfeos backsolve initially.
    for (int jj = 0; jj < NS; jj++)
        blasfeo_dgead(NX, NX + NU, -step * opts->b_vec[jj], ws->dK_dxu_ss, jj * NX, 0,
                      ws->S_forw_ss, 0, 0);
}

static inline void sim_irk_update_sensitivities(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, double step)
{
    if (is_dirk_tableau(opts->collocation_type))
    {
        sim_irk_update_sensitivities_dirk(dims, opts, in, ws, step);
    }
    else
    {
        sim_irk_update_sensitivities_dense(dims, opts, in, ws, step);
    }
}

static inline void sim_irk_update_x_dirk(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws)
{
    if (is_stiffly_accurate(opts->collocation_type, NS))
    {
        blasfeo_dveccp(NX, ws->K, (NS - 1) * (NX + NZ), ws->xn, 0);
    }
    else
    {
        blasfeo_dveccp(NX, ws->xn, 0, ws->xt, 0);
        for (int ii = 0; ii < NS; ii++)
        {
            // xn += b_i * k_i
            blasfeo_daxpy(NX, opts->b_vec[ii], ws->K, ii * (NX + NZ), ws->xn, 0, ws->xn, 0);
            // xn -= b_i * x(n)
            blasfeo_daxpy(NX, -opts->b_vec[ii], ws->xt, 0, ws->xn, 0, ws->xn, 0);
        }
    }
}

static inline void sim_irk_update_x_dense(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, double step)
{
    for (int ii = 0; ii < NS; ii++)
    {
        // xn += b_i * k_i
        blasfeo_daxpy(NX, step * opts->b_vec[ii], ws->K, ii * NX, ws->xn, 0, ws->xn, 0);
    }
}

static inline void sim_irk_update_x(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, double step)
{
    if (is_dirk_tableau(opts->collocation_type))
    {
        sim_irk_update_x_dirk(dims, opts, in, ws);
    }
    else
    {
        sim_irk_update_x_dense(dims, opts, in, ws, step);
    }
}

void sim_irk_build_dK_dxu(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, int ss)
{
    if (is_dirk_tableau(opts->collocation_type))
    {
        sim_irk_build_dK_dxu_dirk(dims, opts, in, ws, ss);
    }
    else
    {
        sim_irk_build_dK_dxu_dense(dims, opts, in, ws, ss);
    }
}

void sim_irk_forward_step(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_out *out, sim_irk_memory *mem, sim_irk_workspace *ws, irk_model *model, int ss)
{
    int num_steps = opts->num_steps;
    double step = in->T / num_steps;

    // decide whether results from forward sensitivity propagation are stored,
    // or if memory has to be reused --> set pointers accordingly
    if (opts->sens_hess){
        ws->dK_dxu_ss = ws->dK_dxu+ss;
        ws->dG_dK_ss = ws->dG_dK+ss;
        ws->dG_dxu_ss = ws->dG_dxu+ss;
        ws->ipiv_ss = ws->ipiv+(ss*NK);
        ws->single_lu_ss = ws->single_lu_traj+ss;
        ws->S_forw_ss = ws->S_forw+(ss+1);
        // copy current S_forw into S_forw_ss
        blasfeo_dgecp(NX, NX + NU, ws->S_forw+ss, 0, 0, ws->S_forw_ss, 0, 0);


        // copy last jacobian factorization into dG_dK_ss
        if (ss > 0 && opts->jac_reuse) {
            blasfeo_dgecp(NK, NK, ws->dG_dK+(ss-1), 0, 0, ws->dG_dK_ss, 0, 0);
            for (int ii = 0; ii < NK; ii++) {
                ws->ipiv_ss[ii] = ws->ipiv[NK*(ss-1) + ii];
            }
            ws->single_lu_traj[ss] = ws->single_lu_traj[ss - 1];
        }

        // in DIRK zero out the nx part of dG_dxu
        if (is_dirk_tableau(opts->collocation_type))
        {
            blasfeo_dgese(NK,NX, 0.0, ws->dG_dxu_ss, 0, 0);
        }
    }

    // do newton iters
    sim_irk_solve(dims, opts, in, out, mem, ws, model, ss);

    // save vectors
    if ( opts->sens_adj || opts->sens_hess )
    {
        blasfeo_dveccp(NX, ws->xn, 0, ws->xn_traj+ss, 0);
        blasfeo_dveccp(NK, ws->K, 0, ws->K_traj+ss, 0);
    }

    // evaluate forward sensitivities
    if ( opts->sens_forw || opts->sens_hess || opts->sens_forw_p )
    {
        // evaluate dG wrt K, u, x
        sim_irk_eval_jacG(dims, opts, in, ws, model, ss, ws->xn, ws->K);

        // factorize dG_dK_ss
        sim_irk_factorize_jacG(dims, opts, ws, false);

        if (opts->sens_forw || opts->sens_hess)
        {
            // obtain dK_dxu
            // set up right hand side
            sim_irk_build_dK_dxu(dims, opts, in, ws, ss);
            // solve linear system
            sim_irk_backsolve_jacG_mat(dims, opts, ws, NX + NU, ws->dK_dxu_ss, ws->dK_dxu_ss);
        }

        if (NF_P > 0)
        {
            // dK_dp = dG_dx * S_p
            blasfeo_dgemm_nn(NK, NP, NX, 1.0, ws->dG_dxu_ss, 0, 0, mem->S_p, 0, 0, 0.0, ws->dK_dp, 0, 0, ws->dK_dp, 0, 0);

            for (int ii = 0; ii < NS; ii++)
            {
                // stage state: xt = xn + h * sum_j A_ij * k_j
                sim_irk_eval_x_ii(dims, opts, in, ws, ii, ws->xn, ws->K);
                ws->t_current = in->t0 + ss * step + opts->c_vec[ii] * step;

                if (is_dirk_tableau(opts->collocation_type))
                {
                    ws->impl_ode_z_in.xi = ii * (NX + NZ) + NX;
                }
                else
                {
                    ws->impl_ode_xdot_in.xi = ii * NX;
                    ws->impl_ode_z_in.xi    = NS * NX + ii * NZ;
                }

                // eval df/dp
                model->impl_dae_jac_p->evaluate(model->impl_dae_jac_p, ws->impl_ode_type_in, ws->impl_ode_in,
                                                ws->impl_dae_jac_p_type_out, ws->impl_dae_jac_p_out);

                // dK_dp += df/dp (for DIRK, G_i = step * f_i + sum_{j<=i} a_{ij} (k_j - x_n))
                double p_scale = is_dirk_tableau(opts->collocation_type) ? step : 1.0;
                blasfeo_dgead(NX + NZ, NP, p_scale, ws->df_dp, 0, 0, ws->dK_dp, ii * (NX + NZ), 0);
            }

            // solve linear system
            sim_irk_backsolve_jacG_mat(dims, opts, ws, NP, ws->dK_dp, ws->dK_dp);

            // update S_p
            if (is_dirk_tableau(opts->collocation_type))
            {
                if (is_stiffly_accurate(opts->collocation_type, NS))
                {
                    blasfeo_dgecpsc(NX, NP, -1.0, ws->dK_dp, (NS - 1) * (NX + NZ), 0, mem->S_p, 0, 0);
                }
                else
                {
                    double sum_b = 1.0;
                    for (int jj = 0; jj < NS; jj++)
                    {
                        sum_b -= opts->b_vec[jj];
                    }
                    blasfeo_dgesc(NX, NP, sum_b, mem->S_p, 0, 0);
                    for (int jj = 0; jj < NS; jj++)
                    {
                        blasfeo_dgead(NX, NP, -opts->b_vec[jj], ws->dK_dp, jj * (NX + NZ), 0, mem->S_p, 0, 0);
                    }
                }
            }
            else
            {
                for (int jj = 0; jj < NS; jj++)
                    blasfeo_dgead(NX, NP, -step * opts->b_vec[jj], ws->dK_dp, jj * NX, 0, mem->S_p, 0, 0);
            }
        }

        if (opts->cost_computation)
        {
            // TODO(@anton): I am not sure _why_ it needs to be called here and in the
            //               else if branch. It seems it must happen before the next block but the
            //               dependency is not clear.
            sim_irk_compute_cost(dims, opts, in, mem, ws, ss);
        }

        // update forward sensitivity
        if (opts->sens_forw || opts->sens_hess)
        {
            sim_irk_update_sensitivities(dims, opts, in, ws, step);
        }
    }  // end if sens_forw || sens_hess || sens_forw_p
    else if (opts->cost_computation)
    {
        sim_irk_compute_cost(dims, opts, in, mem, ws, ss);
    }


    // obtain x(n+1)
    sim_irk_update_x(dims, opts, in, ws, step);

    // interpolate initial-time algebraic variables and sensitivities from first step
    if (ss == 0 && NZ > 0)
    {
        sim_irk_interpolate_z_and_alg_sens_step0(dims, opts, out, ws);
    }

    if (ss == num_steps-1)
    {
        // store last xdot, z values for next initialization
        if (!is_dirk_tableau(opts->collocation_type))
        {
            blasfeo_unpack_dvec(NX, ws->K, (NS-1) * NX, mem->xdot, 1);
        }
        int z_last_idx = is_dirk_tableau(opts->collocation_type) ? ((NS - 1) * (NX + NZ) + NX) : ((NS - 1) * NZ + NS * NX);
        blasfeo_unpack_dvec(NZ, ws->K, z_last_idx, mem->z, 1);
    }
}

void sim_irk_forward_sweep(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_out *out, sim_irk_memory *mem, sim_irk_workspace *ws, irk_model *model)
{
    int num_steps = opts->num_steps;

    // set input for forward sweep
    if (is_dirk_tableau(opts->collocation_type)) // integral type
    {
        ws->impl_ode_xdot_in.x = ws->zero; // Zero vector always
        ws->impl_ode_xdot_in.xi = 0;
        ws->impl_ode_z_in.x = ws->K;
    }
    else // standard type
    {
        ws->impl_ode_xdot_in.x = ws->K;
        ws->impl_ode_z_in.x = ws->K;
    }
    // Integrate for num_steps steps
    for (int ss = 0; ss < num_steps; ss++)
    {
        sim_irk_forward_step(dims, opts, in, out, mem, ws, model, ss);
    }

    // extract results from forward sweep to output
    blasfeo_unpack_dvec(NX, ws->xn, 0, out->xn, 1);

    // Extract forward sensitivities
    if ( opts->sens_forw || opts->sens_hess )
        blasfeo_unpack_dmat(NX, NX + NU, ws->S_forw+(opts->sens_hess ? num_steps : 0), 0, 0, out->S_forw, NX);

}

void sim_irk_eval_G_and_factorize(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, irk_model *model, int ss)
{
    // evaluate dG_dK_ss
    sim_irk_eval_jacG(dims, opts, in, ws, model, ss, ws->xn_traj+ss, ws->K_traj+ss);

    // factorize dG_dK_ss - already done in forw if hessian is active
    sim_irk_factorize_jacG(dims, opts, ws, false);
}

static inline void sim_irk_build_dxkzu_dw0_integral(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, irk_model *model, int ss, int ii)
{
    // printf("dxkzu_dw0 = (IRK, ss = %d) \n", ss);
    // blasfeo_print_exp_dmat(2 * NX + nu + NZ, NX + nu, dxkzu_dw0, 0, 0);
    // build stage value, and dxii_dw0
    // NOTE(@anton) we use xt for xdot!!!!
    // blasfeo_dveccp(NX, ws->K_traj+ss, ii * (NX + NZ), ws->xt, 0);
    // dxii_dw0
    blasfeo_dgecpsc(NX, NX+NU, -1.0, ws->dK_dxu_ss, ii*(NX + NZ), 0, &ws->dxkzu_dw0, 0, 0);
    // dk_dw0
    blasfeo_dgecpsc(NX, NX+NU, -1.0, ws->dK_dxu_ss, ii*(NX + NZ), 0, &ws->dxkzu_dw0, NX, 0);
    //blasfeo_dgecpsc(NX, NX+NU, -1.0, ws->dK_dxu_ss, ii*(NX + NZ), 0, &ws->dxkzu_dw0, NX, 0);
    // dz_dw0
    blasfeo_dgecpsc(NZ, NX+NU, -1.0, ws->dK_dxu_ss, ii*(NX + NZ) + NX, 0, &ws->dxkzu_dw0, 2*NX, 0);
    // du_dw0
    // TODO exploit the fact that this is [0, I] !!!
    blasfeo_dgese(NU, NX+NU, 0.0, &ws->dxkzu_dw0, 2*NX+NZ, 0);
    blasfeo_ddiare(NU, 1.0, &ws->dxkzu_dw0, 2*NX+NZ, NX);
}

static inline void sim_irk_build_dxkzu_dw0_implicit(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, irk_model *model, int ss, int ii)
{
    int num_steps = opts->num_steps;
    double step = in->T / num_steps;
    double a;
    blasfeo_dgecp(NX, NX+NU, ws->S_forw_ss, 0, 0, &ws->dxkzu_dw0, 0, 0);
    // printf("dxkzu_dw0 = (IRK, ss = %d) \n", ss);
    // blasfeo_print_exp_dmat(2 * NX + nu + NZ, NX + nu, dxkzu_dw0, 0, 0);
    // build stage value, and dxii_dw0
    blasfeo_dveccp(NX, ws->xn_traj+ss, 0, ws->xt, 0);
    for (int jj = 0; jj < NS; jj++)
    {
        a = opts->A_mat[ii + NS * jj] * step;
        blasfeo_daxpy(NX, a, ws->K_traj+ss, jj * NX, ws->xt, 0, ws->xt, 0);
        // dxii_dw0 += a * dkjj_dxu
        blasfeo_dgead(NX, NX + NU, -a, ws->dK_dxu_ss, jj * NX, 0, &ws->dxkzu_dw0, 0, 0);
    }
    // dk_dw0
    blasfeo_dgecpsc(NX, NX+NU, -1.0, ws->dK_dxu_ss, ii*NX, 0, &ws->dxkzu_dw0, NX, 0);
    // dz_dw0
    blasfeo_dgecpsc(NZ, NX+NU, -1.0, ws->dK_dxu_ss, NS*NX+ii*NZ, 0, &ws->dxkzu_dw0, 2*NX, 0);
    // du_dw0
    // TODO exploit the fact that this is [0, I] !!!
    blasfeo_dgese(NU, NX+NU, 0.0, &ws->dxkzu_dw0, 2*NX+NZ, 0);
    blasfeo_ddiare(NU, 1.0, &ws->dxkzu_dw0, 2*NX+NZ, NX);
}

static inline void sim_irk_build_dxkzu_dw0(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, irk_model *model, int ss, int ii)
{
    if (is_dirk_tableau(opts->collocation_type))
    {
        sim_irk_build_dxkzu_dw0_integral(dims, opts, in, ws, model, ss, ii);
    }
    else
    {
        sim_irk_build_dxkzu_dw0_implicit(dims, opts, in, ws, model, ss, ii);
    }
}

void sim_irk_propagate_hessian_stage(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, irk_model *model, int ss, int ii)
{
    int num_steps = opts->num_steps;
    double step = in->T / num_steps;

    // evaluate second order derivatives and update Hessian for iith stage
    sim_irk_build_dxkzu_dw0(dims, opts, in, ws, model, ss, ii);

    /* printf("dxkzu_dw0 = (IRK, ss = %d) \n", ss); */
    /* blasfeo_print_exp_dmat(2 * NX + NU + NZ, NX + NU, &ws->dxkzu_dw0, 0, 0); */
    // printf("xt = (IRK, ss = %d) \n", ss);
    // blasfeo_print_exp_dvec(NX, xt, 0);
    // printf("xdot, z in = (IRK, ss = %d) \n", ss);
    // blasfeo_print_exp_dvec(NX, &K_traj[ss], 0);
    // blasfeo_print_exp_dvec(NZ, &K_traj[ss], NX);
    // printf("lambda in = (IRK, ss = %d) \n", ss);
    // blasfeo_print_exp_dvec(NX + NZ, lambdaK, 0);
    // set up input for impl_ode_hess

    if (is_dirk_tableau(opts->collocation_type))
    {
        blasfeo_dveccp(NX, ws->K_traj+ss, ii * (NX+NZ), ws->xt, 0);
        // use z_i of K = (k_1,..., k_{NS},z_1,..., z_{NS})
        ws->impl_ode_z_in.xi = ii * (NX + NZ) + NX;
        // use z_i of K = (k_1,..., k_{NS},z_1,..., z_{NS})
        ws->impl_ode_hess_lambda_in.xi = ii * (NX + NZ);
    }
    else
    {
        ws->impl_ode_xdot_in.xi = ii * NX;
        // use k_i of K = (k_1,..., k_{ns},z_1,..., z_{ns})
        ws->impl_ode_z_in.xi    = NS * NX + ii * NZ;
        // use z_i of K = (k_1,..., k_{NS},z_1,..., z_{NS})
        ws->impl_ode_hess_lambda_in.xi = ii * (NX + NZ);
    }
    ws->t_current = in->t0 + ss * step + opts->c_vec[ii] * step;

    // eval hessian function at stage ii
    // printf("dxkzu_dw0 = (IRK, ss = %d) \n", ss);
    // blasfeo_print_exp_dmat(2 * NX + NU + NZ, NX + NU, dxkzu_dw0, 0, 0);
    acados_tic(&ws->timer_ad);

    model->impl_ode_hess->evaluate(model->impl_ode_hess, ws->impl_ode_hess_type_in,
                                   ws->impl_ode_hess_in, ws->impl_ode_hess_type_out, ws->impl_ode_hess_out);

    ws->timing_ad += acados_toc(&ws->timer_ad);

    /* printf("========================================================================\n"); */
    /* printf("hess_in[0] (x) =\n"); */
    /* blasfeo_print_exp_tran_dvec(NX, ws->impl_ode_x_in.x, ws->impl_ode_x_in.xi); */
    /* printf("hess_in[1] (xdot) =\n"); */
    /* blasfeo_print_exp_tran_dvec(NX, ws->impl_ode_xdot_in.x, ws->impl_ode_xdot_in.xi); */
    /* printf("hess_in[3] (z) =\n"); */
    /* blasfeo_print_exp_tran_dvec(NZ, ws->impl_ode_z_in.x, ws->impl_ode_z_in.xi); */
    /* printf("hess_in[4] (lambdaK) =\n"); */
    /* blasfeo_print_exp_tran_dvec(NX+NZ, ws->impl_ode_hess_lambda_in.x, ws->impl_ode_hess_lambda_in.xi); */
    /* printf("========================================================================\n"); */
    /* printf("ws->f_hess:\n"); */
    /* blasfeo_print_exp_dmat(2*NX+NZ+NU, 2*NX+NZ+NU, &ws->f_hess, 0, 0); */
    double hess_scale = (is_dirk_tableau(opts->collocation_type)) ? step : 1.0;
    // exploit that du_dw0 is [0, I]
    blasfeo_dgemm_nn(2*NX+NZ+NU, NX+NU, 2*NX+NZ, hess_scale, &ws->f_hess, 0, 0, &ws->dxkzu_dw0, 0, 0, 0.0, &ws->tmp_dxkzu_dw0, 0, 0, &ws->tmp_dxkzu_dw0, 0, 0);
    blasfeo_dgead(2*NX+NZ+NU, NU, hess_scale, &ws->f_hess, 0, 2*NX+NZ, &ws->tmp_dxkzu_dw0, 0, NX);
    blasfeo_dsyrk_ut(NX+NU, 2*NX+NZ, 1.0, &ws->dxkzu_dw0, 0, 0, &ws->tmp_dxkzu_dw0, 0, 0, 1.0, &ws->Hess, 0, 0, &ws->Hess, 0, 0);
    blasfeo_dgead(NU, NX+NU, 1.0, &ws->tmp_dxkzu_dw0, 2*NX+NZ, 0, &ws->Hess, NX, 0);
}

void sim_irk_propagate_hessian(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, irk_model *model, int ss)
{

    ws->impl_ode_hess_lambda_in.x = ws->lambdaK;

    // evaluate second order derivatives and update Hessian
    // - HESSIAN PROPAGATION
    for (int ii = 0; ii < NS; ii++)
    {
        sim_irk_propagate_hessian_stage(dims, opts, in, ws, model, ss, ii);
    }  // end for ii
}

static inline void sim_irk_build_lambdaK_integral(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, double step)
{
    // update adjoint sensitivities: lambdaK
    // set up right hand side in vector lambdaK
    blasfeo_dvecse(NK, 0.0, ws->lambdaK, 0);
    if (is_stiffly_accurate(opts->collocation_type, NS))
    {
        blasfeo_dveccpsc(NX, -1.0, ws->lambda, 0, ws->lambdaK, (NS-1) * (NX+NZ));
    }
    else
    {
        for (int jj = 0; jj < NS; jj++)
            blasfeo_dveccpsc(NX, -opts->b_vec[jj], ws->lambda, 0, ws->lambdaK, jj * (NX+NZ));
        // lambdaK_jj = -step b_jj * lambda_x
    }
}

static inline void sim_irk_build_lambdaK_implicit(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, double step)
{
    // update adjoint sensitivities: lambdaK
    // set up right hand side in vector lambdaK
    blasfeo_dvecse(NK, 0.0, ws->lambdaK, 0);
    for (int jj = 0; jj < NS; jj++)
        blasfeo_dveccpsc(NX, -step * opts->b_vec[jj], ws->lambda, 0, ws->lambdaK, jj * NX);
    // lambdaK_jj = -step b_jj * lambda_x

}

static inline void sim_irk_build_lambdaK(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, double step)
{
    if (is_dirk_tableau(opts->collocation_type))
    {
        sim_irk_build_lambdaK_integral(dims, opts, in, ws, step);
    }
    else
    {
        sim_irk_build_lambdaK_implicit(dims, opts, in, ws, step);
    }
}

static inline void sim_irk_update_lambda_integral(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, double step)
{
    double sum_b = 1.0;
    for (int jj = 0; jj < NS; jj++)
    {
        sum_b -= opts->b_vec[jj];
    }
    // update adjoint sensitivities lambda
    // lambda = 1-(sum b_i) * lambda + 1 * dG_dxu_ss' * lambdaK
    blasfeo_daxpy(NX, sum_b-1.0, ws->lambda, 0, ws->lambda, 0, ws->lambda, 0);
    blasfeo_dgemv_t(NK, NX + NU, 1.0, ws->dG_dxu_ss, 0, 0, ws->lambdaK, 0, 1.0, ws->lambda,
                    0, ws->lambda, 0);
}


static inline void sim_irk_update_lambda_implicit(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, double step)
{
    
    // update adjoint sensitivities lambda
    // lambda = 1 * lambda + 1 * dG_dxu_ss' * lambdaK
    blasfeo_dgemv_t(NK, NX + NU, 1.0, ws->dG_dxu_ss, 0, 0, ws->lambdaK, 0, 1.0, ws->lambda,
                    0, ws->lambda, 0);
}


static inline void sim_irk_update_lambda(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_irk_workspace *ws, double step)
{
    if (is_dirk_tableau(opts->collocation_type))
    {
        sim_irk_update_lambda_integral(dims, opts, in, ws, step);
    }
    else
    {
        sim_irk_update_lambda_implicit(dims, opts, in, ws, step);
    }
}


void sim_irk_backward_step(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_out *out, sim_irk_memory *mem, sim_irk_workspace *ws, irk_model *model, int ss)
{
    int num_steps = opts->num_steps;
    double step = in->T / num_steps;

    // Stagewise pointers
    if (opts->sens_hess){
        ws->dK_dxu_ss = ws->dK_dxu+ss;
        ws->dG_dK_ss = ws->dG_dK+ss;
        ws->dG_dxu_ss = ws->dG_dxu+ss;
        ws->ipiv_ss = ws->ipiv+(ss*NK);
        ws->single_lu_ss = ws->single_lu_traj+ss;
        ws->S_forw_ss = ws->S_forw+ss;
        // lambdaK_ss = &lambdaK[ss];
        // lambda_ss_old = &lambda[ss+1];
        // lambda_ss = &lambda[ss];  // use something like this if lambda should be stored
    }
    if (is_dirk_tableau(opts->collocation_type)) // integral type
    {
        ws->impl_ode_xdot_in.x = ws->zero;    // zero vector always
        ws->impl_ode_xdot_in.xi = 0;          // use K values of step ss
        ws->impl_ode_z_in.x = ws->K_traj+ss;  // use Z values of step
    }
    else // standard type
    {
        ws->impl_ode_xdot_in.x = ws->K_traj+ss; // use K values of step ss
        ws->impl_ode_z_in.x = ws->K_traj+ss;    // use Z values of step ss
    }
    /* evaluate impl_ode_jac_x_xdot_u_z -- build dG_dxu_ss, dG_dK_ss
       & factorize dG_dK_ss  */
    if ( !opts->sens_hess )
    {
        sim_irk_eval_G_and_factorize(dims, opts, in, ws, model, ss);
    }

    sim_irk_build_lambdaK(dims, opts, in, ws, step);

    // backsolve for adjoint sensitivities
    sim_irk_backsolve_jacG_T(dims, opts, ws);

    sim_irk_update_lambda(dims, opts, in, ws, step);

    // Symmetric Hessian Propagation
    if ( opts->sens_hess )
    {
        sim_irk_propagate_hessian(dims, opts, in, ws, model, ss);
    } // end if ( opts->sens_hess )
}

void sim_irk_backward_sweep(sim_irk_dims *dims, sim_opts *opts, sim_in *in, sim_out *out, sim_irk_memory *mem, sim_irk_workspace *ws, irk_model *model)
{
    for (int ss = opts->num_steps - 1; ss > -1; ss--)
    {
        sim_irk_backward_step(dims, opts, in, out, mem, ws, model, ss);
    }

    // Extract data
    blasfeo_unpack_dvec(NX + NU, ws->lambda, 0, out->S_adj, 1);
    if ( opts->sens_hess )
    {
        blasfeo_dtrtr_u(NU+NX, &ws->Hess, 0, 0, &ws->Hess, 0, 0);
        blasfeo_unpack_dmat(NX+NU, NX+NU, &ws->Hess, 0, 0, out->S_hess, NX + NU);
    }
}

int sim_irk(void *config_, sim_in *in, sim_out *out, void *opts_, void *mem_, void *work_)
{
    acados_timer timer;
    acados_tic(&timer);

    // Get variables from workspace, etc;
    // cast pointers
    sim_config *config = config_;
    sim_opts *opts = opts_;

    if ( NS != opts->tableau_size )
    {
        printf("Error in sim_irk: the Butcher tableau size does not match ns");
        exit(1);
    }
    void *dims_ = in->dims;

    sim_irk_dims *dims = (sim_irk_dims *) dims_;
    sim_irk_workspace *ws =
        (sim_irk_workspace *) sim_irk_workspace_cast(config, dims, opts, work_);

    ws->timing_ad = 0.0;
    ws->timing_la = 0.0;
    ws->T1 = 0.0;
    ws->T2 = 0.0;
    ws->T3 = 0.0;
    ws->n_factor = 0;
    ws->n_backsolve = 0;

    sim_irk_memory *mem = (sim_irk_memory *) mem_;

    irk_model *model = in->model;

    if (model->impl_ode_fun == 0)
    {
        printf("sim IRK: impl_ode_fun is not provided. Exiting.\n");
        exit(1);
    }

    /************************************************
     * Initialize
     *       - Setup external function interfaces
     *       - Initialize workspace & memory
     ************************************************/
    sim_irk_initialize(dims, opts, in, out, mem, ws, model);

    // TODO(dimitris, FreyJo): implement NF (number of forward sensis) properly, instead of nx+nu?

    /************************************************
     * Forward Sweep
     *       - (simulation & forward sensitivities)
     ************************************************/
    sim_irk_forward_sweep(dims, opts, in, out, mem, ws, model);

    /*****************************************************************************
     * Backward Sweep
     *       - (adjoint sensitivities & hessian propagation)
     *       - hessian via symmetric forward-backward sweep
     *                    (see Algorithm 2 from Quirynen2016)
     *       - Quirynen2016: Symmetric Hessian propagation for lifted collocation integrators in direct optimal control
     *******************************************************************************/
    if ( opts->sens_adj  || opts->sens_hess )
    {
        sim_irk_backward_sweep(dims, opts, in, out, mem, ws, model);
    }

    // algebraic variables output and corresponding sensitivity propagation
    // computed after backward sweep so exact_z_output's temporary impl_ode_* overrides do not clobber backward sweep inputs
    if ( NZ > 0 )
    {
        sim_irk_compute_z_and_algebraic_sens(dims, opts, in, out, mem, ws, model);
    }

    out->info->CPUtime = acados_toc(&timer);
    // note: this is the time for factorization and solving the linear systems
    out->info->LAtime += ws->timing_la;
    out->info->ADtime += ws->timing_ad;

    out->info->T1 = ws->T1;
    out->info->T2 = ws->T2;
    out->info->T3 = ws->T3;

    out->info->n_factor = ws->n_factor;
    out->info->n_backsolve = ws->n_backsolve;

    mem->time_sim = out->info->CPUtime;
    mem->time_ad = out->info->ADtime;
    mem->time_la = out->info->LAtime;

    mem->T1 = ws->T1;
    mem->T2 = ws->T2;
    mem->T3 = ws->T3;

    return ACADOS_SUCCESS;
}



void sim_irk_config_initialize_default(void *config_)
{
    sim_config *config = config_;

    config->evaluate = &sim_irk;
    config->precompute = &sim_irk_precompute;
    config->opts_calculate_size = &sim_opts_calculate_size;
    config->opts_assign = &sim_opts_assign;
    config->opts_initialize_default = &sim_irk_opts_initialize_default;
    config->opts_update = &sim_irk_opts_update;
    config->opts_set = &sim_irk_opts_set;
    config->opts_get = &sim_irk_opts_get;
    config->memory_calculate_size = &sim_irk_memory_calculate_size;
    config->memory_assign = &sim_irk_memory_assign;
    config->memory_set = &sim_irk_memory_set;
    config->memory_set_to_zero = &sim_irk_memory_set_to_zero;
    config->memory_get = &sim_irk_memory_get;
    config->workspace_calculate_size = &sim_irk_workspace_calculate_size;
    config->get_external_fun_workspace_requirement = &sim_irk_get_external_fun_workspace_requirement;
    config->set_external_fun_workspaces = &sim_irk_set_external_fun_workspaces;
    config->model_calculate_size = &sim_irk_model_calculate_size;
    config->model_assign = &sim_irk_model_assign;
    config->model_set = &sim_irk_model_set;
    config->dims_calculate_size = &sim_irk_dims_calculate_size;
    config->dims_assign = &sim_irk_dims_assign;
    config->dims_set = &sim_irk_dims_set;
    config->dims_get = &sim_irk_dims_get;
    return;
}

// #undef local macros
#undef NX
#undef NU
#undef NZ
#undef NP
#undef NF
#undef NS
#undef NK
