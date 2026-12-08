/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */


#include "acados/ocp_nlp/ocp_nlp_dynamics_mixed.h"
#include "acados/ocp_nlp/ocp_nlp_common.h"

#include <assert.h>
#include <stdlib.h>
#include <string.h>

// blasfeo
#include "blasfeo_d_aux.h"
#include "blasfeo_d_blas.h"
// acados
#include "acados/utils/mem.h"

/************************************************
 * mixed continuous-discrete dynamics of the form:
 * x = (y, z)
 * dot z = f(z, y_k, u_k) on [t_k, t_{k+1}]
 * y_{k+1} = g(z_k, y_k, u_k)
 * NOTE: discrete states are first such that ux = (u, y, z) as the integrator treats the first nu_cont components of (u,y) as controls
 ************************************************/

/************************************************
 * dims
 ************************************************/


static void ocp_nlp_dynamics_mixed_get_sens_dims(ocp_nlp_dynamics_mixed_dims *dims,
        int *nu_sens, int *nx_discr_sens)
{
    int nu_cont = dims->nu_cont;
    int nx_discr = dims->nx - dims->nx_cont;
    *nu_sens = nu_cont < dims->nu ? nu_cont : dims->nu;
    *nx_discr_sens = nu_cont > dims->nu ? nu_cont - dims->nu : 0;
    if (*nx_discr_sens > nx_discr)
        *nx_discr_sens = nx_discr;
}


acados_size_t ocp_nlp_dynamics_mixed_dims_calculate_size(void *config_)
{
    ocp_nlp_dynamics_config *dyn_config = (ocp_nlp_dynamics_config *) config_;
    sim_config *sim_sol_config = (sim_config *) dyn_config->sim_solver;
    acados_size_t size = 0;

    size += sizeof(ocp_nlp_dynamics_mixed_dims);

    size += sim_sol_config->dims_calculate_size();

    size += 2*8; // align

    return size;
}


void *ocp_nlp_dynamics_mixed_dims_assign(void *config_, void *raw_memory)
{
    ocp_nlp_dynamics_config *dyn_config = (ocp_nlp_dynamics_config *) config_;
    sim_config *sim_sol_config = (sim_config *) dyn_config->sim_solver;

    char *c_ptr = (char *) raw_memory;

    align_char_to(8, &c_ptr);
    ocp_nlp_dynamics_mixed_dims *dims = (ocp_nlp_dynamics_mixed_dims *) c_ptr;
    c_ptr += sizeof(ocp_nlp_dynamics_mixed_dims);

    align_char_to(8, &c_ptr);
    dims->sim = sim_sol_config->dims_assign(sim_sol_config, c_ptr);

    c_ptr += sim_sol_config->dims_calculate_size(sim_sol_config);

    assert((char *) raw_memory + ocp_nlp_dynamics_mixed_dims_calculate_size(config_) >= c_ptr);

    // set defaults, otherwise values might be not defined when setting nx, nx_cont, nx_discr
    dims->nx = 0;
    dims->nx_cont = 0;
    dims->nu_cont = -1;
    dims->nu = 0;

    return dims;
}


void ocp_nlp_dynamics_mixed_dims_set(void *config_, void *dims_, const char *field, int* value)
{
    ocp_nlp_dynamics_mixed_dims *dims = (ocp_nlp_dynamics_mixed_dims *) dims_;
    ocp_nlp_dynamics_config *dyn_config = (ocp_nlp_dynamics_config *) config_;
    sim_config *sim_config_ = (sim_config *) dyn_config->sim_solver;

    if (!strcmp(field, "nx"))
    {
        dims->nx = *value;
    }
    else if (!strcmp(field, "nx_cont"))
    {
        dims->nx_cont = *value;
        sim_config_->dims_set(sim_config_, dims->sim, "nx", value);
    }
    else if (!strcmp(field, "nx1"))
    {
        dims->nx1 = *value;
    }
    else if (!strcmp(field, "nz"))
    {
        dims->nz = *value;
        sim_config_->dims_set(sim_config_, dims->sim, "nz", value);
    }
    else if (!strcmp(field, "nu"))
    {
        dims->nu = *value;
    }
    else if (!strcmp(field, "nu_cont"))
    {
        dims->nu_cont = *value;
        sim_config_->dims_set(sim_config_, dims->sim, "nu", value);
    }
    else if (!strcmp(field, "nu1"))
    {
        dims->nu1 = *value;
    }
    else if (!strcmp(field, "np"))
    {
        dims->np = *value;
        sim_config_->dims_set(sim_config_, dims->sim, "np", value);
    }
    else
    {
        // set GNSF dims just within integrator module
        sim_config_->dims_set(sim_config_, dims->sim, field, value);
    }
}



void ocp_nlp_dynamics_mixed_dims_get(void *config_, void *dims_, const char *field, int* value)
{
    ocp_nlp_dynamics_mixed_dims *dims = (ocp_nlp_dynamics_mixed_dims *) dims_;
    if (!strcmp(field, "nx"))
    {
        *value = dims->nx;
    }
    else if (!strcmp(field, "nu"))
    {
        *value = dims->nu;
    }
    else if (!strcmp(field, "nx_cont"))
    {
        *value = dims->nx_cont;
    }
    else if (!strcmp(field, "nu_cont"))
    {
        *value = dims->nu_cont;
    }
    else if (!strcmp(field, "nx1"))
    {
        *value = dims->nx1;
    }
    else if (!strcmp(field, "nz"))
    {
        *value = dims->nz;
    }
    else if (!strcmp(field, "nu1"))
    {
        *value = dims->nu1;
    }
    else if (!strcmp(field, "np"))
    {
        *value = dims->np;
    }
    else
    {
        // get GNSF dims from integrator module
        ocp_nlp_dynamics_config *dyn_config = (ocp_nlp_dynamics_config *) config_;
        sim_config *sim_config_ = (sim_config *) dyn_config->sim_solver;
        sim_config_->dims_get(sim_config_, dims->sim, field, value);
    }
}



/************************************************
 * options
 ************************************************/

acados_size_t ocp_nlp_dynamics_mixed_opts_calculate_size(void *config_, void *dims_)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_dynamics_mixed_opts);

    size += config->sim_solver->opts_calculate_size(config->sim_solver, dims->sim);
    size += 8;

    return size;
}



void *ocp_nlp_dynamics_mixed_opts_assign(void *config_, void *dims_, void *raw_memory)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;

    char *c_ptr = (char *) raw_memory;

    ocp_nlp_dynamics_mixed_opts *opts = (ocp_nlp_dynamics_mixed_opts *) c_ptr;
    c_ptr += sizeof(ocp_nlp_dynamics_mixed_opts);

    align_char_to(8, &c_ptr);
    opts->sim_solver = config->sim_solver->opts_assign(config->sim_solver, dims->sim, c_ptr);
    c_ptr += config->sim_solver->opts_calculate_size(config->sim_solver, dims->sim);

    assert((char *) raw_memory + ocp_nlp_dynamics_mixed_opts_calculate_size(config, dims) >= c_ptr);

    return opts;
}



void ocp_nlp_dynamics_mixed_opts_initialize_default(void *config_, void *dims_, void *opts_)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;

    // own opts
    opts->compute_adj = 1;
    opts->compute_hess = 0;

    // sim opts
    config->sim_solver->opts_initialize_default(config->sim_solver, dims->sim, opts->sim_solver);

    // overwrite defaults
    bool sens_forw = true;
    bool sens_adj = false;
    bool sens_hess = false;

    config->sim_solver->opts_set(config->sim_solver, opts->sim_solver, "sens_forw", &sens_forw);
    config->sim_solver->opts_set(config->sim_solver, opts->sim_solver, "sens_adj", &sens_adj);
    config->sim_solver->opts_set(config->sim_solver, opts->sim_solver, "sens_hess", &sens_hess);

    return;
}



void ocp_nlp_dynamics_mixed_opts_update(void *config_, void *dims_, void *opts_)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;

    config->sim_solver->opts_update(config->sim_solver, dims->sim, opts->sim_solver);

    return;
}




void ocp_nlp_dynamics_mixed_opts_set(void *config_, void *opts_, const char *field, void* value)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;
    sim_config *sim_config_ = config->sim_solver;

    if (!strcmp(field, "compute_adj"))
    {
        int *int_ptr = value;
        opts->compute_adj = *int_ptr;
        bool tmp_bool = true;
        if (*int_ptr == 0)
        {
            tmp_bool = false;
        }
        config->sim_solver->opts_set(config->sim_solver, opts->sim_solver, "sens_adj", &tmp_bool);
    }
    else if (!strcmp(field, "compute_hess"))
    {
        int *int_ptr = value;
        opts->compute_hess = *int_ptr;
        bool tmp_bool = true;
        if (*int_ptr == 0)
        {
            tmp_bool = false;
        }
        config->sim_solver->opts_set(config->sim_solver, opts->sim_solver, "sens_hess", &tmp_bool);
    }
    else if(!strcmp(field, "with_solution_sens_wrt_params_forw"))
    {
        // Not implemented yet
        // int *int_ptr = value;
        // opts->with_solution_sens_wrt_params_forw = *int_ptr;
    }
    else if(!strcmp(field, "with_solution_sens_wrt_params_adj"))
    {
        // Not implemented yet
        // int *int_ptr = value;
        // opts->with_solution_sens_wrt_params_adj = *int_ptr;
    }
    else
    {
        sim_config_->opts_set(sim_config_, opts->sim_solver, field, value);
    }

    return;

}


void ocp_nlp_dynamics_mixed_opts_get(void *config_, void *opts_, const char *field, void* value)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;
    sim_config *sim_config_ = config->sim_solver;

    if (!strcmp(field, "compute_adj"))
    {
        int *int_ptr = value;
        *int_ptr = opts->compute_adj;
    }
    else if (!strcmp(field, "compute_hess"))
    {
        int *int_ptr = value;
        *int_ptr = opts->compute_hess;
    }
    else
    {
        sim_config_->opts_get(sim_config_, opts->sim_solver, field, value);
    }
}


/************************************************
 * memory
 ************************************************/

acados_size_t ocp_nlp_dynamics_mixed_memory_calculate_size(void *config_, void *dims_, void *opts_)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;

    int nx = dims->nx;
    int nu = dims->nu;
    int nx1 = dims->nx1;

    assert(dims->nu_cont >= nu);
    assert(dims->nu_cont <= nu + nx - dims->nx_cont);

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_dynamics_mixed_memory);

    size += 1 * blasfeo_memsize_dvec(nu + nx + nx1);  // adj
    size += 1 * blasfeo_memsize_dvec(nx1);            // fun

    size += config->sim_solver->memory_calculate_size(config->sim_solver, dims->sim, opts->sim_solver);

    size += 64;  // blasfeo_mem align

    make_int_multiple_of(8, &size);

    return size;
}



void *ocp_nlp_dynamics_mixed_memory_assign(void *config_, void *dims_, void *opts_, void *raw_memory)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;

    char *c_ptr = (char *) raw_memory;

    int nx = dims->nx;
    int nu = dims->nu;
    int nx1 = dims->nx1;

    // struct
    ocp_nlp_dynamics_mixed_memory *memory = (ocp_nlp_dynamics_mixed_memory *) c_ptr;
    c_ptr += sizeof(ocp_nlp_dynamics_mixed_memory);

    // sim_solver
    memory->sim_solver = config->sim_solver->memory_assign(config->sim_solver, dims->sim, opts->sim_solver, c_ptr);
    c_ptr += config->sim_solver->memory_calculate_size(config->sim_solver, dims->sim, opts->sim_solver);

    // blasfeo_mem align
    align_char_to(64, &c_ptr);

    // adj
    assign_and_advance_blasfeo_dvec_mem(nu + nx + nx1, &memory->adj, &c_ptr);

    // fun
    assign_and_advance_blasfeo_dvec_mem(nx1, &memory->fun, &c_ptr);

    assert((char *) raw_memory + ocp_nlp_dynamics_mixed_memory_calculate_size(config_, dims, opts_) >= c_ptr);

    return memory;
}



struct blasfeo_dvec *ocp_nlp_dynamics_mixed_memory_get_fun_ptr(void *memory_)
{
    ocp_nlp_dynamics_mixed_memory *memory = memory_;

    return &memory->fun;
}



struct blasfeo_dvec *ocp_nlp_dynamics_mixed_memory_get_adj_ptr(void *memory_)
{
    ocp_nlp_dynamics_mixed_memory *memory = memory_;

    return &memory->adj;
}



void ocp_nlp_dynamics_mixed_memory_set(void *config_, void *dims_, void *mem_, const char *field, void* value)
{
    ocp_nlp_dynamics_mixed_memory *mem = mem_;

    if (!strcmp(field, "ux_ptr"))
    {
        mem->ux = value;
    }
    else if (!strcmp(field, "ux1_ptr"))
    {
        mem->ux1 = value;
    }
    else if (!strcmp(field, "pi_ptr"))
    {
        mem->pi = value;
    }
    else if (!strcmp(field, "BAbt_ptr"))
    {
        mem->BAbt = value;
    }
    else if (!strcmp(field, "RSQrq_ptr"))
    {
        mem->RSQrq = value;
    }
    else if (!strcmp(field, "dzduxt_ptr"))
    {
        mem->dzduxt = value;
    }
    else if (!strcmp(field, "sim_guess"))
    {
        mem->sim_guess = value;
    }
    else if (!strcmp(field, "set_sim_guess"))
    {
        mem->set_sim_guess = value;
    }
    else if (!strcmp(field, "z_alg_ptr"))
    {
        mem->z_alg = value;
    }
    else if (!strcmp(field, "dyn_jac_p_global_ptr") || !strcmp(field, "jac_lag_stat_p_global_ptr") ||
             !strcmp(field, "adj_lag_p_global_ptr") || !strcmp(field, "seed_ux_ptr") || !strcmp(field, "seed_pi_ptr"))
    {
        return;
    }
    // NOT IMPLEMENTED
    // else if (!strcmp(field, "cost_capsule_ptr"))
    // {
    //     sim->memory_set(sim, dims->sim, mem->sim_solver, field, value);
    //     mem->cost_capsule = value;
    // }
    else
    {
        printf("\nerror: ocp_nlp_dynamics_mixed_memory_set: field %s not available\n", field);
        exit(1);
    }
}


void ocp_nlp_dynamics_mixed_memory_get(void *config_, void *dims_, void *mem_, const char *field, void* value)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;
    ocp_nlp_dynamics_mixed_memory *mem = mem_;

    sim_config *sim = config->sim_solver;

    if (!strcmp(field, "time_sim") || !strcmp(field, "time_sim_ad") || !strcmp(field, "time_sim_la"))
    {
        sim->memory_get(sim, dims->sim, mem->sim_solver, field, value);
    }
    else
    {
        printf("\nerror: ocp_nlp_dynamics_mixed_memory_get: field %s not available\n", field);
        exit(1);
    }

}


/************************************************
 * workspace
 ************************************************/

acados_size_t ocp_nlp_dynamics_mixed_workspace_calculate_size(void *config_, void *dims_, void *opts_)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;

    int nx = dims->nx;
    int nu = dims->nu;

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_dynamics_mixed_workspace);

    size += sim_in_calculate_size(config->sim_solver, dims->sim);
    size += sim_out_calculate_size(config->sim_solver, dims->sim);
    size += config->sim_solver->workspace_calculate_size(config->sim_solver, dims->sim, opts->sim_solver);

    size += 1 * blasfeo_memsize_dmat(nu+nx, nu+nx);   // hess
    size += 1 * blasfeo_memsize_dmat(nu+nx, nu+nx);   // continuous hess

    size += 1*64;  // blasfeo_mem align
    make_int_multiple_of(8, &size);

    return size;
}



static void ocp_nlp_dynamics_mixed_cast_workspace(void *config_, void *dims_, void *opts_,
                                                 void *work_, void *mem_)
{
    ocp_nlp_dynamics_mixed_memory *mem = mem_;
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;
    ocp_nlp_dynamics_mixed_workspace *work = work_;

    char *c_ptr = (char *) work_;
    c_ptr += sizeof(ocp_nlp_dynamics_mixed_workspace);

    int nx = dims->nx;
    int nu = dims->nu;

    // sim in
    sim_in_assign_and_advance(config->sim_solver, dims->sim, &work->sim_in, &c_ptr);

    // sim out
    work->sim_out = sim_out_assign(config->sim_solver, dims->sim, c_ptr);
    c_ptr += sim_out_calculate_size(config->sim_solver, dims->sim);
    // workspace
    work->sim_solver = c_ptr;
    c_ptr += mem->sim_workspace_size;

    // blasfeo_mem align
    align_char_to(64, &c_ptr);

    // hess
    assign_and_advance_blasfeo_dmat_mem(nu+nx, nu+nx, &work->hess, &c_ptr);
    assign_and_advance_blasfeo_dmat_mem(nu+nx, nu+nx, &work->hess_cont, &c_ptr);

    assert((char *) work + mem->workspace_size >= c_ptr);

    return;
}



/************************************************
 * model
 ************************************************/

acados_size_t ocp_nlp_dynamics_mixed_model_calculate_size(void *config_, void *dims_)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;

    acados_size_t size = 0;

    size += sizeof(ocp_nlp_dynamics_mixed_model);

    size += config->sim_solver->model_calculate_size(config->sim_solver, dims->sim);
    size += 1*8;
    make_int_multiple_of(8, &size);

    return size;
}



void *ocp_nlp_dynamics_mixed_model_assign(void *config_, void *dims_, void *raw_memory)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;

    char *c_ptr = (char *) raw_memory;

    // struct
    ocp_nlp_dynamics_mixed_model *model = (ocp_nlp_dynamics_mixed_model *) c_ptr;
    c_ptr += sizeof(ocp_nlp_dynamics_mixed_model);
    align_char_to(8, &c_ptr);

    model->sim_model = config->sim_solver->model_assign(config->sim_solver, dims->sim, c_ptr);
    c_ptr += config->sim_solver->model_calculate_size(config->sim_solver, dims->sim);

    assert((char *) raw_memory + ocp_nlp_dynamics_mixed_model_calculate_size(config, dims) >= c_ptr);

    return model;
}



void ocp_nlp_dynamics_mixed_model_set(void *config_, void *dims_, void *model_, const char *field, void *value)
{
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_model *model = model_;

    sim_config *sim_config = config->sim_solver;

    if (!strcmp(field, "T"))
    {
        double *T = (double *) value;
        model->T = *T;
    }
    else if (!strcmp(field, "disc_dyn_fun"))
    {
        model->disc_dyn_fun = (external_function_generic *) value;
    }
    else if (!strcmp(field, "disc_dyn_fun_jac"))
    {
        model->disc_dyn_fun_jac = (external_function_generic *) value;
    }
    else if (!strcmp(field, "disc_dyn_fun_jac_hess"))
    {
        model->disc_dyn_fun_jac_hess = (external_function_generic *) value;
    }
    else
    {
        int status = sim_config->model_set(model->sim_model, field, value);
        if (status!=0)
        {
            printf("\nerror: field %s not available in module ocp_nlp_dynamics_mixed_model_set\n", field);
            exit(1);
        }
    }

    return;
}



/************************************************
 * functions
 ************************************************/

static void ocp_nlp_dynamics_mixed_prepare_sim_input(ocp_nlp_dynamics_config *config,
        ocp_nlp_dynamics_mixed_dims *dims, ocp_nlp_dynamics_mixed_model *model,
        ocp_nlp_dynamics_mixed_memory *mem, ocp_nlp_dynamics_mixed_workspace *work)
{
    if (dims->nx_cont == 0)
        return;

    int nx_discr = dims->nx - dims->nx_cont;
    work->sim_in->model = model->sim_model;
    work->sim_in->T = model->T;
    blasfeo_unpack_dvec(dims->nu_cont, mem->ux, 0, work->sim_in->u, 1);
    blasfeo_unpack_dvec(dims->nx_cont, mem->ux, dims->nu + nx_discr, work->sim_in->x, 1);

    if (mem->set_sim_guess != NULL && mem->set_sim_guess[0])
    {
        config->sim_solver->memory_set(config->sim_solver, work->sim_in->dims, mem->sim_solver,
                "guesses_blasfeo", mem->sim_guess);
        mem->set_sim_guess[0] = false;
    }
}


static void ocp_nlp_dynamics_mixed_evaluate_discrete(ocp_nlp_dynamics_mixed_dims *dims,
        ocp_nlp_dynamics_mixed_model *model, ocp_nlp_dynamics_mixed_memory *mem,
        ocp_nlp_dynamics_mixed_workspace *work, int compute_jac, int compute_hess)
{
    if (dims->nx - dims->nx_cont == 0)
        return;

    ext_fun_arg_t ext_fun_type_in[3];
    void *ext_fun_in[3];
    ext_fun_arg_t ext_fun_type_out[3];
    void *ext_fun_out[3];

    struct blasfeo_dvec_args x_in;
    x_in.x = mem->ux;
    x_in.xi = dims->nu;
    struct blasfeo_dvec_args u_in;
    u_in.x = mem->ux;
    u_in.xi = 0;
    struct blasfeo_dvec_args fun_out;
    fun_out.x = &mem->fun;
    fun_out.xi = 0;

    ext_fun_type_in[0] = BLASFEO_DVEC_ARGS;
    ext_fun_in[0] = &x_in;
    ext_fun_type_in[1] = BLASFEO_DVEC_ARGS;
    ext_fun_in[1] = &u_in;
    ext_fun_type_out[0] = BLASFEO_DVEC_ARGS;
    ext_fun_out[0] = &fun_out;

    if (compute_hess)
    {
        struct blasfeo_dvec_args pi_in;
        pi_in.x = mem->pi;
        pi_in.xi = 0;
        struct blasfeo_dmat_args jac_out;
        jac_out.A = mem->BAbt;
        jac_out.ai = 0;
        jac_out.aj = 0;
        struct blasfeo_dmat_args hess_out;
        hess_out.A = &work->hess;
        hess_out.ai = 0;
        hess_out.aj = 0;

        ext_fun_type_in[2] = BLASFEO_DVEC_ARGS;
        ext_fun_in[2] = &pi_in;
        ext_fun_type_out[1] = BLASFEO_DMAT_ARGS;
        ext_fun_out[1] = &jac_out;
        ext_fun_type_out[2] = BLASFEO_DMAT_ARGS;
        ext_fun_out[2] = &hess_out;
        model->disc_dyn_fun_jac_hess->evaluate(model->disc_dyn_fun_jac_hess,
                ext_fun_type_in, ext_fun_in, ext_fun_type_out, ext_fun_out);
    }
    else if (compute_jac)
    {
        struct blasfeo_dmat_args jac_out;
        jac_out.A = mem->BAbt;
        jac_out.ai = 0;
        jac_out.aj = 0;
        ext_fun_type_out[1] = BLASFEO_DMAT_ARGS;
        ext_fun_out[1] = &jac_out;
        model->disc_dyn_fun_jac->evaluate(model->disc_dyn_fun_jac, ext_fun_type_in,
                ext_fun_in, ext_fun_type_out, ext_fun_out);
    }
    else
    {
        model->disc_dyn_fun->evaluate(model->disc_dyn_fun, ext_fun_type_in,
                ext_fun_in, ext_fun_type_out, ext_fun_out);
    }
}


static void ocp_nlp_dynamics_mixed_evaluate_sim(ocp_nlp_dynamics_config *config,
        ocp_nlp_dynamics_mixed_dims *dims, ocp_nlp_dynamics_mixed_opts *opts,
        ocp_nlp_dynamics_mixed_memory *mem, ocp_nlp_dynamics_mixed_workspace *work,
        int compute_forw, int compute_hess, int disable_sensitivities)
{
    if (dims->nx_cont == 0)
        return;

    int nvar_sim = dims->nu_cont + dims->nx_cont;
    if (compute_forw)
    {
        for (int jj = 0; jj < dims->nx_cont * nvar_sim; jj++)
            work->sim_in->S_forw[jj] = 0.0;
        for (int jj = 0; jj < dims->nx_cont; jj++)
            work->sim_in->S_forw[jj * (dims->nx_cont + 1)] = 1.0;
        work->sim_in->identity_seed = true;
    }

    if (compute_hess)
    {
        for (int jj = 0; jj < nvar_sim; jj++)
            work->sim_in->S_adj[jj] = 0.0;
        blasfeo_unpack_dvec(dims->nx_cont, mem->pi,
                dims->nx - dims->nx_cont, work->sim_in->S_adj, 1);
    }

    bool sens_forw_bkp = false;
    bool sens_adj_bkp = false;
    bool sens_hess_bkp = false;
    if (disable_sensitivities)
    {
        config->sim_solver->opts_get(config->sim_solver, opts->sim_solver, "sens_forw", &sens_forw_bkp);
        config->sim_solver->opts_get(config->sim_solver, opts->sim_solver, "sens_adj", &sens_adj_bkp);
        config->sim_solver->opts_get(config->sim_solver, opts->sim_solver, "sens_hess", &sens_hess_bkp);
        bool sens_all = false;
        config->sim_solver->opts_set(config->sim_solver, opts->sim_solver, "sens_forw", &sens_all);
        config->sim_solver->opts_set(config->sim_solver, opts->sim_solver, "sens_adj", &sens_all);
        config->sim_solver->opts_set(config->sim_solver, opts->sim_solver, "sens_hess", &sens_all);
    }

    config->sim_solver->evaluate(config->sim_solver, work->sim_in, work->sim_out,
            opts->sim_solver, mem->sim_solver, work->sim_solver);

    if (disable_sensitivities)
    {
        config->sim_solver->opts_set(config->sim_solver, opts->sim_solver, "sens_forw", &sens_forw_bkp);
        config->sim_solver->opts_set(config->sim_solver, opts->sim_solver, "sens_adj", &sens_adj_bkp);
        config->sim_solver->opts_set(config->sim_solver, opts->sim_solver, "sens_hess", &sens_hess_bkp);
    }
}


static void ocp_nlp_dynamics_mixed_store_sim_jac(ocp_nlp_dynamics_mixed_dims *dims,
        ocp_nlp_dynamics_mixed_memory *mem, ocp_nlp_dynamics_mixed_workspace *work)
{
    if (dims->nx_cont == 0)
        return;

    int nx_discr = dims->nx - dims->nx_cont;
    int nu_sens;
    int nx_discr_sens;
    ocp_nlp_dynamics_mixed_get_sens_dims(dims, &nu_sens, &nx_discr_sens);

    blasfeo_pack_tran_dmat(dims->nx_cont, dims->nx_cont, work->sim_out->S_forw,
            dims->nx_cont, mem->BAbt, dims->nu + nx_discr, nx_discr);

    blasfeo_dgese(dims->nu, dims->nx_cont, 0.0, mem->BAbt, 0, nx_discr);
    blasfeo_pack_tran_dmat(dims->nx_cont, nu_sens,
            work->sim_out->S_forw + dims->nx_cont * dims->nx_cont,
            dims->nx_cont, mem->BAbt, 0, nx_discr);

    blasfeo_dgese(nx_discr, dims->nx_cont, 0.0, mem->BAbt, dims->nu, nx_discr);
    blasfeo_pack_tran_dmat(dims->nx_cont, nx_discr_sens,
            work->sim_out->S_forw + dims->nx_cont * (dims->nx_cont + nu_sens),
            dims->nx_cont, mem->BAbt, dims->nu, nx_discr);
}


static void ocp_nlp_dynamics_mixed_store_sim_hess(ocp_nlp_dynamics_mixed_dims *dims,
        ocp_nlp_dynamics_mixed_workspace *work)
{
    if (dims->nx_cont == 0)
        return;

    int nx_discr = dims->nx - dims->nx_cont;
    int nx_cont = dims->nx_cont;
    int nx = dims->nx;
    int nu = dims->nu;
    int nu_sens;
    int nx_discr_sens;
    ocp_nlp_dynamics_mixed_get_sens_dims(dims, &nu_sens, &nx_discr_sens);
    int nvar_sim = nx_cont + dims->nu_cont;
    int nvar = nx + nu;
    double *S_hess = work->sim_out->S_hess;

    blasfeo_dgese(nvar, nvar, 0.0, &work->hess_cont, 0, 0);

    blasfeo_pack_dmat(nu_sens, nu_sens, S_hess + nx_cont * nvar_sim + nx_cont,
            nvar_sim, &work->hess_cont, 0, 0);
    blasfeo_pack_dmat(nx_discr_sens, nu_sens,
            S_hess + nx_cont * nvar_sim + nx_cont + nu_sens,
            nvar_sim, &work->hess_cont, nu, 0);
    blasfeo_pack_dmat(nx_cont, nu_sens, S_hess + nx_cont * nvar_sim,
            nvar_sim, &work->hess_cont, nu + nx_discr, 0);
    blasfeo_pack_dmat(nx_discr_sens, nx_discr_sens,
            S_hess + (nx_cont + nu_sens) * nvar_sim + nx_cont + nu_sens,
            nvar_sim, &work->hess_cont, nu, nu);
    blasfeo_pack_dmat(nx_cont, nx_discr_sens,
            S_hess + (nx_cont + nu_sens) * nvar_sim,
            nvar_sim, &work->hess_cont, nu + nx_discr, nu);
    blasfeo_pack_dmat(nx_cont, nx_cont, S_hess, nvar_sim,
            &work->hess_cont, nu + nx_discr, nu + nx_discr);

    blasfeo_dgead(nvar, nvar, 1.0, &work->hess_cont, 0, 0, &work->hess, 0, 0);
}


static void ocp_nlp_dynamics_mixed_store_sim_algebraic_sens(ocp_nlp_dynamics_mixed_dims *dims,
        ocp_nlp_dynamics_mixed_memory *mem, ocp_nlp_dynamics_mixed_workspace *work)
{
    if (dims->nz == 0 || dims->nx_cont == 0)
        return;

    int nx_discr = dims->nx - dims->nx_cont;
    int nu_sens;
    int nx_discr_sens;
    ocp_nlp_dynamics_mixed_get_sens_dims(dims, &nu_sens, &nx_discr_sens);

    blasfeo_dgese(dims->nu + dims->nx, dims->nz, 0.0, mem->dzduxt, 0, 0);
    blasfeo_pack_tran_dmat(dims->nz, dims->nx_cont, work->sim_out->S_algebraic,
            dims->nz, mem->dzduxt, dims->nu + nx_discr, 0);

    blasfeo_pack_tran_dmat(dims->nz, nu_sens,
            work->sim_out->S_algebraic + dims->nx_cont * dims->nz,
            dims->nz, mem->dzduxt, 0, 0);

    blasfeo_pack_tran_dmat(dims->nz, nx_discr_sens,
            work->sim_out->S_algebraic + (dims->nx_cont + nu_sens) * dims->nz,
            dims->nz, mem->dzduxt, dims->nu, 0);
}


static void ocp_nlp_dynamics_mixed_store_fun_residual(ocp_nlp_dynamics_mixed_dims *dims,
        ocp_nlp_dynamics_mixed_memory *mem, ocp_nlp_dynamics_mixed_workspace *work)
{
    int nx_discr = dims->nx - dims->nx_cont;
    if (dims->nx_cont > 0)
        blasfeo_pack_dvec(dims->nx_cont, work->sim_out->xn, 1, &mem->fun, nx_discr);
    blasfeo_daxpy(dims->nx1, -1.0, mem->ux1, dims->nu1, &mem->fun, 0, &mem->fun, 0);
}


void ocp_nlp_dynamics_mixed_initialize(void *config_, void *dims_, void *model_, void *opts_, void *mem_, void *work_)
{
    return;
}



void ocp_nlp_dynamics_mixed_update_qp_matrices(void *config_, void *dims_, void *model_, void *opts_, void *mem_, void *work_)
{
    ocp_nlp_dynamics_mixed_cast_workspace(config_, dims_, opts_, work_, mem_);

    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;
    ocp_nlp_dynamics_mixed_workspace *work = work_;
    ocp_nlp_dynamics_mixed_memory *mem = mem_;
    ocp_nlp_dynamics_mixed_model *model = model_;
    int nvar = dims->nu + dims->nx;

    ocp_nlp_dynamics_mixed_prepare_sim_input(config, dims, model, mem, work);
    if (opts->compute_hess)
        blasfeo_dgese(nvar, nvar, 0.0, &work->hess, 0, 0);
    ocp_nlp_dynamics_mixed_evaluate_discrete(dims, model, mem, work, 1, opts->compute_hess);
    ocp_nlp_dynamics_mixed_evaluate_sim(config, dims, opts, mem, work, 1,
            opts->compute_hess, 0);
    ocp_nlp_dynamics_mixed_store_sim_jac(dims, mem, work);
    ocp_nlp_dynamics_mixed_store_fun_residual(dims, mem, work);
    if (dims->nx_cont > 0)
    {
        ocp_nlp_dynamics_mixed_store_sim_algebraic_sens(dims, mem, work);
        if (dims->nz > 0)
            blasfeo_pack_dvec(dims->nz, work->sim_out->zn, 1, mem->z_alg, 0);
    }

    // adjoint
    if (opts->compute_adj)
    {
        blasfeo_dgemv_n(nvar, dims->nx1, -1.0, mem->BAbt, 0, 0,
                mem->pi, 0, 0.0, &mem->adj, 0, &mem->adj, 0);
        blasfeo_dveccp(dims->nx1, mem->pi, 0, &mem->adj, nvar);
    }

    /* Hessian */
    if (opts->compute_hess)
    {
        ocp_nlp_dynamics_mixed_store_sim_hess(dims, work);
        blasfeo_dtrcp_l(nvar, &work->hess, 0, 0, mem->RSQrq, 0, 0);
    }

    // NOT IMPLEMENTED
    // int cost_computation;
    // sim_opts_get(config->sim_solver, opts->sim_solver, "cost_computation", &cost_computation);
    // if (cost_computation > 0)
    // {
    //     // NOTE: add cost hessian here. fun and gradient need slack component added in cost module
    //     struct blasfeo_dmat *cost_hess;
    //     config->sim_solver->memory_get(config->sim_solver, work->sim_in->dims,
    //                         mem->sim_solver, "cost_hess", &cost_hess);
    //     // printf("dynamics: RSQrq before cost contribution\n");
    //     // blasfeo_print_exp_dmat(nx+nu, nx+nu, mem->RSQrq, 0, 0);

    //     ocp_nlp_cost_capsule *cost_capsule = mem->cost_capsule;
    //     ocp_nlp_cost_config *cost_config = cost_capsule->config;
    //     double cost_scaling;
    //     cost_config->model_get(cost_capsule->config, cost_capsule->dims, cost_capsule->model, "scaling", &cost_scaling);
    //     int add_cost_hess_contribution;
    //     cost_config->opts_get(cost_config, cost_capsule->opts, "add_hess_contribution", &add_cost_hess_contribution);
    //     if (add_cost_hess_contribution)
    //     {
    //         // Add hessian contribution
    //         blasfeo_dgead(nvar, nvar, cost_scaling, cost_hess, 0, 0, mem->RSQrq, 0, 0);
    //     }
    //     else
    //     {
    //         blasfeo_dgecpsc(nvar, nvar, cost_scaling, cost_hess, 0, 0, mem->RSQrq, 0, 0);
    //     }

    //     // printf("dynamics: cost contribution\n");
    //     // blasfeo_print_exp_dmat(nx+nu, nx+nu, cost_hess, 0, 0);
    //     // printf("dynamics: RSQrq after cost contribution\n");
    //     // blasfeo_print_exp_dmat(nx+nu, nx+nu, mem->RSQrq, 0, 0);
    // }


    return;
}



void ocp_nlp_dynamics_mixed_compute_fun(void *config_, void *dims_, void *model_, void *opts_, void *mem_, void *work_)
{
    ocp_nlp_dynamics_mixed_cast_workspace(config_, dims_, opts_, work_, mem_);

    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;
    ocp_nlp_dynamics_mixed_workspace *work = work_;
    ocp_nlp_dynamics_mixed_memory *mem = mem_;
    ocp_nlp_dynamics_mixed_model *model = model_;
    ocp_nlp_dynamics_mixed_prepare_sim_input(config, dims, model, mem, work);
    ocp_nlp_dynamics_mixed_evaluate_discrete(dims, model, mem, work, 0, 0);
    ocp_nlp_dynamics_mixed_evaluate_sim(config, dims, opts, mem, work, 0, 0, 1);
    ocp_nlp_dynamics_mixed_store_fun_residual(dims, mem, work);

    return;
}




void ocp_nlp_dynamics_mixed_compute_fun_and_adj(void *config_, void *dims_, void *model_, void *opts_, void *mem_, void *work_)
{
    ocp_nlp_dynamics_mixed_cast_workspace(config_, dims_, opts_, work_, mem_);

    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;
    ocp_nlp_dynamics_mixed_workspace *work = work_;
    ocp_nlp_dynamics_mixed_memory *mem = mem_;
    ocp_nlp_dynamics_mixed_model *model = model_;

    ocp_nlp_dynamics_mixed_prepare_sim_input(config, dims, model, mem, work);
    ocp_nlp_dynamics_mixed_evaluate_discrete(dims, model, mem, work, 1, 0);
    ocp_nlp_dynamics_mixed_evaluate_sim(config, dims, opts, mem, work, 1, 0, 0);
    ocp_nlp_dynamics_mixed_store_sim_jac(dims, mem, work);
    ocp_nlp_dynamics_mixed_store_fun_residual(dims, mem, work);

    if (opts->compute_adj)
    {
        int nvar = dims->nu + dims->nx;
        blasfeo_dgemv_n(nvar, dims->nx1, -1.0, mem->BAbt, 0, 0,
                mem->pi, 0, 0.0, &mem->adj, 0, &mem->adj, 0);
        blasfeo_dveccp(dims->nx1, mem->pi, 0, &mem->adj, nvar);
    }

    return;
}



int ocp_nlp_dynamics_mixed_precompute(void *config_, void *dims_, void *model_, void *opts_,
                                        void *mem_, void *work_)
{
    ocp_nlp_dynamics_mixed_memory *mem = mem_;
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_model *model = model_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;

    mem->workspace_size = ocp_nlp_dynamics_mixed_workspace_calculate_size(config, dims_, opts_);
    mem->sim_workspace_size = config->sim_solver->workspace_calculate_size(config->sim_solver, dims->sim, opts->sim_solver);

    ocp_nlp_dynamics_mixed_cast_workspace(config_, dims_, opts_, work_, mem_);
    if (dims->nx_cont == 0)
        return ACADOS_SUCCESS;

    ocp_nlp_dynamics_mixed_workspace *work = work_;
    work->sim_in->model = model->sim_model;
    work->sim_in->T = model->T;

    // call integrator
    int status = config->sim_solver->precompute(config->sim_solver, work->sim_in, work->sim_out,
                                   opts->sim_solver, mem->sim_solver, work->sim_solver);

    config->sim_solver->memory_set_to_zero(config->sim_solver, work->sim_in->dims, opts->sim_solver, mem->sim_solver);

    return status;
}

void ocp_nlp_dynamics_mixed_compute_adj_sol_sens_pdiff(void* config_, void *dims_, void *model_, void *opts_, void *mem_, void *work_)
{
    printf("\nerror: ocp_nlp_dynamics_mixed_compute_adj_sol_sens_pdiff not implemented yet\n");
    exit(1);
}

void ocp_nlp_dynamics_mixed_compute_jac_hess_p(void *config_, void *dims, void *model_, void *opts, void *mem, void *work_)
{
    printf("\nerror: ocp_nlp_dynamics_compute_jac_hess_p not implemented yet\n");
    exit(1);
}

void ocp_nlp_dynamics_mixed_compute_adj_p(void* config_, void *dims_, void *model_, void *opts_, void *mem_, struct blasfeo_dvec *out)
{
    printf("\nerror: ocp_nlp_dynamics_mixed_compute_adj_p not implemented\n");
    exit(1);
}

void ocp_nlp_dynamics_mixed_reset(void *config_, void *dims_, void *model_, void *opts_, void *mem_, void *work_)
{
    ocp_nlp_dynamics_mixed_dims *dims = dims_;
    if (dims->nx_cont == 0)
        return;

    ocp_nlp_dynamics_mixed_cast_workspace(config_, dims_, opts_, work_, mem_);

    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;
    ocp_nlp_dynamics_mixed_memory *mem = mem_;
    ocp_nlp_dynamics_mixed_workspace *work = work_;

    // reset integrator memory
    config->sim_solver->memory_set_to_zero(config->sim_solver, work->sim_in->dims, opts->sim_solver, mem->sim_solver);
}


size_t ocp_nlp_dynamics_mixed_get_external_fun_workspace_requirement(void *config_, void *dims_, void *opts_, void *model_)
{
    ocp_nlp_dynamics_mixed_model *model = model_;
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;

    size_t size = 0;
    size_t tmp_size;

    if (dims->nx_cont > 0)
        size = config->sim_solver->get_external_fun_workspace_requirement(
                config->sim_solver, dims->sim, opts->sim_solver, model->sim_model);

    tmp_size = external_function_get_workspace_requirement_if_defined(model->disc_dyn_fun);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->disc_dyn_fun_jac);
    size = size > tmp_size ? size : tmp_size;
    tmp_size = external_function_get_workspace_requirement_if_defined(model->disc_dyn_fun_jac_hess);
    size = size > tmp_size ? size : tmp_size;

    return size;
}


void ocp_nlp_dynamics_mixed_set_external_fun_workspaces(void *config_, void *dims_, void *opts_, void *model_, void *workspace_)
{
    ocp_nlp_dynamics_mixed_model *model = model_;
    ocp_nlp_dynamics_config *config = config_;
    ocp_nlp_dynamics_mixed_opts *opts = opts_;
    ocp_nlp_dynamics_mixed_dims *dims = dims_;

    if (dims->nx_cont > 0)
        config->sim_solver->set_external_fun_workspaces(config->sim_solver, dims->sim,
                opts->sim_solver, model->sim_model, workspace_);

    external_function_set_fun_workspace_if_defined(model->disc_dyn_fun, workspace_);
    external_function_set_fun_workspace_if_defined(model->disc_dyn_fun_jac, workspace_);
    external_function_set_fun_workspace_if_defined(model->disc_dyn_fun_jac_hess, workspace_);
}


void ocp_nlp_dynamics_mixed_config_initialize_default(void *config_, int stage)
{
    ocp_nlp_dynamics_config *config = config_;

    config->dims_calculate_size = &ocp_nlp_dynamics_mixed_dims_calculate_size;
    config->dims_assign = &ocp_nlp_dynamics_mixed_dims_assign;
    config->dims_set = &ocp_nlp_dynamics_mixed_dims_set;
    config->dims_get = &ocp_nlp_dynamics_mixed_dims_get;
    config->model_calculate_size = &ocp_nlp_dynamics_mixed_model_calculate_size;
    config->model_assign = &ocp_nlp_dynamics_mixed_model_assign;
    config->model_set = &ocp_nlp_dynamics_mixed_model_set;
    config->opts_calculate_size = &ocp_nlp_dynamics_mixed_opts_calculate_size;
    config->opts_assign = &ocp_nlp_dynamics_mixed_opts_assign;
    config->opts_initialize_default = &ocp_nlp_dynamics_mixed_opts_initialize_default;
    config->opts_update = &ocp_nlp_dynamics_mixed_opts_update;
    config->opts_set = &ocp_nlp_dynamics_mixed_opts_set;
    config->opts_get = &ocp_nlp_dynamics_mixed_opts_get;
    config->memory_calculate_size = &ocp_nlp_dynamics_mixed_memory_calculate_size;
    config->memory_assign = &ocp_nlp_dynamics_mixed_memory_assign;
    config->memory_get_fun_ptr = &ocp_nlp_dynamics_mixed_memory_get_fun_ptr;
    config->memory_get_adj_ptr = &ocp_nlp_dynamics_mixed_memory_get_adj_ptr;
    config->memory_set = &ocp_nlp_dynamics_mixed_memory_set;
    config->memory_get = &ocp_nlp_dynamics_mixed_memory_get;
    config->workspace_calculate_size = &ocp_nlp_dynamics_mixed_workspace_calculate_size;
    config->get_external_fun_workspace_requirement = &ocp_nlp_dynamics_mixed_get_external_fun_workspace_requirement;
    config->set_external_fun_workspaces = &ocp_nlp_dynamics_mixed_set_external_fun_workspaces;
    config->initialize = &ocp_nlp_dynamics_mixed_initialize;
    config->update_qp_matrices = &ocp_nlp_dynamics_mixed_update_qp_matrices;
    config->compute_fun = &ocp_nlp_dynamics_mixed_compute_fun;
    config->compute_fun_and_adj = &ocp_nlp_dynamics_mixed_compute_fun_and_adj;
    config->compute_adj_sol_sens_pdiff = &ocp_nlp_dynamics_mixed_compute_adj_sol_sens_pdiff;
    config->compute_adj_p = &ocp_nlp_dynamics_mixed_compute_adj_p;
    config->precompute = &ocp_nlp_dynamics_mixed_precompute;
    config->config_initialize_default = &ocp_nlp_dynamics_mixed_config_initialize_default;
    config->compute_jac_hess_p = &ocp_nlp_dynamics_mixed_compute_jac_hess_p;
    config->reset = &ocp_nlp_dynamics_mixed_reset;
    config->stage = stage;

    return;
}
