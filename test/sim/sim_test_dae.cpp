/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */



// external
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include <algorithm>
#include <iostream>
#include <string>
#include <vector>
#include <math.h>

#include "test/test_utils/eigen.h"
#include "catch/include/catch.hpp"
#include "blasfeo_d_aux_ext_dep.h"
#include "blasfeo_d_aux.h"

// acados
#include "acados/ocp_nlp/ocp_nlp_cost_ls.h"
#include "acados/ocp_nlp/ocp_nlp_cost_nls.h"
#include "acados/sim/sim_common.h"
#include "acados/utils/external_function_generic.h"
#include "acados/utils/math.h"

#include "acados_c/external_function_interface.h"
#include "interfaces/acados_c/sim_interface.h"

// crane dae model
#include "examples/c/crane_dae_model/crane_dae_model.h"


extern "C"
{

}

using std::vector;

sim_solver_t hashitsim_dae(std::string const& inString)
{
    if (inString == "IRK") return IRK;
    if (inString == "GNSF") return GNSF;

    return (sim_solver_t) -1;
}

double sim_solver_tolerance_dae(std::string const& inString)
{
    if (inString == "IRK")  return 1e-7;
    if (inString == "GNSF") return 1e-7;

    return -1;
}

double sim_solver_tolerance_algebraic_dae(std::string const& inString)
{
    if (inString == "IRK")  return 1e-3;
    if (inString == "GNSF") return 1e-3;

    return -1;
}



TEST_CASE("crane_dae_example", "[integrators]")
{
    vector<std::string> solvers = {"IRK", "GNSF"};
    // initialize dimensions

    int nx = 9;
    int nu = 2;
    int nz = 2;
    int nout = 1;    // gnsf split
    int ny = 4;
    int nuhat = 1;

    int nx1 = 5;
    int nz1 = 0;

    // generate x0, u_sim
    double x0[nx];
    double u_sim[nu];

    for (int ii = 0; ii < nx; ii++) {
        x0[ii] = 0.0;
    }
    // x0[2] = 0.8; // old (manual) gnsf split
    x0[0] = 0.8;  // value for xL

    u_sim[0] = 40.108149413030752;
    u_sim[1] = -50.446662212534974;

    int NF = nx + nu;  // columns of forward seed

    int nsim0 = 1;  // nsim;

    double T = 0.01;  // simulation time // former values .1, .05
    // reduced for faster test

    double x_sim[nx*(nsim0+2)];

    double x_ref_sol[nx];
    double S_forw_ref_sol[nx*NF];
    double S_adj_ref_sol[NF];
    double z_ref_sol[nz];
    double S_alg_ref_sol[NF*nz];

    double error[nx];
    double error_z[nz];
    double error_S_forw[nx*NF];
    double error_S_adj[NF];
    double error_S_alg[NF*nz];

    double norm_error, norm_error_forw, norm_error_adj, norm_error_z, norm_error_sens_alg;

    for (int ii = 0; ii < nx; ii++)
        x_sim[ii] = x0[ii];

/************************************************
* external functions
************************************************/
    external_function_opts ext_fun_opts;
    external_function_opts_set_to_default(&ext_fun_opts);

    // impl_ode_fun
    external_function_casadi impl_ode_fun;
    impl_ode_fun.casadi_fun = &crane_dae_impl_ode_fun;
    impl_ode_fun.casadi_work = &crane_dae_impl_ode_fun_work;
    impl_ode_fun.casadi_sparsity_in = &crane_dae_impl_ode_fun_sparsity_in;
    impl_ode_fun.casadi_sparsity_out = &crane_dae_impl_ode_fun_sparsity_out;
    impl_ode_fun.casadi_n_in = &crane_dae_impl_ode_fun_n_in;
    impl_ode_fun.casadi_n_out = &crane_dae_impl_ode_fun_n_out;
    external_function_casadi_create(&impl_ode_fun, &ext_fun_opts);

    // impl_ode_fun_jac_x_xdot
    external_function_casadi impl_ode_fun_jac_x_xdot;
    impl_ode_fun_jac_x_xdot.casadi_fun = &crane_dae_impl_ode_fun_jac_x_xdot;
    impl_ode_fun_jac_x_xdot.casadi_work = &crane_dae_impl_ode_fun_jac_x_xdot_work;
    impl_ode_fun_jac_x_xdot.casadi_sparsity_in = &crane_dae_impl_ode_fun_jac_x_xdot_sparsity_in;
    impl_ode_fun_jac_x_xdot.casadi_sparsity_out = &crane_dae_impl_ode_fun_jac_x_xdot_sparsity_out;
    impl_ode_fun_jac_x_xdot.casadi_n_in = &crane_dae_impl_ode_fun_jac_x_xdot_n_in;
    impl_ode_fun_jac_x_xdot.casadi_n_out = &crane_dae_impl_ode_fun_jac_x_xdot_n_out;
    external_function_casadi_create(&impl_ode_fun_jac_x_xdot, &ext_fun_opts);

    // impl_ode_jac_x_xdot_u
    external_function_casadi impl_ode_jac_x_xdot_u;
    impl_ode_jac_x_xdot_u.casadi_fun = &crane_dae_impl_ode_jac_x_xdot_u;
    impl_ode_jac_x_xdot_u.casadi_work = &crane_dae_impl_ode_jac_x_xdot_u_work;
    impl_ode_jac_x_xdot_u.casadi_sparsity_in = &crane_dae_impl_ode_jac_x_xdot_u_sparsity_in;
    impl_ode_jac_x_xdot_u.casadi_sparsity_out = &crane_dae_impl_ode_jac_x_xdot_u_sparsity_out;
    impl_ode_jac_x_xdot_u.casadi_n_in = &crane_dae_impl_ode_jac_x_xdot_u_n_in;
    impl_ode_jac_x_xdot_u.casadi_n_out = &crane_dae_impl_ode_jac_x_xdot_u_n_out;
    external_function_casadi_create(&impl_ode_jac_x_xdot_u, &ext_fun_opts);

    // impl_ode_jac_x_xdot_u
    external_function_casadi impl_ode_fun_jac_x_xdot_u;
    impl_ode_fun_jac_x_xdot_u.casadi_fun = &crane_dae_impl_ode_fun_jac_x_xdot_u;
    impl_ode_fun_jac_x_xdot_u.casadi_work = &crane_dae_impl_ode_fun_jac_x_xdot_u_work;
    impl_ode_fun_jac_x_xdot_u.casadi_sparsity_in =
                            &crane_dae_impl_ode_fun_jac_x_xdot_u_sparsity_in;
    impl_ode_fun_jac_x_xdot_u.casadi_sparsity_out =
                            &crane_dae_impl_ode_fun_jac_x_xdot_u_sparsity_out;
    impl_ode_fun_jac_x_xdot_u.casadi_n_in = &crane_dae_impl_ode_fun_jac_x_xdot_u_n_in;
    impl_ode_fun_jac_x_xdot_u.casadi_n_out = &crane_dae_impl_ode_fun_jac_x_xdot_u_n_out;
    external_function_casadi_create(&impl_ode_fun_jac_x_xdot_u, &ext_fun_opts);

    /************************************************
    * external functions (Generalized Nonlinear Static Feedback (GNSF) model)
    ************************************************/
    // phi_fun
    external_function_casadi phi_fun;
    phi_fun.casadi_fun            = &crane_dae_phi_fun;
    phi_fun.casadi_work           = &crane_dae_phi_fun_work;
    phi_fun.casadi_sparsity_in    = &crane_dae_phi_fun_sparsity_in;
    phi_fun.casadi_sparsity_out   = &crane_dae_phi_fun_sparsity_out;
    phi_fun.casadi_n_in           = &crane_dae_phi_fun_n_in;
    phi_fun.casadi_n_out          = &crane_dae_phi_fun_n_out;
    external_function_casadi_create(&phi_fun, &ext_fun_opts);

    // phi_fun_jac_y
    external_function_casadi phi_fun_jac_y;
    phi_fun_jac_y.casadi_fun            = &crane_dae_phi_fun_jac_y;
    phi_fun_jac_y.casadi_work           = &crane_dae_phi_fun_jac_y_work;
    phi_fun_jac_y.casadi_sparsity_in    = &crane_dae_phi_fun_jac_y_sparsity_in;
    phi_fun_jac_y.casadi_sparsity_out   = &crane_dae_phi_fun_jac_y_sparsity_out;
    phi_fun_jac_y.casadi_n_in           = &crane_dae_phi_fun_jac_y_n_in;
    phi_fun_jac_y.casadi_n_out          = &crane_dae_phi_fun_jac_y_n_out;
    external_function_casadi_create(&phi_fun_jac_y, &ext_fun_opts);

    // phi_jac_y_uhat
    external_function_casadi phi_jac_y_uhat;
    phi_jac_y_uhat.casadi_fun                = &crane_dae_phi_jac_y_uhat;
    phi_jac_y_uhat.casadi_work               = &crane_dae_phi_jac_y_uhat_work;
    phi_jac_y_uhat.casadi_sparsity_in        = &crane_dae_phi_jac_y_uhat_sparsity_in;
    phi_jac_y_uhat.casadi_sparsity_out       = &crane_dae_phi_jac_y_uhat_sparsity_out;
    phi_jac_y_uhat.casadi_n_in               = &crane_dae_phi_jac_y_uhat_n_in;
    phi_jac_y_uhat.casadi_n_out              = &crane_dae_phi_jac_y_uhat_n_out;
    external_function_casadi_create(&phi_jac_y_uhat, &ext_fun_opts);

    // f_lo_fun_jac_x1k1uz
    external_function_casadi f_lo_fun_jac_x1k1uz;
    f_lo_fun_jac_x1k1uz.casadi_fun            = &crane_dae_f_lo_fun_jac_x1k1uz;
    f_lo_fun_jac_x1k1uz.casadi_work           = &crane_dae_f_lo_fun_jac_x1k1uz_work;
    f_lo_fun_jac_x1k1uz.casadi_sparsity_in    = &crane_dae_f_lo_fun_jac_x1k1uz_sparsity_in;
    f_lo_fun_jac_x1k1uz.casadi_sparsity_out   = &crane_dae_f_lo_fun_jac_x1k1uz_sparsity_out;
    f_lo_fun_jac_x1k1uz.casadi_n_in           = &crane_dae_f_lo_fun_jac_x1k1uz_n_in;
    f_lo_fun_jac_x1k1uz.casadi_n_out          = &crane_dae_f_lo_fun_jac_x1k1uz_n_out;
    external_function_casadi_create(&f_lo_fun_jac_x1k1uz, &ext_fun_opts);

    // get_matrices_fun
    external_function_casadi get_matrices_fun;
    get_matrices_fun.casadi_fun            = &crane_dae_get_matrices_fun;
    get_matrices_fun.casadi_work           = &crane_dae_get_matrices_fun_work;
    get_matrices_fun.casadi_sparsity_in    = &crane_dae_get_matrices_fun_sparsity_in;
    get_matrices_fun.casadi_sparsity_out   = &crane_dae_get_matrices_fun_sparsity_out;
    get_matrices_fun.casadi_n_in           = &crane_dae_get_matrices_fun_n_in;
    get_matrices_fun.casadi_n_out          = &crane_dae_get_matrices_fun_n_out;
    external_function_casadi_create(&get_matrices_fun, &ext_fun_opts);


/************************************************
* Create Reference Solution
************************************************/

    sim_solver_plan_t plan;
    plan.sim_solver = GNSF;  // IRK; -- works but super slow

    sim_config *config = sim_config_create(plan);

    void *dims = sim_dims_create(config);

    /* set dimensions */
    sim_dims_set(config, dims, "nx", &nx);
    sim_dims_set(config, dims, "nu", &nu);
    sim_dims_set(config, dims, "nz", &nz);

    // GNSF -- set additional dimensions
    if (plan.sim_solver == GNSF)
    {
        sim_dims_set(config, dims, "nx1", &nx1);
        sim_dims_set(config, dims, "nz1", &nz1);
        sim_dims_set(config, dims, "nout", &nout);
        sim_dims_set(config, dims, "ny", &ny);
        sim_dims_set(config, dims, "nuhat", &nuhat);
    }

    // set opts
    void *opts_ = sim_opts_create(config, dims);
    sim_opts *opts = (sim_opts *) opts_;
    config->opts_initialize_default(config, dims, opts);

    // opts reference solution
    opts->sens_forw = true;
    opts->sens_adj = true;
    opts->sens_algebraic = true;
    opts->sens_hess = false;
    opts->output_z = true;
    opts->jac_reuse = false;  // jacobian reuse
    opts->newton_iter = 8;  // number of newton iterations per integration step
    opts->num_steps = 100;  // number of steps
    opts->ns = 4;  // number of stages in rk integrator

    sim_in *in = sim_in_create(config, dims);
    sim_out *out = sim_out_create(config, dims);

    sim_in_set(config, dims, in, "T", &T);

    // set model
    switch (plan.sim_solver)
    {
        case IRK:  // IRK
        {
            sim_in_set(config, dims, in, "impl_ode_fun", &impl_ode_fun);
            sim_in_set(config, dims, in, "impl_ode_fun_jac_x_xdot_z",
                    &impl_ode_fun_jac_x_xdot);
            sim_in_set(config, dims, in, "impl_ode_jac_x_xdot_u", &impl_ode_jac_x_xdot_u);
            break;
        }
        case GNSF:  // GNSF
        {
            // set model funtions
            sim_in_set(config, dims, in, "phi_fun", &phi_fun);
            sim_in_set(config, dims, in, "phi_fun_jac_y", &phi_fun_jac_y);
            sim_in_set(config, dims, in, "phi_jac_y_uhat", &phi_jac_y_uhat);
            sim_in_set(config, dims, in, "f_lo_jac_x1_x1dot_u_z", &f_lo_fun_jac_x1k1uz);
            sim_in_set(config, dims, in, "get_gnsf_matrices", &get_matrices_fun);
            break;
        }
        default :
        {
            printf("\nnot plan.sim_solver not supported!\n");
            exit(1);
        }
    }

    // seeds forw
    for (int ii = 0; ii < nx * NF; ii++)
        in->S_forw[ii] = 0.0;
    for (int ii = 0; ii < nx; ii++)
        in->S_forw[ii * (nx + 1)] = 1.0;
    in->identity_seed = true;

    // seeds adj
    for (int ii = 0; ii < nx; ii++)
        in->S_adj[ii] = 1.0;
    for (int ii = nx; ii < nx + nu; ii++)
        in->S_adj[ii] = 0.0;

    /************************************************
    * sim solver
    ************************************************/

    sim_solver *sim_solver = sim_solver_create(config, dims, opts, in);
    sim_precompute(sim_solver, in, out);

    int acados_return;

    for (int ii = 0; ii < nsim0; ii++)
    {
        // x
        for (int jj = 0; jj < nx; jj++)
            in->x[jj] = x_sim[ii*nx+jj];

        // u
        for (int jj = 0; jj < nu; jj++)
            in->u[jj] = u_sim[ii*nu+jj];

        acados_return = sim_solve(sim_solver, in, out);
        REQUIRE(acados_return == 0);

        for (int jj = 0; jj < nx; jj++)
            x_sim[(ii+1)*nx+jj] = out->xn[jj];
    }

    // store reference solution
    for (int jj = 0; jj < nx; jj++)
        x_ref_sol[jj] = out->xn[jj];

    for (int jj = 0; jj < nx*NF; jj++)
        S_forw_ref_sol[jj] = out->S_forw[jj];

    for (int jj = 0; jj < NF; jj++)
        S_adj_ref_sol[jj] = out->S_adj[jj];

    for (int jj = 0; jj < nz; jj++)
        z_ref_sol[jj] = out->zn[jj];

    for (int jj = 0; jj < nz*NF; jj++)
        S_alg_ref_sol[jj] = out->S_algebraic[jj];

    // compute one norms
    double norm_x_ref, norm_S_forw_ref, norm_S_adj_ref, norm_z_ref, norm_S_alg_ref = 0;

    norm_x_ref = onenorm(nx, 1, x_ref_sol);
    norm_S_forw_ref = onenorm(nx, nx + nu, S_forw_ref_sol);
    norm_S_adj_ref = onenorm(1, nx + nu, S_adj_ref_sol);
    norm_z_ref = onenorm(nz, 1, z_ref_sol);
    norm_S_alg_ref = onenorm(nz, nx + nu, S_alg_ref_sol);

    // printf("Reference xn \n");
    // d_print_exp_mat(1, nx, &x_ref_sol[0], 1);

    // printf("Reference zn \n");
    // d_print_exp_mat(1, nz, &z_ref_sol[0], 1);

    // printf("Reference forward sensitivities \n");
    // d_print_exp_mat(nx, NF, &S_forw_ref_sol[0], nx);

    // printf("reference algebraic sensitivities \n");
    // d_print_exp_mat(nz, nx + nu, &S_alg_ref_sol[0], nz);

    /* free */
    sim_config_destroy(config);
    sim_dims_destroy(dims);
    sim_opts_destroy(opts);

    sim_in_destroy(in);
    sim_out_destroy(out);
    sim_solver_destroy(sim_solver);

/************************************************
* test solver loop
************************************************/

    for (std::string solver : solvers)
    {
    SECTION(solver)
    {
        for (int sens_adj = 0; sens_adj < 2; sens_adj++)
        {
        SECTION("sens_adj = " + std::to_string((bool)sens_adj))
        {
            for (int output_z = 0; output_z < 2; output_z++)
            {
            SECTION("output_z = " + std::to_string((bool)output_z))
            {
            for (int sens_alg = 0; sens_alg < 2; sens_alg++)
            {
            SECTION("sens_alg = " + std::to_string((bool)sens_alg))
            {
            for (int num_stages = 3; num_stages < 4; num_stages++)
            {
            SECTION("num_stages = " + std::to_string(num_stages))
            {
            for (int num_steps = 3; num_steps < 5; num_steps += 2)
            {
            SECTION("num_steps = " + std::to_string(num_steps))
            {
            // for (int sens_forw = 0; sens_forw < 2; sens_forw++)
            // {
            // SECTION("sens_forw = " + std::to_string((bool)sens_forw))
            // {
                int sens_forw = 1;



                double tol = sim_solver_tolerance_dae(solver);
                double tol_algebraic = sim_solver_tolerance_algebraic_dae(solver);

                plan.sim_solver = hashitsim_dae(solver);

                // create correct config based on plan
                sim_config *config = sim_config_create(plan);
                void *dims = sim_dims_create(config);

            /* sim dims */
                sim_dims_set(config, dims, "nx", &nx);
                sim_dims_set(config, dims, "nu", &nu);
                sim_dims_set(config, dims, "nz", &nz);

                // GNSF -- set additional dimensions
                if (plan.sim_solver == GNSF)
                {
                    sim_dims_set(config, dims, "nx1", &nx1);
                    sim_dims_set(config, dims, "nz1", &nz1);
                    sim_dims_set(config, dims, "nout", &nout);
                    sim_dims_set(config, dims, "ny", &ny);
                    sim_dims_set(config, dims, "nuhat", &nuhat);
                }

            /* sim options */

                void *opts_ = sim_opts_create(config, dims);
                sim_opts *opts = (sim_opts *) opts_;
                config->opts_initialize_default(config, dims, opts);

                opts->jac_reuse = false;        // jacobian reuse
                opts->newton_iter = 2;          // number of newton iterations per integration step

                opts->ns                = num_stages;          // number of stages in rk integrator
                opts->num_steps         = num_steps;    // number of steps
                opts->sens_forw         = (bool) sens_forw;
                opts->sens_adj          = (bool) sens_adj;
                opts->output_z          = (bool) output_z;
                opts->sens_algebraic    = (bool) sens_alg;
                opts->sens_hess         = false;


            /* sim in / out */

                sim_in *in = sim_in_create(config, dims);
                sim_out *out = sim_out_create(config, dims);

                in->T = T;

            /* set model */
                switch (plan.sim_solver)
                {
                    case IRK:  // IRK
                    {
                        sim_in_set(config, dims, in, "impl_ode_fun", &impl_ode_fun);
                        sim_in_set(config, dims, in, "impl_ode_fun_jac_x_xdot_z", &impl_ode_fun_jac_x_xdot);
                        sim_in_set(config, dims, in, "impl_ode_jac_x_xdot_u", &impl_ode_jac_x_xdot_u);
                        break;
                    }
                    case GNSF:  // GNSF
                    {
                        // set model funtions
                        sim_in_set(config, dims, in, "phi_fun", &phi_fun);
                        sim_in_set(config, dims, in, "phi_fun_jac_y", &phi_fun_jac_y);
                        sim_in_set(config, dims, in, "phi_jac_y_uhat", &phi_jac_y_uhat);
                        sim_in_set(config, dims, in, "f_lo_jac_x1_x1dot_u_z", &f_lo_fun_jac_x1k1uz);
                        sim_in_set(config, dims, in, "get_gnsf_matrices", &get_matrices_fun);
                        break;
                    }
                    default :
                    {
                        printf("\nnot enough sim solvers implemented!\n");
                        exit(1);
                    }
                }

            /* seeds */
                for (int ii = 0; ii < nx * NF; ii++)
                    in->S_forw[ii] = 0.0;
                for (int ii = 0; ii < nx; ii++)
                    in->S_forw[ii * (nx + 1)] = 1.0;

                // seeds adj
                for (int ii = 0; ii < nx; ii++)
                    in->S_adj[ii] = 1.0;
                for (int ii = nx; ii < nx + nu; ii++)
                    in->S_adj[ii] = 0.0;

            /* sim solver  */
                sim_solver = sim_solver_create(config, dims, opts, in);
                int acados_return;
                sim_precompute(sim_solver, in, out);

            /* print */
                std::cout << "\n---> sim_test_dae " << solver;
                std::cout << " OPTS: num_steps = " << opts->num_steps;
                std::cout << ", num_stages = " << opts->ns;
                std::cout << ", jac_reuse = " << opts->jac_reuse;
                std::cout << ", newton_iter = " << opts->newton_iter << ")\n";

                for (int ii = 0; ii < nsim0; ii++)
                {
                    // x
                    for (int jj = 0; jj < nx; jj++)
                        in->x[jj] = x_sim[ii*nx+jj];

                    // u
                    for (int jj = 0; jj < nu; jj++)
                        in->u[jj] = u_sim[ii*nu+jj];

                    acados_return = sim_solve(sim_solver, in, out);
                    REQUIRE(acados_return == 0);

                    for (int jj = 0; jj < nx; jj++){
                        x_sim[(ii+1)*nx+jj] = out->xn[jj];
                    }

                }

            /************************************************
            * compute error w.r.t. reference solution
            ************************************************/
                double rel_error_forw, rel_error_adj, rel_error_z, rel_error_sens_alg;

                // error sim
                for (int jj = 0; jj < nx; jj++){
                    error[jj] = fabs(out->xn[jj] - x_ref_sol[jj]);
                    REQUIRE(std::isnan(out->xn[jj]) == false);
                }
                norm_error = onenorm(nx, 1, error);
                double rel_error_x = norm_error / norm_x_ref;

                if ( opts->sens_forw ){     // error_S_forw
                    norm_error_forw = 0.0;
                    for (int jj = 0; jj < nx*NF; jj++){
                        REQUIRE(std::isnan(out->S_forw[jj]) == 0);
                        error_S_forw[jj] = fabs(S_forw_ref_sol[jj] - out->S_forw[jj]);
                    }
                    norm_error_forw = onenorm(nx, nx + nu, error_S_forw);
                    rel_error_forw = norm_error_forw / norm_S_forw_ref;
                }


                if ( opts->sens_adj ){               // error_S_adj
                    for (int jj = 0; jj < nx + nu; jj++){
                        REQUIRE(std::isnan(out->S_adj[jj]) == 0);
                        error_S_adj[jj] = S_adj_ref_sol[jj] - out->S_adj[jj];
                    }
                    norm_error_adj = onenorm(1, nx +nu, error_S_adj);
                    rel_error_adj = norm_error_adj / norm_S_adj_ref;
                }

                if ( opts->output_z ){      // error_z
                    for (int jj = 0; jj < nz; jj++){
                        error_z[jj] = fabs(out->zn[jj] - z_ref_sol[jj]);
                        REQUIRE(std::isnan(out->zn[jj]) == 0);
                    }
                    norm_error_z = onenorm(nz, 1, error_z);
                    rel_error_z = norm_error_z / norm_z_ref;
                }

                if ( opts->sens_algebraic ){        // error_S_alg
                    for (int jj = 0; jj < nz * (nx + nu); jj++){
                        // REQUIRE(std::isnan(out->S_algebraic[jj]) == 0);
                        error_S_alg[jj] = fabs(out->S_algebraic[jj] - S_alg_ref_sol[jj]);
                    }
                    norm_error_sens_alg = onenorm(nz, nx + nu, error_S_alg);
                    rel_error_sens_alg = norm_error_sens_alg / norm_S_alg_ref;
                }




            /************************************************
            * printing
            ************************************************/

                std::cout  << "rel_error_sim      = " << rel_error_x <<  "\n";
                if ( opts->sens_forw )
                std::cout  << "rel_error_forw     = " << rel_error_forw << "\n";
                if ( opts->sens_adj )
                std::cout  << "rel_error_adj      = " << rel_error_adj  << "\n";
                if ( opts->output_z )
                std::cout  << "rel_error_z        = " << rel_error_z <<"\n";
                if ( opts->sens_algebraic )
                std::cout  << "rel_error_sens_alg = " << rel_error_sens_alg <<"\n";

                // printf("tested algebraic sensitivities \n");
                // d_print_exp_mat(nz, nx + nu, &S_alg_ref_sol[0], nz);
                // printf("tested xn \n");
                // d_print_exp_mat(1, nx, &out->xn[0], 1);
            /************************************************
            * asserts on erors
            ************************************************/
                REQUIRE(rel_error_x <= tol);

                if ( opts->sens_forw ){
                    // printf("tested forward sensitivities \n");
                    // d_print_exp_mat(nx, nx + nu, &out->S_forw[0], nx);
                    // printf("REF forward sensitivities \n");
                    // d_print_exp_mat(nx, nx + nu, S_forw_ref_sol, nx);
                    // printf("ERROR forward sensitivities \n");
                    // d_print_exp_mat(nx, nx + nu, error_S_forw, nx);
                    REQUIRE(rel_error_forw <= tol);
                }

                if ( opts->sens_adj ){
                    // printf("tested adjoint sensitivities \n");
                    // d_print_exp_mat(1, nx + nu, &out->S_adj[0], 1);
                    // printf("REF adjoint sensitivities \n");
                    // d_print_exp_mat(1, nx + nu, S_adj_ref_sol, 1);
                    REQUIRE(rel_error_adj <= tol);
                }

                if ( opts->output_z ){
                    // printf("tested z output \n");
                    // d_print_exp_mat(1, nz, &out->zn[0], 1);
                    // printf("REF z output \n");
                    // d_print_exp_mat(1, nz, z_ref_sol, 1);
                    REQUIRE(rel_error_z <= tol_algebraic);
                }

                if ( opts->sens_algebraic ){
                    // printf("tested algebraic sensitivities \n");
                    // d_print_exp_mat(nz, nx + nu, &out->S_algebraic[0], nz);
                    // printf("reference algebraic sensitivities \n");
                    // d_print_exp_mat(nz, nx + nu, &S_alg_ref_sol[0], nz);
                    REQUIRE(rel_error_sens_alg <= tol_algebraic);
                }

            /************************************************
            * free tested solver
            ************************************************/
                sim_config_destroy(config);
                sim_dims_destroy(dims);
                sim_opts_destroy(opts);

                sim_in_destroy(in);
                sim_out_destroy(out);
                sim_solver_destroy(sim_solver);
            // }  // end SECTION
            // }  // end for
            }  // end SECTION
            }  // end for
            }  // end SECTION
            }  // end for
            }  // end SECTION
            }  // end for
            }  // end SECTION
            }  // end for num_steps
            }  // end SECTION
            }  // end for num_stages
        }  // end section solver
    }  // END FOR SOLVERS

    // implicit model
    external_function_casadi_free(&impl_ode_fun);
    external_function_casadi_free(&impl_ode_fun_jac_x_xdot);
    external_function_casadi_free(&impl_ode_fun_jac_x_xdot_u);
    external_function_casadi_free(&impl_ode_jac_x_xdot_u);
    // gnsf functions:
    external_function_casadi_free(&phi_fun);
    external_function_casadi_free(&phi_fun_jac_y);
    external_function_casadi_free(&phi_jac_y_uhat);
    external_function_casadi_free(&f_lo_fun_jac_x1k1uz);
    external_function_casadi_free(&get_matrices_fun);

}  // END_TEST_CASE


namespace {

// Analytical semi-explicit index-1 DAE (nx=2, nu=1, nz=2, np=2):
//   f_impl[0] = xdot[0] - (2*z[0] - 0.5*x[0] + 0.3*p[0])
// Linear semi-explicit DAE (nx=2, nu=1, nz=2, np=2):
//   f_impl[0] = xdot[0] - (2.0*z[0] - 0.5*x[0] + 0.3*p[0])
//   f_impl[1] = xdot[1] - (1.5*z[1] - 0.3*x[0] + 0.2*p[1])
//   f_impl[2] = z[0] - (0.7*x[0] + 0.3*x[1] + u[0] + 0.5*p[0])
//   f_impl[3] = z[1] - (0.4*x[1] + 0.5*x[0] - 0.2*u[0] + 0.4*p[1])
// Generic external function supporting both BLASFEO_DVEC[_ARGS] (collocation stages)
// and COLMAJ (exact_z_output refinement at t0).
struct lin_dae_ext_fun
{
    external_function_generic ext;
    double p[2];
};

static inline double read_vec2(ext_fun_arg_t type, void *arg, int idx)
{
    if (type == COLMAJ)
        return ((const double *) arg)[idx];
    if (type == BLASFEO_DVEC)
        return BLASFEO_DVECEL((const struct blasfeo_dvec *) arg, idx);
    const struct blasfeo_dvec_args *va = (const struct blasfeo_dvec_args *) arg;
    return BLASFEO_DVECEL(va->x, va->xi + idx);
}

static inline void eval_lin_dae_res_core(ext_fun_arg_t *type_in, void **in, const double *p, ext_fun_arg_t *type_out, void *res_out)
{
    const double *x = (type_in[0] == COLMAJ) ? (const double *) in[0] : NULL;
    const struct blasfeo_dvec *xv = (type_in[0] == BLASFEO_DVEC) ? (const struct blasfeo_dvec *) in[0] : NULL;
    double x0v = x ? x[0] : BLASFEO_DVECEL(xv, 0);
    double x1v = x ? x[1] : BLASFEO_DVECEL(xv, 1);
    double xd0 = read_vec2(type_in[1], in[1], 0);
    double xd1 = read_vec2(type_in[1], in[1], 1);
    const double *u = (const double *) in[2];
    double z0v = read_vec2(type_in[3], in[3], 0);
    double z1v = read_vec2(type_in[3], in[3], 1);

    double r[4] = {
        xd0 - (2.0 * z0v - 0.5 * x0v + 0.3 * p[0]),
        xd1 - (1.5 * z1v - 0.3 * x0v + 0.2 * p[1]),
        z0v - (0.7 * x0v + 0.3 * x1v + u[0] + 0.5 * p[0]),
        z1v - (0.4 * x1v + 0.5 * x0v - 0.2 * u[0] + 0.4 * p[1]),
    };
    if (type_out[0] == BLASFEO_DVEC)
    {
        struct blasfeo_dvec *rv = (struct blasfeo_dvec *) res_out;
        for (int i = 0; i < 4; ++i) BLASFEO_DVECEL(rv, i) = r[i];
    }
    else
    {
        struct blasfeo_dvec_args *ra = (struct blasfeo_dvec_args *) res_out;
        for (int i = 0; i < 4; ++i) BLASFEO_DVECEL(ra->x, ra->xi + i) = r[i];
    }
}

static inline void fill_lin_dae_jac_x_xdot_z(struct blasfeo_dmat *df_dx, struct blasfeo_dmat *df_dxdot, struct blasfeo_dmat *df_dz)
{
    blasfeo_dgese(4, 2, 0.0, df_dx, 0, 0);
    BLASFEO_DMATEL(df_dx, 0, 0) = 0.5;
    BLASFEO_DMATEL(df_dx, 1, 0) = 0.3;
    BLASFEO_DMATEL(df_dx, 2, 0) = -0.7;
    BLASFEO_DMATEL(df_dx, 2, 1) = -0.3;
    BLASFEO_DMATEL(df_dx, 3, 0) = -0.5;
    BLASFEO_DMATEL(df_dx, 3, 1) = -0.4;

    blasfeo_dgese(4, 2, 0.0, df_dxdot, 0, 0);
    BLASFEO_DMATEL(df_dxdot, 0, 0) = 1.0;
    BLASFEO_DMATEL(df_dxdot, 1, 1) = 1.0;

    blasfeo_dgese(4, 2, 0.0, df_dz, 0, 0);
    BLASFEO_DMATEL(df_dz, 0, 0) = -2.0;
    BLASFEO_DMATEL(df_dz, 1, 1) = -1.5;
    BLASFEO_DMATEL(df_dz, 2, 0) = 1.0;
    BLASFEO_DMATEL(df_dz, 3, 1) = 1.0;
}

void lin_dae_fun_eval(void *self, ext_fun_arg_t *type_in, void **in, ext_fun_arg_t *type_out, void **out)
{
    (void) type_in;
    eval_lin_dae_res_core(type_in, in, ((lin_dae_ext_fun *) self)->p, type_out, out[0]);
}

void lin_dae_fun_jac_eval(void *self, ext_fun_arg_t *type_in, void **in, ext_fun_arg_t *type_out, void **out)
{
    eval_lin_dae_res_core(type_in, in, ((lin_dae_ext_fun *) self)->p, type_out, out[0]);
    fill_lin_dae_jac_x_xdot_z(
        (struct blasfeo_dmat *) out[1],
        (struct blasfeo_dmat *) out[2],
        (struct blasfeo_dmat *) out[3]);
}

void lin_dae_jac_eval(void *, ext_fun_arg_t *, void **, ext_fun_arg_t *, void **out)
{
    fill_lin_dae_jac_x_xdot_z(
        (struct blasfeo_dmat *) out[0],
        (struct blasfeo_dmat *) out[1],
        (struct blasfeo_dmat *) out[3]);
    struct blasfeo_dmat *df_du = (struct blasfeo_dmat *) out[2];

    blasfeo_dgese(4, 1, 0.0, df_du, 0, 0);
    BLASFEO_DMATEL(df_du, 2, 0) = -1.0;
    BLASFEO_DMATEL(df_du, 3, 0) = 0.2;
}

void lin_dae_jac_p_eval(void *, ext_fun_arg_t *, void **, ext_fun_arg_t *, void **out)
{
    struct blasfeo_dmat *df_dp = (struct blasfeo_dmat *) out[0];

    blasfeo_dgese(4, 2, 0.0, df_dp, 0, 0);
    BLASFEO_DMATEL(df_dp, 0, 0) = -0.3;
    BLASFEO_DMATEL(df_dp, 1, 1) = -0.2;
    BLASFEO_DMATEL(df_dp, 2, 0) = -0.5;
    BLASFEO_DMATEL(df_dp, 3, 1) = -0.4;
}

void lin_dae_hess_eval(void *, ext_fun_arg_t *, void **, ext_fun_arg_t *, void **out)
{
    // Linear DAE => second derivatives vanish identically
    struct blasfeo_dmat *hess = (struct blasfeo_dmat *) out[0];
    blasfeo_dgese(7, 7, 0.0, hess, 0, 0);
}

// Simple scalar ODE (nx=1, nu=1, nz=0): xdot - (-x + 2*u) = 0 for DIRK cost integration test
int eval_scalar_ode_fun(void **in, void **out, void *)
{
    const struct blasfeo_dvec *x = (const struct blasfeo_dvec *) in[0];
    const struct blasfeo_dvec_args *xdot = (const struct blasfeo_dvec_args *) in[1];
    const double *u = (const double *) in[2];
    struct blasfeo_dvec_args *res = (struct blasfeo_dvec_args *) out[0];
    BLASFEO_DVECEL(res->x, res->xi) = BLASFEO_DVECEL(xdot->x, xdot->xi) - (-BLASFEO_DVECEL(x, 0) + 2.0 * u[0]);
    return 0;
}

int eval_scalar_ode_fun_jac(void **in, void **out, void *)
{
    eval_scalar_ode_fun(in, out, NULL);
    struct blasfeo_dmat *df_dx = (struct blasfeo_dmat *) out[1];
    struct blasfeo_dmat *df_dxdot = (struct blasfeo_dmat *) out[2];
    blasfeo_dgese(1, 1, 1.0, df_dx, 0, 0);
    blasfeo_dgese(1, 1, 1.0, df_dxdot, 0, 0);
    return 0;
}

int eval_scalar_ode_jac(void **in, void **out, void *)
{
    (void) in;
    blasfeo_dgese(1, 1, 1.0, (struct blasfeo_dmat *) out[0], 0, 0);
    blasfeo_dgese(1, 1, 1.0, (struct blasfeo_dmat *) out[1], 0, 0);
    blasfeo_dgese(1, 1, -2.0, (struct blasfeo_dmat *) out[2], 0, 0);
    return 0;
}

int eval_scalar_ode_hess(void **in, void **out, void *)
{
    (void) in;
    struct blasfeo_dmat *hess = (struct blasfeo_dmat *) out[0];
    blasfeo_dgese(3, 3, 0.0, hess, 0, 0);
    return 0;
}

}  // namespace


TEST_CASE("irk_dirk_and_exact_z_output", "[integrators]")
{
    int nx = 2;
    int nu = 1;
    int nz = 2;
    int np = 2;
    double T = 0.15;

    double x0[2] = {0.8, 0.5};
    double u0[1] = {1.2};
    double p0[2] = {0.6, -0.4};
    double lam0[2] = {1.3, -0.7};

    double z_true[2] = {
        0.7 * x0[0] + 0.3 * x0[1] + u0[0] + 0.5 * p0[0],
        0.4 * x0[1] + 0.5 * x0[0] - 0.2 * u0[0] + 0.4 * p0[1],
    };
    double S_alg_true[6] = {
        0.7, 0.5,
        0.3, 0.4,
        1.0, -0.2,
    };

    auto noop_get_ws = [](void *) -> size_t { return 0; };
    auto noop_set_ws = [](void *, void *) {};
    lin_dae_ext_fun fun = {{&lin_dae_fun_eval, noop_get_ws, noop_set_ws}, {0.0, 0.0}};
    lin_dae_ext_fun fun_jac = {{&lin_dae_fun_jac_eval, noop_get_ws, noop_set_ws}, {0.0, 0.0}};
    lin_dae_ext_fun jac = {{&lin_dae_jac_eval, noop_get_ws, noop_set_ws}, {0.0, 0.0}};
    lin_dae_ext_fun jac_p = {{&lin_dae_jac_p_eval, noop_get_ws, noop_set_ws}, {0.0, 0.0}};
    lin_dae_ext_fun hess = {{&lin_dae_hess_eval, noop_get_ws, noop_set_ws}, {0.0, 0.0}};

    auto run_dae_solver = [&](sim_collocation_type colloc, int ns, int num_steps,
                              bool exact_z, bool jac_reuse, bool exploit_si,
                              bool output_z, bool sens_alg, const double *x_in,
                              const double *p_in, sim_out *out_res, double *S_p_out = NULL)
    {
        for (int i = 0; i < np; ++i)
        {
            fun.p[i] = p_in[i];
            fun_jac.p[i] = p_in[i];
            jac.p[i] = p_in[i];
            jac_p.p[i] = p_in[i];
            hess.p[i] = p_in[i];
        }

        sim_solver_plan_t plan;
        plan.sim_solver = IRK;
        sim_config *config = sim_config_create(plan);
        void *dims = sim_dims_create(config);
        sim_dims_set(config, dims, "nx", &nx);
        sim_dims_set(config, dims, "nu", &nu);
        sim_dims_set(config, dims, "nz", &nz);
        sim_dims_set(config, dims, "np", &np);

        void *opts_v = sim_opts_create(config, dims);
        sim_opts *opts = (sim_opts *) opts_v;
        config->opts_initialize_default(config, dims, opts);
        opts->collocation_type = colloc;
        opts->ns = ns;
        opts->num_steps = num_steps;
        opts->newton_iter = 5;
        opts->jac_reuse = jac_reuse;
        opts->exploit_singly_implicit = exploit_si;
        opts->sens_forw = true;
        opts->sens_adj = true;
        opts->sens_hess = true;
        opts->sens_forw_p = true;
        opts->output_z = output_z;
        opts->sens_algebraic = sens_alg;
        opts->exact_z_output = exact_z;
        config->opts_update(config, dims, opts);

        sim_in *in = sim_in_create(config, dims);
        in->T = T;
        for (int i = 0; i < nx; ++i) in->x[i] = x_in[i];
        for (int i = 0; i < nu; ++i) in->u[i] = u0[i];
        for (int i = 0; i < nx; ++i) in->S_adj[i] = lam0[i];
        for (int i = 0; i < nx * (nx + nu); ++i) in->S_forw[i] = 0.0;
        for (int i = 0; i < nx; ++i) in->S_forw[i * (nx + 1)] = 1.0;
        in->identity_seed = true;

        sim_in_set(config, dims, in, "impl_ode_fun", &fun);
        sim_in_set(config, dims, in, "impl_ode_fun_jac_x_xdot_z", &fun_jac);
        sim_in_set(config, dims, in, "impl_ode_jac_x_xdot_u_z", &jac);
        sim_in_set(config, dims, in, "impl_dae_jac_p", &jac_p);
        sim_in_set(config, dims, in, "impl_ode_hess", &hess);

        sim_solver *solver = sim_solver_create(config, dims, opts, in);
        REQUIRE(sim_solve(solver, in, out_res) == 0);
        if (S_p_out != NULL)
        {
            sim_memory_get(config, dims, solver->mem, "S_p", S_p_out);
        }

        sim_solver_destroy(solver);
        sim_in_destroy(in);
        sim_opts_destroy(opts);
        sim_dims_destroy(dims);
        sim_config_destroy(config);
    };

    sim_collocation_type schemes[4] = {GAUSS_LEGENDRE, GAUSS_RADAU_IIA, SDIRK, DIRK};
    int stage_counts[4] = {3, 3, 3, 6};
    bool exploit_si[4] = {true, true, true, false};

    for (int s = 0; s < 4; ++s)
    {
        SECTION(std::string("scheme_") + std::to_string((int) schemes[s]))
        {
            sim_solver_plan_t plan;
            plan.sim_solver = IRK;
            sim_config *cfg = sim_config_create(plan);
            void *dm = sim_dims_create(cfg);
            sim_dims_set(cfg, dm, "nx", &nx);
            sim_dims_set(cfg, dm, "nu", &nu);
            sim_dims_set(cfg, dm, "nz", &nz);
            sim_dims_set(cfg, dm, "np", &np);
            sim_out *out_base = sim_out_create(cfg, dm);
            sim_out *out_ez = sim_out_create(cfg, dm);
            sim_out *out_pert_p = sim_out_create(cfg, dm);
            double S_p_base[4];
            sim_dims_destroy(dm);
            sim_config_destroy(cfg);

            int num_steps = (schemes[s] == SDIRK || schemes[s] == DIRK) ? 20 : 10;
            run_dae_solver(schemes[s], stage_counts[s], num_steps, false, true, exploit_si[s],
                           true, true, x0, p0, out_base, S_p_base);

            // 1. Discrete adjoint consistency & linear-DAE zero Hessian (no NaNs on DIRK/SDIRK)
            double adj_err = 0.0;
            for (int j = 0; j < nx + nu; ++j)
            {
                double expected = 0.0;
                for (int i = 0; i < nx; ++i)
                    expected += out_base->S_forw[i + j * nx] * lam0[i];
                adj_err = std::max(adj_err, std::fabs(out_base->S_adj[j] - expected));
            }
            REQUIRE(adj_err < 1e-12);

            double hess_max = 0.0;
            for (int k = 0; k < (nx + nu) * (nx + nu); ++k)
                hess_max = std::max(hess_max, std::fabs(out_base->S_hess[k]));
            REQUIRE(hess_max < 1e-12);

            // 2. Parameter forward sensitivity S_p (nx x np column-major) matches central finite difference
            double eps = 1e-6;
            double sp_err = 0.0;
            for (int j = 0; j < np; ++j)
            {
                double p_plus[2] = {p0[0], p0[1]};
                double p_minus[2] = {p0[0], p0[1]};
                p_plus[j] += eps;
                p_minus[j] -= eps;
                run_dae_solver(schemes[s], stage_counts[s], num_steps, false, true, exploit_si[s],
                               true, true, x0, p_plus, out_pert_p);
                double xn_p[2] = {out_pert_p->xn[0], out_pert_p->xn[1]};
                run_dae_solver(schemes[s], stage_counts[s], num_steps, false, true, exploit_si[s],
                               true, true, x0, p_minus, out_pert_p);
                double xn_m[2] = {out_pert_p->xn[0], out_pert_p->xn[1]};
                for (int i = 0; i < nx; ++i)
                {
                    double sp_fd = (xn_p[i] - xn_m[i]) / (2.0 * eps);
                    sp_err = std::max(sp_err, std::fabs(S_p_base[i + j * nx] - sp_fd));
                }
            }
            REQUIRE(sp_err < 1e-7);

            // 3. Step-0 polynomial interpolation of S_algebraic is finite and within O(h) of exact dz_0 / d(x, u)
            double salg_err = 0.0;
            for (int k = 0; k < nz * (nx + nu); ++k)
                salg_err = std::max(salg_err, std::fabs(out_base->S_algebraic[k] - S_alg_true[k]));
            REQUIRE(salg_err < 2e-3);

            // 4. exact_z_output=true on dense IRK: exact z(0) even with newton_iter=5,
            //    identical multi-step xn / S_forw / S_adj / S_hess, and safe when output_z=sens_alg=false
            if (schemes[s] == GAUSS_LEGENDRE || schemes[s] == GAUSS_RADAU_IIA)
            {
                run_dae_solver(schemes[s], stage_counts[s], num_steps, true, true, true,
                               true, true, x0, p0, out_ez);

                for (int i = 0; i < nx; ++i)
                    REQUIRE(std::fabs(out_ez->xn[i] - out_base->xn[i]) < 1e-13);
                for (int k = 0; k < nx * (nx + nu); ++k)
                    REQUIRE(std::fabs(out_ez->S_forw[k] - out_base->S_forw[k]) < 1e-13);
                for (int k = 0; k < nx + nu; ++k)
                    REQUIRE(std::fabs(out_ez->S_adj[k] - out_base->S_adj[k]) < 1e-13);
                for (int k = 0; k < (nx + nu) * (nx + nu); ++k)
                    REQUIRE(std::fabs(out_ez->S_hess[k] - out_base->S_hess[k]) < 1e-13);
                for (int i = 0; i < nz; ++i)
                    REQUIRE(std::fabs(out_ez->zn[i] - z_true[i]) < 1e-13);
                for (int k = 0; k < nz * (nx + nu); ++k)
                    REQUIRE(std::fabs(out_ez->S_algebraic[k] - S_alg_true[k]) < 1e-13);

                // Edge case: exact_z_output=true with output_z=false and sens_algebraic=false
                run_dae_solver(schemes[s], stage_counts[s], num_steps, true, true, true,
                               false, false, x0, p0, out_ez);
                for (int k = 0; k < nx * (nx + nu); ++k)
                    REQUIRE(std::fabs(out_ez->S_forw[k] - out_base->S_forw[k]) < 1e-13);
            }

            sim_out_destroy(out_base);
            sim_out_destroy(out_ez);
            sim_out_destroy(out_pert_p);
        }
    }

    // 5. Verify sim_irk_compute_cost on SDIRK matches GAUSS_LEGENDRE on scalar ODE (nx=1, nu=1, nz=0)
    SECTION("sdirk_cost_computation")
    {
        external_function_opts ext_fun_opts;
        external_function_opts_set_to_default(&ext_fun_opts);
        external_function_param_generic ode_fun;
        ode_fun.fun = &eval_scalar_ode_fun;
        external_function_param_generic_assign(&ode_fun, calloc(1, external_function_param_generic_calculate_size(&ode_fun, 0, &ext_fun_opts)));
        external_function_param_generic ode_fun_jac;
        ode_fun_jac.fun = &eval_scalar_ode_fun_jac;
        external_function_param_generic_assign(&ode_fun_jac, calloc(1, external_function_param_generic_calculate_size(&ode_fun_jac, 0, &ext_fun_opts)));
        external_function_param_generic ode_jac;
        ode_jac.fun = &eval_scalar_ode_jac;
        external_function_param_generic_assign(&ode_jac, calloc(1, external_function_param_generic_calculate_size(&ode_jac, 0, &ext_fun_opts)));
        external_function_param_generic ode_hess;
        ode_hess.fun = &eval_scalar_ode_hess;
        external_function_param_generic_assign(&ode_hess, calloc(1, external_function_param_generic_calculate_size(&ode_hess, 0, &ext_fun_opts)));

        // NLS residual y(x, u) = [u, x], y_ref = [0, 0], W = diag(3, 2) => L(u, x) = 0.5*(3*u^2 + 2*x^2)
        auto eval_nls_y_fun_jac = [](void **in, void **out, void *) -> int
        {
            const struct blasfeo_dvec *x = (const struct blasfeo_dvec *) in[0];
            const double *u = (const double *) in[1];
            struct blasfeo_dvec *res = (struct blasfeo_dvec *) out[0];
            struct blasfeo_dmat *jac_t = (struct blasfeo_dmat *) out[1];
            BLASFEO_DVECEL(res, 0) = u[0];
            BLASFEO_DVECEL(res, 1) = BLASFEO_DVECEL(x, 0);
            blasfeo_dgese(2, 2, 0.0, jac_t, 0, 0);
            BLASFEO_DMATEL(jac_t, 0, 0) = 1.0;
            BLASFEO_DMATEL(jac_t, 1, 1) = 1.0;
            return 0;
        };
        external_function_param_generic nls_y_fun_jac;
        nls_y_fun_jac.fun = eval_nls_y_fun_jac;
        external_function_param_generic_assign(&nls_y_fun_jac, calloc(1, external_function_param_generic_calculate_size(&nls_y_fun_jac, 0, &ext_fun_opts)));

        auto compute_integrated_cost = [&](sim_collocation_type colloc, int ns, int num_steps, double *grad_out, double *hess_out)
        {
            // Setup NONLINEAR_LS cost capsule (supports add_integrator_stage_cost[_grad_hess])
            ocp_nlp_cost_config *cost_cfg = ocp_nlp_cost_config_assign(
                calloc(1, ocp_nlp_cost_config_calculate_size()));
            ocp_nlp_cost_nls_config_initialize_default(cost_cfg, 0);

            ocp_nlp_cost_dims *cost_dims = (ocp_nlp_cost_dims *) cost_cfg->dims_assign(
                cost_cfg, calloc(1, cost_cfg->dims_calculate_size(cost_cfg)));
            int cnx = 1, cnu = 1, cny = 2, cns = 0, cnz = 0;
            cost_cfg->dims_set(cost_cfg, cost_dims, "nx", &cnx);
            cost_cfg->dims_set(cost_cfg, cost_dims, "nu", &cnu);
            cost_cfg->dims_set(cost_cfg, cost_dims, "nz", &cnz);
            cost_cfg->dims_set(cost_cfg, cost_dims, "ny", &cny);
            cost_cfg->dims_set(cost_cfg, cost_dims, "ns", &cns);

            void *cost_model = cost_cfg->model_assign(
                cost_cfg, cost_dims, calloc(1, cost_cfg->model_calculate_size(cost_cfg, cost_dims)));
            double W_arr[4] = {3.0, 0.0, 0.0, 2.0};
            double yref[2] = {0.0, 0.0};
            cost_cfg->model_set(cost_cfg, cost_dims, cost_model, "W", W_arr);
            cost_cfg->model_set(cost_cfg, cost_dims, cost_model, "y_ref", yref);
            cost_cfg->model_set(cost_cfg, cost_dims, cost_model, "nls_y_fun_jac", &nls_y_fun_jac);

            void *cost_opts = cost_cfg->opts_assign(
                cost_cfg, cost_dims, calloc(1, cost_cfg->opts_calculate_size(cost_cfg, cost_dims)));
            cost_cfg->opts_initialize_default(cost_cfg, cost_dims, cost_opts);

            void *cost_mem = cost_cfg->memory_assign(
                cost_cfg, cost_dims, cost_opts, calloc(1, cost_cfg->memory_calculate_size(cost_cfg, cost_dims, cost_opts)));
            void *cost_work = calloc(1, cost_cfg->workspace_calculate_size(cost_cfg, cost_dims, cost_opts));
            cost_cfg->precompute(cost_cfg, cost_dims, cost_model, cost_opts, cost_mem, cost_work);

            ocp_nlp_cost_capsule *capsule = (ocp_nlp_cost_capsule *) cost_cfg->memory_get(cost_mem, "cost_capsule");

            sim_solver_plan_t plan;
            plan.sim_solver = IRK;
            sim_config *config = sim_config_create(plan);
            void *dims = sim_dims_create(config);
            int snx = 1, snu = 1, snz = 0;
            sim_dims_set(config, dims, "nx", &snx);
            sim_dims_set(config, dims, "nu", &snu);
            sim_dims_set(config, dims, "nz", &snz);

            void *opts_v = sim_opts_create(config, dims);
            sim_opts *opts = (sim_opts *) opts_v;
            config->opts_initialize_default(config, dims, opts);
            opts->collocation_type = colloc;
            opts->ns = ns;
            opts->num_steps = num_steps;
            opts->newton_iter = 5;
            opts->jac_reuse = false;
            opts->sens_forw = true;
            opts->sens_adj = false;
            opts->sens_hess = false;
            opts->cost_computation = true;
            config->opts_update(config, dims, opts);

            sim_in *in = sim_in_create(config, dims);
            in->T = 0.2;
            in->x[0] = 0.0;
            in->u[0] = 0.5;
            in->S_forw[0] = 1.0;
            in->S_forw[1] = 0.0;
            in->identity_seed = true;
            sim_in_set(config, dims, in, "impl_ode_fun", &ode_fun);
            sim_in_set(config, dims, in, "impl_ode_fun_jac_x_xdot_z", &ode_fun_jac);
            sim_in_set(config, dims, in, "impl_ode_jac_x_xdot_u_z", &ode_jac);
            sim_in_set(config, dims, in, "impl_ode_hess", &ode_hess);

            sim_solver *solver = sim_solver_create(config, dims, opts, in);
            sim_solver_set(solver, "cost_capsule_ptr", capsule);

            sim_out *out = sim_out_create(config, dims);
            REQUIRE(sim_solve(solver, in, out) == 0);

            double *fun_ptr = (double *) cost_cfg->memory_get(cost_mem, "fun");
            struct blasfeo_dvec *grad_vec = (struct blasfeo_dvec *) cost_cfg->memory_get(cost_mem, "grad");
            blasfeo_unpack_dvec(2, grad_vec, 0, grad_out, 1);
            struct blasfeo_dmat *chess = NULL;
            sim_memory_get(config, dims, solver->mem, "cost_hess", &chess);
            blasfeo_unpack_dmat(2, 2, chess, 0, 0, hess_out, 2);
            double val = *fun_ptr;

            sim_out_destroy(out);
            sim_solver_destroy(solver);
            sim_in_destroy(in);
            sim_opts_destroy(opts);
            sim_dims_destroy(dims);
            sim_config_destroy(config);
            free(cost_work);
            free(cost_mem);
            free(cost_opts);
            free(cost_model);
            free(cost_dims);
            free(cost_cfg);
            return val;
        };

        // Non-equilibrium scalar ODE: xdot = -x + 2*0.5 = -x + 1, x(0) = 0 => x(t) = 1 - exp(-t)
        double cost_gl = 0.0, grad_gl[2], hess_gl[4];
        cost_gl = compute_integrated_cost(GAUSS_LEGENDRE, 3, 16, grad_gl, hess_gl);

        // Both SDIRK (ns=5, non-stiffly-accurate) and DIRK (ns=10, stiffly accurate)
        // must match GAUSS_LEGENDRE on integrated cost, gradient, and Gauss-Newton Hessian.
        sim_collocation_type dirk_schemes[2] = {SDIRK, DIRK};
        int dirk_ns[2] = {5, 10};
        for (int k = 0; k < 2; ++k)
        {
            double cost_d = 0.0, grad_d[2], hess_d[4];
            cost_d = compute_integrated_cost(dirk_schemes[k], dirk_ns[k], 32, grad_d, hess_d);
            REQUIRE(std::fabs(cost_d - cost_gl) < 1e-3);
            REQUIRE(std::fabs(grad_d[0] - grad_gl[0]) < 3e-3);
            REQUIRE(std::fabs(grad_d[1] - grad_gl[1]) < 6e-3);
            REQUIRE(std::fabs(hess_d[0] - hess_gl[0]) < 6e-3);
            REQUIRE(std::fabs(hess_d[1] - hess_gl[1]) < 1.5e-2);
            REQUIRE(std::fabs(hess_d[2] - hess_gl[2]) < 1.5e-2);
            REQUIRE(std::fabs(hess_d[3] - hess_gl[3]) < 1.5e-2);
        }

        free(nls_y_fun_jac.ptr_ext_mem);
        free(ode_fun.ptr_ext_mem);
        free(ode_fun_jac.ptr_ext_mem);
        free(ode_jac.ptr_ext_mem);
        free(ode_hess.ptr_ext_mem);
    }
}  // END_TEST_CASE

