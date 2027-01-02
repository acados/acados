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

#include <iostream>
#include <string>
#include <vector>
#include <math.h>

#include "test/test_utils/eigen.h"
#include "catch/include/catch.hpp"
#include "blasfeo_d_aux_ext_dep.h"
#include "blasfeo_d_aux.h"
#include "blasfeo_d_blas.h"

// acados
#include "acados/sim/sim_common.h"
#include "acados/sim/sim_gnsf.h"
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


static void quadratic_f_lo_eval(void *fun, ext_fun_arg_t *type_in, void **in,
                                ext_fun_arg_t *type_out, void **out)
{
    (void) fun;
    (void) type_in;
    blasfeo_dvec *u = (blasfeo_dvec *) in[3];
    double u0 = blasfeo_dvecex1(u, 0);

    blasfeo_dvec_args *val_arg = (blasfeo_dvec_args *) out[0];
    blasfeo_dmat_args *jac_arg = (blasfeo_dmat_args *) out[1];

    blasfeo_dvecin1(0.5 * u0 * u0, val_arg->x, val_arg->xi + 0);
    blasfeo_dvecin1(0.3 * u0 * u0, val_arg->x, val_arg->xi + 1);

    blasfeo_dgese(2, 1, 0.0, jac_arg->A, jac_arg->ai, jac_arg->aj);
    blasfeo_dgein1(1.0 * u0, jac_arg->A, jac_arg->ai + 0, jac_arg->aj + 0);
    blasfeo_dgein1(0.6 * u0, jac_arg->A, jac_arg->ai + 1, jac_arg->aj + 0);
}


TEST_CASE("gnsf_purely_linear_precompute_and_sensitivities", "[integrators]")
{
    sim_solver_plan_t plan;
    plan.sim_solver = GNSF;

    sim_config *config = sim_config_create(plan);
    void *dims = sim_dims_create(config);

    int nx = 2, nu = 2, nz = 1;
    int nx1 = 0, nz1 = 0, nout = 0, ny = 0, nuhat = 0;
    sim_dims_set(config, dims, "nx", &nx);
    sim_dims_set(config, dims, "nu", &nu);
    sim_dims_set(config, dims, "nz", &nz);
    sim_dims_set(config, dims, "nx1", &nx1);
    sim_dims_set(config, dims, "nz1", &nz1);
    sim_dims_set(config, dims, "nout", &nout);
    sim_dims_set(config, dims, "ny", &ny);
    sim_dims_set(config, dims, "nuhat", &nuhat);

    sim_opts *opts = (sim_opts *) sim_opts_create(config, dims);
    opts->ns = 3;
    opts->num_steps = 4;
    opts->sens_forw = true;
    opts->sens_adj = true;
    opts->sens_algebraic = true;
    opts->output_z = true;
    config->opts_update(config, dims, opts);

    sim_in *in = sim_in_create(config, dims);
    sim_out *out = sim_out_create(config, dims);
    sim_solver *solver = sim_solver_create(config, dims, opts, in);

    in->T = 0.1;
    gnsf_model *model = (gnsf_model *) in->model;
    double A_LO[6] = {-0.5, -0.1, 0.7, 0.2, -0.4, 0.3};
    double B_LO[6] = {0.3, 0.2, 0.25, -0.1, 0.5, -0.4};
    double E_LO[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    double c_LO[3] = {0.15, -0.08, 0.22};
    int ipiv_x[2] = {0, 1};
    int ipiv_z[1] = {0};

    model->auto_import_gnsf = false;
    model->nontrivial_f_LO = false;
    model->purely_linear = true;
    model->A_LO = A_LO;
    model->B_LO = B_LO;
    model->E_LO = E_LO;
    model->c_LO = c_LO;
    model->ipiv_x = ipiv_x;
    model->ipiv_z = ipiv_z;

    // Precompute must not mutate caller's S_forw or read S_forw/S_adj.
    double sentinel_S_forw[8] = {11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0};
    for (int i = 0; i < 8; i++) in->S_forw[i] = sentinel_S_forw[i];

    REQUIRE(config->precompute(config, in, out, opts, solver->mem, solver->work) == ACADOS_SUCCESS);
    for (int i = 0; i < 8; i++)
    {
        REQUIRE(in->S_forw[i] == Approx(sentinel_S_forw[i]).margin(1e-15));
    }

    double x0[2] = {0.4, -0.6};
    double u0[2] = {-0.2, 0.35};
    in->x = x0;
    in->u = u0;

    // First call with identity seed establishes the exact state-transition Jacobian.
    double id_seed[8] = {1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0};
    for (int i = 0; i < 8; i++) in->S_forw[i] = id_seed[i];
    double adj_id[4] = {1.0, 0.0, 0.0, 0.0};
    for (int i = 0; i < 4; i++) in->S_adj[i] = adj_id[i];
    in->identity_seed = false;
    REQUIRE(config->evaluate(config, in, out, opts, solver->mem, solver->work) == ACADOS_SUCCESS);

    double S_base[8];
    for (int i = 0; i < 8; i++) S_base[i] = out->S_forw[i];

    // Second call with a non-identity forward seed (nonzero dx0/dx and dx0/du)
    // and nonzero control adjoint seed.
    double custom_seed[8] = {2.0, 0.5, -0.3, 3.0, 0.4, -0.2, 0.1, 0.6};
    for (int i = 0; i < 8; i++) in->S_forw[i] = custom_seed[i];
    double custom_adj[4] = {0.7, -0.5, 1.5, -2.0};
    for (int i = 0; i < 4; i++) in->S_adj[i] = custom_adj[i];

    REQUIRE(config->evaluate(config, in, out, opts, solver->mem, solver->work) == ACADOS_SUCCESS);
    REQUIRE(out->info->ADtime == 0.0);
    REQUIRE(out->info->LAtime == 0.0);

    for (int row = 0; row < 2; row++)
    {
        for (int col = 0; col < 2; col++)
        {
            double expected_x = 0.0;
            for (int k = 0; k < 2; k++) expected_x += S_base[row + k * 2] * custom_seed[k + col * 2];
            REQUIRE(out->S_forw[row + col * 2] == Approx(expected_x).margin(1e-12));

            double expected_u = S_base[row + (col + 2) * 2];
            for (int k = 0; k < 2; k++)
                expected_u += S_base[row + k * 2] * custom_seed[k + (col + 2) * 2];
            REQUIRE(out->S_forw[row + (col + 2) * 2] == Approx(expected_u).margin(1e-12));
        }
    }
    for (int j = 0; j < 4; j++)
    {
        double expected = 0.0;
        for (int k = 0; k < 2; k++) expected += S_base[k + j * 2] * custom_adj[k];
        if (j >= 2) expected += custom_adj[j];
        REQUIRE(out->S_adj[j] == Approx(expected).margin(1e-12));
    }

    // Third call with a different forward seed verifies no stale S_forw_new accumulation.
    double custom_seed2[8] = {0.5, -1.0, 1.2, 0.8, -0.7, 0.9, 0.3, -0.4};
    for (int i = 0; i < 8; i++) in->S_forw[i] = custom_seed2[i];
    REQUIRE(config->evaluate(config, in, out, opts, solver->mem, solver->work) == ACADOS_SUCCESS);
    for (int row = 0; row < 2; row++)
    {
        for (int col = 0; col < 2; col++)
        {
            double expected_u = S_base[row + (col + 2) * 2];
            for (int k = 0; k < 2; k++)
                expected_u += S_base[row + k * 2] * custom_seed2[k + (col + 2) * 2];
            REQUIRE(out->S_forw[row + (col + 2) * 2] == Approx(expected_u).margin(1e-12));
        }
    }

    sim_config_destroy(config);
    sim_dims_destroy(dims);
    sim_opts_destroy(opts);
    sim_in_destroy(in);
    sim_out_destroy(out);
    sim_solver_destroy(solver);
}


TEST_CASE("gnsf_nontrivial_f_lo_without_nonlinear_states_adjoint", "[integrators]")
{
    sim_solver_plan_t plan;
    plan.sim_solver = GNSF;

    sim_config *config = sim_config_create(plan);
    void *dims = sim_dims_create(config);

    int nx = 2, nu = 1, nz = 0;
    int nx1 = 0, nz1 = 0, nout = 0, ny = 0, nuhat = 0;
    sim_dims_set(config, dims, "nx", &nx);
    sim_dims_set(config, dims, "nu", &nu);
    sim_dims_set(config, dims, "nz", &nz);
    sim_dims_set(config, dims, "nx1", &nx1);
    sim_dims_set(config, dims, "nz1", &nz1);
    sim_dims_set(config, dims, "nout", &nout);
    sim_dims_set(config, dims, "ny", &ny);
    sim_dims_set(config, dims, "nuhat", &nuhat);

    sim_opts *opts = (sim_opts *) sim_opts_create(config, dims);
    opts->ns = 3;
    opts->num_steps = 4;
    opts->sens_forw = true;
    opts->sens_adj = true;
    opts->output_z = false;
    opts->sens_algebraic = false;
    config->opts_update(config, dims, opts);

    sim_in *in = sim_in_create(config, dims);
    sim_out *out = sim_out_create(config, dims);
    void *raw_mem = calloc(1, config->memory_calculate_size(config, dims, opts));
    void *mem = config->memory_assign(config, dims, opts, raw_mem);
    size_t work_size = config->workspace_calculate_size(config, dims, opts);
    void *work = malloc(work_size);
    // Fill workspace with nonzero bytes so uninitialized J_r_x1u/res_val reads cannot pass silently.
    memset(work, 0x55, work_size);

    in->T = 0.2;
    in->identity_seed = true;
    gnsf_model *model = (gnsf_model *) in->model;
    double A_LO[4] = {-0.4, 0.0, 0.0, -0.2};
    double B_LO[2] = {0.0, 0.0};
    double E_LO[4] = {1.0, 0.0, 0.0, 1.0};
    double c_LO[2] = {0.0, 0.0};
    int ipiv_x[2] = {0, 1};
    external_function_generic f_lo_ext;
    f_lo_ext.evaluate = &quadratic_f_lo_eval;

    model->auto_import_gnsf = false;
    model->nontrivial_f_LO = true;
    model->purely_linear = false;
    model->A_LO = A_LO;
    model->B_LO = B_LO;
    model->E_LO = E_LO;
    model->c_LO = c_LO;
    model->ipiv_x = ipiv_x;
    model->f_lo_fun_jac_x1_x1dot_u_z = &f_lo_ext;

    REQUIRE(config->precompute(config, in, out, opts, mem, work) == ACADOS_SUCCESS);
    // Re-poison workspace before evaluate to catch uninitialized adjoint reads.
    memset(work, 0x55, work_size);

    double x0[2] = {0.5, -0.3};
    double u0[1] = {0.8};
    in->x = x0;
    in->u = u0;
    double seed_adj[3] = {0.6, -0.4, 0.0};
    for (int i = 0; i < 3; i++) in->S_adj[i] = seed_adj[i];

    REQUIRE(config->evaluate(config, in, out, opts, mem, work) == ACADOS_SUCCESS);

    // Check 3-stage Radau IIA (order 5) matches exact analytical solution closely.
    double T = in->T;
    double e0 = exp(-0.4 * T);
    double e1 = exp(-0.2 * T);
    double x_exact[2] = {
        x0[0] * e0 + (0.5 / 0.4) * (1.0 - e0) * u0[0] * u0[0],
        x0[1] * e1 + (0.3 / 0.2) * (1.0 - e1) * u0[0] * u0[0],
    };
    double S_adj_exact[3] = {
        seed_adj[0] * e0,
        seed_adj[1] * e1,
        seed_adj[0] * (1.0 / 0.4) * (1.0 - e0) * u0[0]
            + seed_adj[1] * (0.6 / 0.2) * (1.0 - e1) * u0[0],
    };

    for (int i = 0; i < 2; i++)
    {
        REQUIRE(out->xn[i] == Approx(x_exact[i]).margin(1e-6));
    }
    for (int i = 0; i < 3; i++)
    {
        REQUIRE(out->S_adj[i] == Approx(S_adj_exact[i]).margin(1e-6));
    }

    free(raw_mem);
    free(work);
    sim_config_destroy(config);
    sim_dims_destroy(dims);
    sim_opts_destroy(opts);
    sim_in_destroy(in);
    sim_out_destroy(out);
}
