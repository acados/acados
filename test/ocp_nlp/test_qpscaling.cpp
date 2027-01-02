/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "catch/include/catch.hpp"
#include "blasfeo_d_aux.h"
#include "blasfeo_d_aux_ext_dep.h"
#include "blasfeo_d_blas.h"

#include "acados/ocp_qp/ocp_qp_common.h"
#include "acados/ocp_nlp/ocp_nlp_qpscaling.h"
#include "acados/utils/mem.h"
#include "acados/utils/types.h"
#include "interfaces/acados_c/ocp_qp_interface.h"

namespace
{

ocp_qp_xcond_solver_dims *make_xcond_dims(ocp_qp_xcond_solver_config *config, int N,
                                          const int *nx, const int *nu,
                                          const int *nb, const int *ng, const int *ns)
{
    acados_size_t size = ocp_qp_xcond_solver_dims_calculate_size(config, N);
    void *raw = calloc(1, size);
    ocp_qp_xcond_solver_dims *dims = ocp_qp_xcond_solver_dims_assign(config, N, raw);
    int zero = 0;
    for (int i = 0; i <= N; i++)
    {
        ocp_qp_xcond_solver_dims_set(config, dims, i, "nx", const_cast<int *>(&nx[i]));
        ocp_qp_xcond_solver_dims_set(config, dims, i, "nu", const_cast<int *>(&nu[i]));
        ocp_qp_xcond_solver_dims_set(config, dims, i, "nbx", &zero);
        ocp_qp_xcond_solver_dims_set(config, dims, i, "nbu", &zero);
        ocp_qp_xcond_solver_dims_set(config, dims, i, "ng", const_cast<int *>(&ng[i]));
        ocp_qp_xcond_solver_dims_set(config, dims, i, "ns", const_cast<int *>(&ns[i]));
    }
    return dims;
}

ocp_nlp_qpscaling_dims *alloc_qpscaling_dims(int N)
{
    void *raw = calloc(1, ocp_nlp_qpscaling_dims_calculate_size(N));
    return ocp_nlp_qpscaling_dims_assign(N, raw);
}

ocp_nlp_qpscaling_opts *alloc_qpscaling_opts(ocp_nlp_qpscaling_dims *dims)
{
    void *raw = calloc(1, ocp_nlp_qpscaling_opts_calculate_size());
    ocp_nlp_qpscaling_opts *opts = (ocp_nlp_qpscaling_opts *) ocp_nlp_qpscaling_opts_assign(raw);
    ocp_nlp_qpscaling_opts_initialize_default(dims, opts);
    return opts;
}

ocp_nlp_qpscaling_memory *alloc_qpscaling_mem(ocp_nlp_qpscaling_dims *dims,
                                              ocp_nlp_qpscaling_opts *opts,
                                              ocp_qp_dims *orig_qp_dim)
{
    void *raw = calloc(1, ocp_nlp_qpscaling_memory_calculate_size(dims, opts, orig_qp_dim));
    return (ocp_nlp_qpscaling_memory *) ocp_nlp_qpscaling_memory_assign(dims, opts, orig_qp_dim, raw);
}

}  // namespace

TEST_CASE("qpscaling_zero_gradient_and_zero_hessian", "[qpscaling]")
{
    int N = 1;
    int nx[2] = {1, 1};
    int nu[2] = {1, 0};
    int nb[2] = {0, 0};
    int ng[2] = {0, 0};
    int ns[2] = {0, 0};

    ocp_qp_solver_plan_t plan;
    plan.qp_solver = PARTIAL_CONDENSING_HPIPM;
    ocp_qp_xcond_solver_config *config = ocp_qp_xcond_solver_config_create(plan);
    ocp_qp_xcond_solver_dims *xdims = make_xcond_dims(config, N, nx, nu, nb, ng, ns);
    ocp_qp_in *qp_in = ocp_qp_in_create(xdims->orig_dims);

    ocp_nlp_qpscaling_dims *qps_dims = alloc_qpscaling_dims(N);
    ocp_nlp_qpscaling_opts *qps_opts = alloc_qpscaling_opts(qps_dims);
    qps_opts->scale_qp_objective = OBJECTIVE_GERSHGORIN;
    qps_opts->scale_qp_constraints = NO_CONSTRAINT_SCALING;
    qps_opts->ub_max_abs_eig = 1e5;
    qps_opts->lb_norm_inf_grad_obj = 1e-4;
    ocp_nlp_qpscaling_memory *qps_mem = alloc_qpscaling_mem(qps_dims, qps_opts, xdims->orig_dims);

    SECTION("zero_gradient_with_unit_hessian_does_not_blow_up_obj_factor")
    {
        BLASFEO_DMATEL(qp_in->RSQrq + 0, 0, 0) = 1.0;
        BLASFEO_DMATEL(qp_in->RSQrq + 0, 1, 1) = 1.0;
        BLASFEO_DMATEL(qp_in->RSQrq + 1, 0, 0) = 1.0;

        ocp_nlp_qpscaling_scale_qp(qps_dims, qps_opts, qps_mem, qp_in);

        double obj_factor = 0.0;
        int status = -1;
        ocp_nlp_qpscaling_memory_get(qps_dims, qps_mem, "obj", 0, &obj_factor);
        ocp_nlp_qpscaling_memory_get(qps_dims, qps_mem, "status", 0, &status);

        REQUIRE(std::isfinite(obj_factor));
        REQUIRE(obj_factor == Approx(1.0).margin(1e-12));
        REQUIRE(status == ACADOS_SUCCESS);
    }

    SECTION("purely_linear_objective_small_gradient_no_div_by_zero")
    {
        BLASFEO_DVECEL(qp_in->rqz + 0, 0) = 1e-6;

        ocp_nlp_qpscaling_scale_qp(qps_dims, qps_opts, qps_mem, qp_in);

        double obj_factor = 0.0;
        int status = -1;
        ocp_nlp_qpscaling_memory_get(qps_dims, qps_mem, "obj", 0, &obj_factor);
        ocp_nlp_qpscaling_memory_get(qps_dims, qps_mem, "status", 0, &status);

        REQUIRE(std::isfinite(obj_factor));
        REQUIRE(obj_factor == Approx(1e2).margin(1e-9));
        REQUIRE(status == ACADOS_QPSCALING_BOUNDS_NOT_SATISFIED);
    }

    SECTION("purely_linear_objective_normal_gradient")
    {
        BLASFEO_DVECEL(qp_in->rqz + 0, 0) = 1.0;

        ocp_nlp_qpscaling_scale_qp(qps_dims, qps_opts, qps_mem, qp_in);

        double obj_factor = 0.0;
        int status = -1;
        ocp_nlp_qpscaling_memory_get(qps_dims, qps_mem, "obj", 0, &obj_factor);
        ocp_nlp_qpscaling_memory_get(qps_dims, qps_mem, "status", 0, &status);

        REQUIRE(std::isfinite(obj_factor));
        REQUIRE(obj_factor == Approx(1.0).margin(1e-12));
        REQUIRE(status == ACADOS_SUCCESS);
    }

    free(qps_mem);
    free(qps_opts);
    free(qps_dims);
    free(qp_in);
    free(xdims);
    ocp_qp_xcond_solver_config_free(config);
}

TEST_CASE("qpscaling_min_constraint_scaling_includes_terminal_stage", "[qpscaling]")
{
    int N = 2;
    int nx[3] = {1, 1, 1};
    int nu[3] = {1, 1, 0};
    int nb[3] = {0, 0, 0};
    int ng[3] = {1, 1, 1};
    int ns[3] = {0, 0, 0};

    ocp_qp_solver_plan_t plan;
    plan.qp_solver = PARTIAL_CONDENSING_HPIPM;
    ocp_qp_xcond_solver_config *config = ocp_qp_xcond_solver_config_create(plan);
    ocp_qp_xcond_solver_dims *xdims = make_xcond_dims(config, N, nx, nu, nb, ng, ns);
    ocp_qp_in *qp_in = ocp_qp_in_create(xdims->orig_dims);

    ocp_nlp_qpscaling_dims *qps_dims = alloc_qpscaling_dims(N);
    ocp_nlp_qpscaling_opts *qps_opts = alloc_qpscaling_opts(qps_dims);
    qps_opts->scale_qp_objective = NO_OBJECTIVE_SCALING;
    qps_opts->scale_qp_constraints = INF_NORM;
    ocp_nlp_qpscaling_memory *qps_mem = alloc_qpscaling_mem(qps_dims, qps_opts, xdims->orig_dims);

    for (int i = 0; i < 2; i++)
    {
        BLASFEO_DMATEL(qp_in->DCt + i, 0, 0) = 1.0;
        BLASFEO_DVECEL(qp_in->d + i, 0) = 10.0;
        BLASFEO_DVECEL(qp_in->d + i, 1) = 10.0;
    }
    // Terminal stage N = 2 has row norm 1e4 -> scaling 1e-4.
    BLASFEO_DMATEL(qp_in->DCt + 2, 0, 0) = 1e4;
    BLASFEO_DVECEL(qp_in->d + 2, 0) = 1e3;
    BLASFEO_DVECEL(qp_in->d + 2, 1) = 1e3;

    ocp_nlp_qpscaling_scale_qp(qps_dims, qps_opts, qps_mem, qp_in);

    double min_scaling = 0.0;
    ocp_nlp_qpscaling_memory_get(qps_dims, qps_mem, "min_constraint_scaling", 0, &min_scaling);
    REQUIRE(min_scaling == Approx(1e-4).margin(1e-15));

    free(qps_mem);
    free(qps_opts);
    free(qps_dims);
    free(qp_in);
    free(xdims);
    ocp_qp_xcond_solver_config_free(config);
}

TEST_CASE("qpscaling_shared_slacks_equivalence", "[qpscaling]")
{
    int N = 1;
    int nx[2] = {1, 1};
    int nu[2] = {1, 0};
    int nb[2] = {0, 0};
    int ng[2] = {2, 2};
    int ns[2] = {1, 1};

    ocp_qp_solver_plan_t plan;
    plan.qp_solver = PARTIAL_CONDENSING_HPIPM;
    ocp_qp_xcond_solver_config *config = ocp_qp_xcond_solver_config_create(plan);
    ocp_qp_xcond_solver_dims *xdims = make_xcond_dims(config, N, nx, nu, nb, ng, ns);
    ocp_qp_xcond_solver_opts *opts = (ocp_qp_xcond_solver_opts *) ocp_qp_xcond_solver_opts_create(config, xdims);
    ocp_qp_solver *qp_solver = ocp_qp_create(config, xdims, opts);

    ocp_qp_in *qp_in = ocp_qp_in_create(xdims->orig_dims);
    ocp_qp_out *qp_out = ocp_qp_out_create(xdims->orig_dims);
    ocp_qp_out *qp_out_ref = ocp_qp_out_create(xdims->orig_dims);

    // Stage 0: two general constraints with different norms/bounds sharing slack 0
    BLASFEO_DMATEL(qp_in->RSQrq + 0, 0, 0) = 1.0;
    BLASFEO_DMATEL(qp_in->RSQrq + 0, 1, 1) = 1.0;
    BLASFEO_DVECEL(qp_in->rqz + 0, 0) = 2.0;
    BLASFEO_DVECEL(qp_in->rqz + 0, 1) = 0.5;
    BLASFEO_DVECEL(qp_in->rqz + 0, 2) = 1.0;
    BLASFEO_DVECEL(qp_in->rqz + 0, 3) = 1.0;
    BLASFEO_DVECEL(qp_in->Z + 0, 0) = 1.0;
    BLASFEO_DVECEL(qp_in->Z + 0, 1) = 1.0;

    BLASFEO_DMATEL(qp_in->BAbt + 0, 0, 0) = 0.5;
    BLASFEO_DMATEL(qp_in->BAbt + 0, 1, 0) = 0.4;
    BLASFEO_DVECEL(qp_in->b + 0, 0) = 0.2;

    BLASFEO_DMATEL(qp_in->DCt + 0, 0, 0) = 10.0;
    BLASFEO_DMATEL(qp_in->DCt + 0, 1, 0) = 5.0;
    BLASFEO_DMATEL(qp_in->DCt + 0, 0, 1) = -50.0;
    BLASFEO_DMATEL(qp_in->DCt + 0, 1, 1) = -25.0;
    // One-sided upper bounds (g <= d_ub + s), lower bounds inactive via d_mask = 0
    BLASFEO_DVECEL(qp_in->d + 0, 0) = -1e8;
    BLASFEO_DVECEL(qp_in->d + 0, 1) = -1e8;
    BLASFEO_DVECEL(qp_in->d + 0, 2) = 1e3;
    BLASFEO_DVECEL(qp_in->d + 0, 3) = 5e3;
    BLASFEO_DVECEL(qp_in->d_mask + 0, 0) = 0.0;
    BLASFEO_DVECEL(qp_in->d_mask + 0, 1) = 0.0;
    BLASFEO_DVECEL(qp_in->d_mask + 0, 2) = 1.0;
    BLASFEO_DVECEL(qp_in->d_mask + 0, 3) = 1.0;
    qp_in->idxs_rev[0][0] = 0;
    qp_in->idxs_rev[0][1] = 0;
    BLASFEO_DVECEL(qp_in->d + 0, 4) = 0.0;
    BLASFEO_DVECEL(qp_in->d + 0, 5) = 1e3;

    // Stage 1 (terminal): two general constraints sharing slack 0
    BLASFEO_DMATEL(qp_in->RSQrq + 1, 0, 0) = 1.0;
    BLASFEO_DVECEL(qp_in->rqz + 1, 0) = 3.0;
    BLASFEO_DVECEL(qp_in->rqz + 1, 1) = 2.0;
    BLASFEO_DVECEL(qp_in->rqz + 1, 2) = 2.0;
    BLASFEO_DVECEL(qp_in->Z + 1, 0) = 1.0;
    BLASFEO_DVECEL(qp_in->Z + 1, 1) = 1.0;

    BLASFEO_DMATEL(qp_in->DCt + 1, 0, 0) = 20.0;
    BLASFEO_DMATEL(qp_in->DCt + 1, 0, 1) = -100.0;
    BLASFEO_DVECEL(qp_in->d + 1, 0) = -1e8;
    BLASFEO_DVECEL(qp_in->d + 1, 1) = -1e8;
    BLASFEO_DVECEL(qp_in->d + 1, 2) = 2e3;
    BLASFEO_DVECEL(qp_in->d + 1, 3) = 5e3;
    BLASFEO_DVECEL(qp_in->d_mask + 1, 0) = 0.0;
    BLASFEO_DVECEL(qp_in->d_mask + 1, 1) = 0.0;
    BLASFEO_DVECEL(qp_in->d_mask + 1, 2) = 1.0;
    BLASFEO_DVECEL(qp_in->d_mask + 1, 3) = 1.0;
    qp_in->idxs_rev[1][0] = 0;
    qp_in->idxs_rev[1][1] = 0;
    BLASFEO_DVECEL(qp_in->d + 1, 4) = 0.0;
    BLASFEO_DVECEL(qp_in->d + 1, 5) = 5e3;

    // 1. Solve unscaled QP directly as reference.
    REQUIRE(ocp_qp_solve(qp_solver, qp_in, qp_out_ref) == ACADOS_SUCCESS);

    // 2. Solve with BOTH objective scaling and constraint scaling enabled.
    ocp_nlp_qpscaling_dims *qps_dims = alloc_qpscaling_dims(N);
    ocp_nlp_qpscaling_opts *qps_opts = alloc_qpscaling_opts(qps_dims);
    qps_opts->scale_qp_objective = OBJECTIVE_GERSHGORIN;
    qps_opts->scale_qp_constraints = INF_NORM;
    ocp_nlp_qpscaling_memory *qps_mem = alloc_qpscaling_mem(qps_dims, qps_opts, xdims->orig_dims);
    ocp_nlp_qpscaling_precompute(qps_dims, qps_opts, qps_mem, qp_in, qp_out);

    ocp_nlp_qpscaling_scale_qp(qps_dims, qps_opts, qps_mem, qp_in);

    // Constraints sharing the same slack must have identical scaling factors.
    for (int stage = 0; stage <= N; stage++)
    {
        double s[2] = {0.0, 0.0};
        blasfeo_unpack_dvec(2, qps_mem->constraints_scaling_vec + stage, 0, s, 1);
        REQUIRE(s[0] == Approx(s[1]).margin(1e-15));
        REQUIRE(s[0] < 1.0);
    }

    ocp_qp_in *scaled_in = NULL;
    ocp_qp_out *scaled_out = NULL;
    ocp_nlp_qpscaling_memory_get(qps_dims, qps_mem, "scaled_qp_in", 0, &scaled_in);
    ocp_nlp_qpscaling_memory_get(qps_dims, qps_mem, "scaled_qp_out", 0, &scaled_out);

    REQUIRE(ocp_qp_solve(qp_solver, scaled_in, scaled_out) == ACADOS_SUCCESS);

    ocp_nlp_qpscaling_rescale_solution(qps_dims, qps_opts, qps_mem, qp_in, qp_out);

    for (int i = 0; i <= N; i++)
    {
        int nux = nx[i] + nu[i] + 2 * ns[i];
        int nlam = 2 * (nb[i] + ng[i] + ns[i]);
        for (int k = 0; k < nux; k++)
        {
            double got = BLASFEO_DVECEL(qp_out->ux + i, k);
            double ref = BLASFEO_DVECEL(qp_out_ref->ux + i, k);
            REQUIRE(got == Approx(ref).margin(1e-7));
        }
        for (int k = 0; k < nlam; k++)
        {
            double got = BLASFEO_DVECEL(qp_out->lam + i, k);
            double ref = BLASFEO_DVECEL(qp_out_ref->lam + i, k);
            REQUIRE(got == Approx(ref).margin(1e-6));
        }
        if (i < N)
        {
            for (int k = 0; k < nx[i + 1]; k++)
            {
                double got = BLASFEO_DVECEL(qp_out->pi + i, k);
                double ref = BLASFEO_DVECEL(qp_out_ref->pi + i, k);
                REQUIRE(got == Approx(ref).margin(1e-6));
            }
        }
    }

    free(qps_mem);
    free(qps_opts);
    free(qps_dims);
    free(qp_out_ref);
    free(qp_out);
    free(qp_in);
    ocp_qp_solver_destroy(qp_solver);
    free(opts);
    free(xdims);
    ocp_qp_xcond_solver_config_free(config);
}
