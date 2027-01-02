/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */


#include <iostream>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include "catch/include/catch.hpp"

#include "acados_c/dense_qp_interface.h"
#include "blasfeo_d_aux.h"

using std::vector;


struct dense_qp_data
{
    int nv, ne, nb, ng, ns;
    vector<double> H, g, A, b;
    vector<int> idxb;
    vector<double> d_lb, d_ub, C, d_lg, d_ug;
    vector<int> idxs;
    vector<double> Zl, Zu, zl, zu, d_ls, d_us;
};


struct dense_qp_result
{
    int status;
    vector<double> v, pi;
    double res[4];
};


static dense_qp_result solve_dense_qp(dense_qp_solver_t solver_type, dense_qp_data &qp)
{
    dense_qp_solver_plan plan;
    plan.qp_solver = solver_type;
    qp_solver_config *config = dense_qp_config_create(&plan);

    dense_qp_dims *dims = dense_qp_dims_create();
    d_dense_qp_dim_set_all(qp.nv, qp.ne, qp.nb, qp.ng, qp.ns, dims);

    dense_qp_in *qp_in = dense_qp_in_create(config, dims);
    d_dense_qp_set_all(qp.H.data(), qp.g.data(), qp.A.data(), qp.b.data(), qp.idxb.data(),
                       qp.d_lb.data(), qp.d_ub.data(), qp.C.data(), qp.d_lg.data(), qp.d_ug.data(),
                       qp.Zl.data(), qp.Zu.data(), qp.zl.data(), qp.zu.data(), qp.idxs.data(), NULL,
                       qp.d_ls.data(), qp.d_us.data(), qp_in);

    void *opts = dense_qp_opts_create(config, dims);
    dense_qp_out *qp_out = dense_qp_out_create(config, dims);
    dense_qp_solver *solver = dense_qp_create(config, dims, opts);

    dense_qp_result result;
    result.status = dense_qp_solve(solver, qp_in, qp_out);
    result.v.resize(qp.nv);
    result.pi.resize(qp.ne);
    d_dense_qp_sol_get_v(qp_out, result.v.data());
    d_dense_qp_sol_get_pi(qp_out, result.pi.data());
    dense_qp_inf_norm_residuals(dims, qp_in, qp_out, result.res);

    free(solver);
    free(qp_out);
    free(opts);
    free(qp_in);
    free(dims);
    free(config);

    return result;
}


// min 1/2 |v|^2  s.t.  v0 + v1 = 1  ->  v = (0.5, 0.5), pi = 0.5
static dense_qp_data equality_only_qp()
{
    dense_qp_data qp;
    qp.nv = 2;
    qp.ne = 1;
    qp.nb = 0;
    qp.ng = 0;
    qp.ns = 0;
    qp.H = {1.0, 0.0, 0.0, 1.0};
    qp.g = {0.0, 0.0};
    qp.A = {1.0, 1.0};
    qp.b = {1.0};
    return qp;
}


// min 1/2 |v|^2 - v2  s.t.  v0 + v1 = 1, 0.2 <= v0 - v1 <= 10, -10 <= v2 <= 0.5  ->  v = (0.6, 0.4, 0.5), pi = 0.5
static dense_qp_data equality_bound_general_qp()
{
    dense_qp_data qp;
    qp.nv = 3;
    qp.ne = 1;
    qp.nb = 1;
    qp.ng = 1;
    qp.ns = 0;
    qp.H = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    qp.g = {0.0, 0.0, -1.0};
    qp.A = {1.0, 1.0, 0.0};
    qp.b = {1.0};
    qp.idxb = {2};
    qp.d_lb = {-10.0};
    qp.d_ub = {0.5};
    qp.C = {1.0, -1.0, 0.0};
    qp.d_lg = {0.2};
    qp.d_ug = {10.0};
    return qp;
}


// soft general constraint with 1/2 * 100 * s^2  ->  s = 0.1 / 100.5, v0 - v1 = 0.2 - s, pi = 0.5
static dense_qp_data equality_soft_general_qp()
{
    dense_qp_data qp = equality_bound_general_qp();
    qp.ns = 1;
    qp.idxs = {qp.nb + 0};
    qp.Zl = {100.0};
    qp.Zu = {100.0};
    qp.zl = {0.0};
    qp.zu = {0.0};
    qp.d_ls = {0.0};
    qp.d_us = {0.0};
    return qp;
}


// without the equality constraint  ->  v0 = -v1 = (0.2 - s) / 2, v2 = 0.5
static dense_qp_data soft_general_qp()
{
    dense_qp_data qp = equality_soft_general_qp();
    qp.ne = 0;
    qp.A = {};
    qp.b = {};
    return qp;
}


TEST_CASE("dense QP solvers with equality and soft constraints", "[dense QP solvers]")
{
    vector<std::string> solver_names = {"HPIPM"};
    vector<dense_qp_solver_t> solver_types = {DENSE_QP_HPIPM};
#ifdef ACADOS_WITH_QPOASES
    solver_names.push_back("QPOASES");
    solver_types.push_back(DENSE_QP_QPOASES);
#endif
#ifdef ACADOS_WITH_DAQP
    solver_names.push_back("DAQP");
    solver_types.push_back(DENSE_QP_DAQP);
#endif

    const double tol = 1e-6;
    const double slack = 0.1 / 100.5;

    for (size_t ii = 0; ii < solver_types.size(); ii++)
    {
        SECTION(solver_names[ii] + ", equality constraints only")
        {
            dense_qp_data qp = equality_only_qp();
            dense_qp_result result = solve_dense_qp(solver_types[ii], qp);

            REQUIRE(result.status == 0);
            REQUIRE(std::fabs(result.v[0] - 0.5) <= tol);
            REQUIRE(std::fabs(result.v[1] - 0.5) <= tol);
            REQUIRE(std::fabs(result.pi[0] - 0.5) <= tol);
            for (int jj = 0; jj < 4; jj++)
                REQUIRE(result.res[jj] <= tol);
        }

        SECTION(solver_names[ii] + ", equality, bound and general constraints")
        {
            dense_qp_data qp = equality_bound_general_qp();
            dense_qp_result result = solve_dense_qp(solver_types[ii], qp);

            REQUIRE(result.status == 0);
            REQUIRE(std::fabs(result.v[0] - 0.6) <= tol);
            REQUIRE(std::fabs(result.v[1] - 0.4) <= tol);
            REQUIRE(std::fabs(result.v[2] - 0.5) <= tol);
            REQUIRE(std::fabs(result.pi[0] - 0.5) <= tol);
            for (int jj = 0; jj < 4; jj++)
                REQUIRE(result.res[jj] <= tol);
        }

        SECTION(solver_names[ii] + ", soft general constraint and a bound")
        {
            dense_qp_data qp = soft_general_qp();
            dense_qp_result result = solve_dense_qp(solver_types[ii], qp);

            REQUIRE(result.status == 0);
            REQUIRE(std::fabs(result.v[0] - (0.2 - slack) / 2.0) <= tol);
            REQUIRE(std::fabs(result.v[1] + (0.2 - slack) / 2.0) <= tol);
            REQUIRE(std::fabs(result.v[2] - 0.5) <= tol);
            for (int jj = 0; jj < 4; jj++)
                REQUIRE(result.res[jj] <= tol);
        }

        SECTION(solver_names[ii] + ", equality and soft general constraint")
        {
            dense_qp_data qp = equality_soft_general_qp();
            dense_qp_result result = solve_dense_qp(solver_types[ii], qp);

            REQUIRE(result.status == 0);
            REQUIRE(std::fabs(result.v[0] - (1.0 + 0.2 - slack) / 2.0) <= tol);
            REQUIRE(std::fabs(result.v[1] - (1.0 - 0.2 + slack) / 2.0) <= tol);
            REQUIRE(std::fabs(result.v[2] - 0.5) <= tol);
            REQUIRE(std::fabs(result.pi[0] - 0.5) <= tol);
            for (int jj = 0; jj < 4; jj++)
                REQUIRE(result.res[jj] <= tol);
        }
    }
}  // END_TEST_CASE


static void check_unstack_slacks_index_mapping(dense_qp_data &qp, const vector<int> *custom_idxs_rev = nullptr)
{
    dense_qp_solver_plan plan;
    plan.qp_solver = DENSE_QP_HPIPM;
    qp_solver_config *config = dense_qp_config_create(&plan);

    dense_qp_dims *dims = dense_qp_dims_create();
    d_dense_qp_dim_set_all(qp.nv, qp.ne, qp.nb, qp.ng, qp.ns, dims);

    dense_qp_in *qp_in = dense_qp_in_create(config, dims);
    d_dense_qp_set_all(qp.H.data(), qp.g.data(),
                       qp.ne > 0 ? qp.A.data() : nullptr,
                       qp.ne > 0 ? qp.b.data() : nullptr,
                       qp.nb > 0 ? qp.idxb.data() : nullptr,
                       qp.nb > 0 ? qp.d_lb.data() : nullptr,
                       qp.nb > 0 ? qp.d_ub.data() : nullptr,
                       qp.ng > 0 ? qp.C.data() : nullptr,
                       qp.ng > 0 ? qp.d_lg.data() : nullptr,
                       qp.ng > 0 ? qp.d_ug.data() : nullptr,
                       qp.ns > 0 ? qp.Zl.data() : nullptr,
                       qp.ns > 0 ? qp.Zu.data() : nullptr,
                       qp.ns > 0 ? qp.zl.data() : nullptr,
                       qp.ns > 0 ? qp.zu.data() : nullptr,
                       qp.ns > 0 ? qp.idxs.data() : nullptr,
                       nullptr,
                       qp.ns > 0 ? qp.d_ls.data() : nullptr,
                       qp.ns > 0 ? qp.d_us.data() : nullptr,
                       qp_in);

    if (custom_idxs_rev != nullptr)
    {
        for (int js = 0; js < qp.nb + qp.ng; js++)
            qp_in->idxs_rev[js] = (*custom_idxs_rev)[js];
    }

    // Build stacked dimensions and input using dense_qp_stack_slacks
    dense_qp_dims stacked_dims;
    dense_qp_stack_slacks_dims_from_idxs_rev(dims, qp_in->idxs_rev, &stacked_dims);

    dense_qp_in *qp_stacked = dense_qp_in_create(config, &stacked_dims);
    dense_qp_stack_slacks(qp_in, qp_stacked);

    // Independently derive expected stacked index for every output entry
    const int n_ineq = qp.nb + qp.ng;
    const int n_tot_ineq = 2 * n_ineq + 2 * qp.ns;
    vector<int> expected_lam_src(n_tot_ineq, -1);
    vector<bool> box_is_soft(qp.nb, false);
    int nsb = 0;
    int col_b = qp.ng;
    for (int js = 0; js < n_ineq; js++)
    {
        if (qp_in->idxs_rev[js] != -1 && js < qp.nb)
        {
            box_is_soft[js] = true;
            expected_lam_src[js] = stacked_dims.nb + col_b;
            expected_lam_src[n_ineq + js] = 2 * stacked_dims.nb + stacked_dims.ng + col_b;
            nsb++;
            col_b++;
        }
    }
    REQUIRE(stacked_dims.nv == qp.nv + 2 * qp.ns);
    REQUIRE(stacked_dims.ne == qp.ne);
    REQUIRE(stacked_dims.nb == qp.nb - nsb + 2 * qp.ns);
    REQUIRE(stacked_dims.ng == qp.ng + nsb);
    REQUIRE(stacked_dims.ns == 0);

    int k_nsb = 0;
    for (int js = 0; js < qp.nb; js++)
    {
        if (!box_is_soft[js])
        {
            expected_lam_src[js] = k_nsb;
            expected_lam_src[n_ineq + js] = stacked_dims.nb + stacked_dims.ng + k_nsb;
            k_nsb++;
        }
    }
    REQUIRE(k_nsb == qp.nb - nsb);
    for (int jg = 0; jg < qp.ng; jg++)
    {
        expected_lam_src[qp.nb + jg] = stacked_dims.nb + jg;
        expected_lam_src[2 * qp.nb + qp.ng + jg] = 2 * stacked_dims.nb + stacked_dims.ng + jg;
    }
    for (int ii = 0; ii < 2 * qp.ns; ii++)
    {
        expected_lam_src[2 * n_ineq + ii] = k_nsb + ii;
    }

    // Fill stacked_out with distinct markers, and unstacked_out with sentinel NaNs
    dense_qp_out *stacked_out = dense_qp_out_create(config, &stacked_dims);
    for (int ii = 0; ii < stacked_dims.nv; ii++)
        BLASFEO_DVECEL(stacked_out->v, ii) = 1000.0 + ii;
    for (int ii = 0; ii < stacked_dims.ne; ii++)
        BLASFEO_DVECEL(stacked_out->pi, ii) = 2000.0 + ii;
    for (int ii = 0; ii < 2 * (stacked_dims.nb + stacked_dims.ng); ii++)
    {
        BLASFEO_DVECEL(stacked_out->lam, ii) = 3000.0 + ii;
        BLASFEO_DVECEL(stacked_out->t, ii) = 4000.0 + ii;
    }

    dense_qp_out *unstacked_out = dense_qp_out_create(config, dims);
    blasfeo_dvecse(dims->nv + 2 * dims->ns, NAN, unstacked_out->v, 0);
    blasfeo_dvecse(dims->ne, NAN, unstacked_out->pi, 0);
    blasfeo_dvecse(n_tot_ineq, NAN, unstacked_out->lam, 0);
    blasfeo_dvecse(n_tot_ineq, NAN, unstacked_out->t, 0);

    dense_qp_unstack_slacks(stacked_out, qp_in, unstacked_out);

    for (int ii = 0; ii < dims->nv + 2 * dims->ns; ii++)
        REQUIRE(BLASFEO_DVECEL(unstacked_out->v, ii) == 1000.0 + ii);
    for (int ii = 0; ii < dims->ne; ii++)
        REQUIRE(BLASFEO_DVECEL(unstacked_out->pi, ii) == 2000.0 + ii);
    for (int ii = 0; ii < n_tot_ineq; ii++)
    {
        int src = expected_lam_src[ii];
        REQUIRE(src >= 0);
        REQUIRE(BLASFEO_DVECEL(unstacked_out->lam, ii) == 3000.0 + src);
        REQUIRE(BLASFEO_DVECEL(unstacked_out->t, ii) == 4000.0 + src);
    }

    free(unstacked_out);
    free(stacked_out);
    free(qp_stacked);
    free(qp_in);
    free(dims);
    free(config);
}


static void check_stack_solve_unstack_roundtrip(dense_qp_data &qp)
{
    const double tol = 1e-6;

    dense_qp_solver_plan plan;
    plan.qp_solver = DENSE_QP_HPIPM;
    qp_solver_config *config = dense_qp_config_create(&plan);

    dense_qp_dims *dims = dense_qp_dims_create();
    d_dense_qp_dim_set_all(qp.nv, qp.ne, qp.nb, qp.ng, qp.ns, dims);

    dense_qp_in *qp_in = dense_qp_in_create(config, dims);
    d_dense_qp_set_all(qp.H.data(), qp.g.data(),
                       qp.ne > 0 ? qp.A.data() : nullptr,
                       qp.ne > 0 ? qp.b.data() : nullptr,
                       qp.nb > 0 ? qp.idxb.data() : nullptr,
                       qp.nb > 0 ? qp.d_lb.data() : nullptr,
                       qp.nb > 0 ? qp.d_ub.data() : nullptr,
                       qp.ng > 0 ? qp.C.data() : nullptr,
                       qp.ng > 0 ? qp.d_lg.data() : nullptr,
                       qp.ng > 0 ? qp.d_ug.data() : nullptr,
                       qp.Zl.data(), qp.Zu.data(), qp.zl.data(), qp.zu.data(),
                       qp.idxs.data(), nullptr,
                       qp.d_ls.data(), qp.d_us.data(), qp_in);

    void *opts = dense_qp_opts_create(config, dims);
    dense_qp_out *ref_out = dense_qp_out_create(config, dims);
    dense_qp_solver *ref_solver = dense_qp_create(config, dims, opts);
    REQUIRE(dense_qp_solve(ref_solver, qp_in, ref_out) == ACADOS_SUCCESS);
    dense_qp_compute_t(qp_in, ref_out);

    dense_qp_dims stacked_dims;
    dense_qp_stack_slacks_dims_from_idxs_rev(dims, qp_in->idxs_rev, &stacked_dims);
    dense_qp_in *qp_stacked = dense_qp_in_create(config, &stacked_dims);
    dense_qp_stack_slacks(qp_in, qp_stacked);

    void *stacked_opts = dense_qp_opts_create(config, &stacked_dims);
    dense_qp_out *stacked_out = dense_qp_out_create(config, &stacked_dims);
    dense_qp_solver *stacked_solver = dense_qp_create(config, &stacked_dims, stacked_opts);
    REQUIRE(dense_qp_solve(stacked_solver, qp_stacked, stacked_out) == ACADOS_SUCCESS);
    dense_qp_compute_t(qp_stacked, stacked_out);

    dense_qp_out *unstacked_out = dense_qp_out_create(config, dims);
    blasfeo_dvecse(2 * (qp.nb + qp.ng + qp.ns), NAN, unstacked_out->lam, 0);
    blasfeo_dvecse(2 * (qp.nb + qp.ng + qp.ns), NAN, unstacked_out->t, 0);
    dense_qp_unstack_slacks(stacked_out, qp_in, unstacked_out);

    double res[4];
    dense_qp_inf_norm_residuals(dims, qp_in, unstacked_out, res);
    for (int jj = 0; jj < 4; jj++)
        REQUIRE(res[jj] <= tol);

    for (int ii = 0; ii < qp.nv + 2 * qp.ns; ii++)
        REQUIRE(std::fabs(BLASFEO_DVECEL(unstacked_out->v, ii) - BLASFEO_DVECEL(ref_out->v, ii)) <= tol);
    for (int ii = 0; ii < qp.ne; ii++)
        REQUIRE(std::fabs(BLASFEO_DVECEL(unstacked_out->pi, ii) - BLASFEO_DVECEL(ref_out->pi, ii)) <= tol);
    for (int ii = 0; ii < 2 * (qp.nb + qp.ng + qp.ns); ii++)
    {
        REQUIRE(std::fabs(BLASFEO_DVECEL(unstacked_out->lam, ii) - BLASFEO_DVECEL(ref_out->lam, ii)) <= tol);
        REQUIRE(std::fabs(BLASFEO_DVECEL(unstacked_out->t, ii) - BLASFEO_DVECEL(ref_out->t, ii)) <= tol);
    }

    free(unstacked_out);
    free(stacked_solver);
    free(stacked_out);
    free(stacked_opts);
    free(qp_stacked);
    free(ref_solver);
    free(ref_out);
    free(opts);
    free(qp_in);
    free(dims);
    free(config);
}


TEST_CASE("dense_qp_unstack_slacks", "[dense_qp_unstack_slacks]")
{
    SECTION("index mapping: mixed soft box, soft general, hard bounds, equality, and ng > nsb")
    {
        dense_qp_data qp;
        qp.nv = 4;
        qp.ne = 1;
        qp.nb = 3;
        qp.ng = 3;
        qp.ns = 3;
        qp.H = {2.0, 0.2, 0.0, 0.0,  0.2, 2.0, 0.1, 0.0,  0.0, 0.1, 2.0, 0.3,  0.0, 0.0, 0.3, 2.0};
        qp.g = {-3.0, -4.0, 2.5, 3.0};
        qp.A = {1.0, 1.0, 1.0, 1.0};
        qp.b = {2.0};
        qp.idxb = {0, 1, 2};
        qp.d_lb = {-1.0, 0.7, -2.0};
        qp.d_ub = {0.8, 2.0, 1.0};
        qp.C = {0.5, 1.0, 0.0,  1.0, 0.0, 0.5,  0.0, 1.0, -0.5,  0.5, -0.5, 1.0};
        qp.d_lg = {1.5, -1.0, -5.0};
        qp.d_ug = {5.0, 2.0, -1.0};
        qp.idxs = {1, qp.nb + 0, qp.nb + 2};
        qp.Zl = {20.0, 15.0, 10.0};
        qp.Zu = {25.0, 12.0, 10.0};
        qp.zl = {1.0, 0.5, 0.2};
        qp.zu = {0.5, 0.3, 0.4};
        qp.d_ls = {0.0, 0.0, 0.0};
        qp.d_us = {0.0, 0.0, 0.0};

        check_unstack_slacks_index_mapping(qp);

        // Non-monotonic idxs_rev ordering
        vector<int> custom_idxs_rev(qp.nb + qp.ng, -1);
        custom_idxs_rev[qp.nb + 2] = 0;
        custom_idxs_rev[1] = 1;
        custom_idxs_rev[qp.nb + 0] = 2;
        check_unstack_slacks_index_mapping(qp, &custom_idxs_rev);
    }

    SECTION("index mapping: all box constraints softened (k_nsb == 0)")
    {
        dense_qp_data qp;
        qp.nv = 2;
        qp.ne = 0;
        qp.nb = 2;
        qp.ng = 1;
        qp.ns = 2;
        qp.H = {2.0, 0.0, 0.0, 2.0};
        qp.g = {-3.0, 2.0};
        qp.idxb = {0, 1};
        qp.d_lb = {0.5, -1.0};
        qp.d_ub = {1.0, 0.4};
        qp.C = {1.0, -1.0};
        qp.d_lg = {0.3};
        qp.d_ug = {2.0};
        qp.idxs = {0, 1};
        qp.Zl = {10.0, 10.0};
        qp.Zu = {10.0, 10.0};
        qp.zl = {0.5, 0.5};
        qp.zu = {0.2, 0.2};
        qp.d_ls = {0.0, 0.0};
        qp.d_us = {0.0, 0.0};

        check_unstack_slacks_index_mapping(qp);
    }

    SECTION("index mapping: box-only constraints (ng == 0) and general-only soft constraints (nb == 0)")
    {
        dense_qp_data box_only;
        box_only.nv = 2;
        box_only.ne = 1;
        box_only.nb = 2;
        box_only.ng = 0;
        box_only.ns = 2;
        box_only.H = {2.0, 0.0, 0.0, 2.0};
        box_only.g = {-3.0, 3.0};
        box_only.A = {1.0, 1.0};
        box_only.b = {1.0};
        box_only.idxb = {0, 1};
        box_only.d_lb = {0.5, -2.0};
        box_only.d_ub = {2.0, 0.4};
        box_only.idxs = {0, 1};
        box_only.Zl = {10.0, 12.0};
        box_only.Zu = {14.0, 10.0};
        box_only.zl = {0.5, 0.3};
        box_only.zu = {0.2, 0.4};
        box_only.d_ls = {0.0, 0.0};
        box_only.d_us = {0.0, 0.0};
        check_unstack_slacks_index_mapping(box_only);

        dense_qp_data gen_only;
        gen_only.nv = 2;
        gen_only.ne = 0;
        gen_only.nb = 0;
        gen_only.ng = 2;
        gen_only.ns = 2;
        gen_only.H = {2.0, 0.0, 0.0, 2.0};
        gen_only.g = {-3.0, 3.0};
        gen_only.C = {1.0, 0.0, 0.0, 1.0};
        gen_only.d_lg = {0.5, -2.0};
        gen_only.d_ug = {2.0, 0.4};
        gen_only.idxs = {0, 1};
        gen_only.Zl = {10.0, 12.0};
        gen_only.Zu = {14.0, 10.0};
        gen_only.zl = {0.5, 0.3};
        gen_only.zu = {0.2, 0.4};
        gen_only.d_ls = {0.0, 0.0};
        gen_only.d_us = {0.0, 0.0};
        check_unstack_slacks_index_mapping(gen_only);
    }

    SECTION("index mapping: no soft constraints (ns == 0)")
    {
        dense_qp_data qp = equality_bound_general_qp();
        check_unstack_slacks_index_mapping(qp);

        dense_qp_data eq_only = equality_only_qp();
        check_unstack_slacks_index_mapping(eq_only);
    }

    SECTION("end-to-end HPIPM solve: active hard box/general constraints and inactive soft constraints")
    {
        dense_qp_data qp;
        qp.nv = 4;
        qp.ne = 1;
        qp.nb = 2;
        qp.ng = 3;
        qp.ns = 3;
        qp.H = {2.0, 0.2, 0.0, 0.0,  0.2, 2.0, 0.1, 0.0,  0.0, 0.1, 2.0, 0.3,  0.0, 0.0, 0.3, 2.0};
        qp.g = {-3.0, -4.0, 2.5, 3.0};
        qp.A = {1.0, 1.0, 1.0, 1.0};
        qp.b = {2.0};
        // Active hard box constraint on v[0]; inactive soft box constraint on v[1]
        qp.idxb = {0, 1};
        qp.d_lb = {-1.0, -10.0};
        qp.d_ub = {0.8, 10.0};
        // Active hard general constraint g0; inactive soft general constraints g1, g2
        qp.C = {0.5, 1.0, 0.0,  1.0, 0.0, 0.5,  0.0, 1.0, -0.5,  0.5, -0.5, 1.0};
        qp.d_lg = {1.5, -10.0, -10.0};
        qp.d_ug = {5.0, 10.0, 10.0};
        qp.idxs = {1, qp.nb + 1, qp.nb + 2};
        qp.Zl = {20.0, 15.0, 10.0};
        qp.Zu = {25.0, 12.0, 10.0};
        qp.zl = {1.0, 0.5, 0.2};
        qp.zu = {0.5, 0.3, 0.4};
        qp.d_ls = {0.0, 0.0, 0.0};
        qp.d_us = {0.0, 0.0, 0.0};

        check_stack_solve_unstack_roundtrip(qp);
    }
}

