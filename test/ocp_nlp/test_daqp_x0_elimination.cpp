/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

// PARTIAL_CONDENSING_DAQP with the initial state fixed by equality bounds (nbxe[0] = nx), as set up
// through the C interface, see https://github.com/acados/acados/issues/2100: the solution, also with
// binary inputs, must be the same as without the elimination of x0 (nbxe[0] = 0).

#ifdef ACADOS_WITH_DAQP

#include <cmath>
#include <vector>

#include "acados/ocp_nlp/ocp_nlp_common.h"
#include "acados/utils/external_function_generic.h"
#include "acados_c/ocp_nlp_interface.h"
#include "blasfeo_d_aux.h"
#include "catch/include/catch.hpp"

namespace
{

constexpr int kN = 6;
constexpr int kNx = 2;
constexpr int kNu = 1;
constexpr int kNy = 3;
constexpr int kNyE = 2;
constexpr double kUmin = -0.4;
constexpr double kUmax = 1.3;

size_t zero_workspace_req(void *)
{
    return 0;
}

void noop_set_workspace(void *, void *)
{
}

// x+ = A x + B u, A = [1 0.1; 0 1], B = [0.005; 0.1]
void eval_disc_dyn_fun_jac(void *, ext_fun_arg_t *, void **in, ext_fun_arg_t *, void **out)
{
    auto *x_in = static_cast<struct blasfeo_dvec_args *>(in[0]);
    auto *u_in = static_cast<struct blasfeo_dvec_args *>(in[1]);
    auto *fun_out = static_cast<struct blasfeo_dvec_args *>(out[0]);
    auto *jac_out = static_cast<struct blasfeo_dmat_args *>(out[1]);

    const double x0 = BLASFEO_DVECEL(x_in->x, x_in->xi + 0);
    const double x1 = BLASFEO_DVECEL(x_in->x, x_in->xi + 1);
    const double u0 = BLASFEO_DVECEL(u_in->x, u_in->xi + 0);

    BLASFEO_DVECEL(fun_out->x, fun_out->xi + 0) = x0 + 0.1 * x1 + 0.005 * u0;
    BLASFEO_DVECEL(fun_out->x, fun_out->xi + 1) = x1 + 0.1 * u0;

    // BAbt = [B'; A'], (nu + nx) x nx
    blasfeo_dgese(kNu + kNx, kNx, 0.0, jac_out->A, jac_out->ai, jac_out->aj);
    BLASFEO_DMATEL(jac_out->A, jac_out->ai + 0, jac_out->aj + 0) = 0.005;
    BLASFEO_DMATEL(jac_out->A, jac_out->ai + 0, jac_out->aj + 1) = 0.1;
    BLASFEO_DMATEL(jac_out->A, jac_out->ai + 1, jac_out->aj + 0) = 1.0;
    BLASFEO_DMATEL(jac_out->A, jac_out->ai + 2, jac_out->aj + 0) = 0.1;
    BLASFEO_DMATEL(jac_out->A, jac_out->ai + 2, jac_out->aj + 1) = 1.0;
}

struct Solution
{
    std::vector<double> x, u;
};

Solution solve(bool eliminate_x0, bool binary)
{
    external_function_generic dyn_fun{};
    dyn_fun.evaluate = &eval_disc_dyn_fun_jac;
    dyn_fun.get_external_workspace_requirement = &zero_workspace_req;
    dyn_fun.set_external_workspace = &noop_set_workspace;

    ocp_nlp_plan_t *plan = ocp_nlp_plan_create(kN);
    plan->nlp_solver = SQP_RTI;
    plan->ocp_qp_solver_plan.qp_solver = PARTIAL_CONDENSING_DAQP;
    plan->regularization = NO_REGULARIZE;
    for (int i = 0; i <= kN; i++)
    {
        plan->nlp_cost[i] = LINEAR_LS;
        plan->nlp_constraints[i] = BGH;
    }
    for (int i = 0; i < kN; i++)
        plan->nlp_dynamics[i] = DISCRETE_MODEL;

    ocp_nlp_config *config = ocp_nlp_config_create(*plan);
    ocp_nlp_dims *dims = ocp_nlp_dims_create(config);

    int nx[kN + 1], nu[kN + 1], nz[kN + 1], ns[kN + 1];
    for (int i = 0; i <= kN; i++)
    {
        nx[i] = kNx;
        nu[i] = i < kN ? kNu : 0;
        nz[i] = 0;
        ns[i] = 0;
    }
    ocp_nlp_dims_set_opt_vars(config, dims, "nx", nx);
    ocp_nlp_dims_set_opt_vars(config, dims, "nu", nu);
    ocp_nlp_dims_set_opt_vars(config, dims, "nz", nz);
    ocp_nlp_dims_set_opt_vars(config, dims, "ns", ns);
    for (int i = 0; i <= kN; i++)
    {
        int ny = i < kN ? kNy : kNyE;
        int nbu = i < kN ? kNu : 0;
        int nbx = i == 0 ? kNx : 0;
        int nbxe = (i == 0 && eliminate_x0) ? kNx : 0;
        ocp_nlp_dims_set_cost(config, dims, i, "ny", &ny);
        ocp_nlp_dims_set_constraints(config, dims, i, "nbu", &nbu);
        ocp_nlp_dims_set_constraints(config, dims, i, "nbx", &nbx);
        ocp_nlp_dims_set_constraints(config, dims, i, "nbxe", &nbxe);
    }

    ocp_nlp_in *nlp_in = ocp_nlp_in_create(config, dims);
    ocp_nlp_out *nlp_out = ocp_nlp_out_create(config, dims);

    // cost: W = diag(1, 0.1, 10), y_ref = [0, 0, 0.45]: the relaxed inputs are within their bounds
    double W[kNy * kNy] = {1.0, 0.0, 0.0, 0.0, 0.1, 0.0, 0.0, 0.0, 10.0};
    double Vx[kNy * kNx] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
    double Vu[kNy * kNu] = {0.0, 0.0, 1.0};
    double yref[kNy] = {0.0, 0.0, 0.45};
    double W_e[kNyE * kNyE] = {10.0, 0.0, 0.0, 1.0};
    double Vx_e[kNyE * kNx] = {1.0, 0.0, 0.0, 1.0};
    double yref_e[kNyE] = {0.0, 0.0};
    double scaling = 0.1;
    for (int i = 0; i < kN; i++)
    {
        ocp_nlp_dynamics_model_set(config, dims, nlp_in, i, "disc_dyn_fun_jac", &dyn_fun);
        ocp_nlp_cost_model_set(config, dims, nlp_in, i, "scaling", &scaling);
        ocp_nlp_cost_model_set(config, dims, nlp_in, i, "W", W);
        ocp_nlp_cost_model_set(config, dims, nlp_in, i, "Vx", Vx);
        ocp_nlp_cost_model_set(config, dims, nlp_in, i, "Vu", Vu);
        ocp_nlp_cost_model_set(config, dims, nlp_in, i, "yref", yref);
    }
    ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "W", W_e);
    ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "Vx", Vx_e);
    ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "yref", yref_e);

    // constraints: x(0) = x0, u in [kUmin, kUmax]
    int idxbx0[kNx] = {0, 1};
    double x0[kNx] = {0.3, -0.15};
    ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, 0, "idxbx", idxbx0);
    ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, 0, "lbx", x0);
    ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, 0, "ubx", x0);
    if (eliminate_x0)
        ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, 0, "idxbxe", idxbx0);
    int idxbu[kNu] = {0};
    double lbu[kNu] = {kUmin}, ubu[kNu] = {kUmax};
    for (int i = 0; i < kN; i++)
    {
        ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, i, "idxbu", idxbu);
        ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, i, "lbu", lbu);
        ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, i, "ubu", ubu);
    }

    void *opts = ocp_nlp_solver_opts_create(config, dims);
    int cond_N = kN;
    ocp_nlp_solver_opts_set(config, opts, "qp_cond_N", &cond_N);
    if (binary)
    {
        // one flag per constraint of the QP, [bu, bx] at each stage: the inputs are binary
        std::vector<int> qp_binary;
        for (int i = 0; i <= kN; i++)
        {
            for (int j = 0; j < nu[i]; j++)
                qp_binary.push_back(1);
            for (int j = 0; j < (i == 0 ? kNx : 0); j++)
                qp_binary.push_back(0);
        }
        ocp_nlp_solver_opts_set(config, opts, "qp_binary", qp_binary.data());
    }

    ocp_nlp_solver *solver = ocp_nlp_solver_create(config, dims, opts, nlp_in);
    REQUIRE(ocp_nlp_precompute(solver, nlp_in, nlp_out) == ACADOS_SUCCESS);
    REQUIRE(ocp_nlp_solve(solver, nlp_in, nlp_out) == ACADOS_SUCCESS);

    Solution sol;
    for (int i = 0; i <= kN; i++)
    {
        double x[kNx], u[kNu];
        ocp_nlp_out_get(config, dims, nlp_out, i, "x", x);
        sol.x.insert(sol.x.end(), x, x + kNx);
        if (i < kN)
        {
            ocp_nlp_out_get(config, dims, nlp_out, i, "u", u);
            sol.u.insert(sol.u.end(), u, u + kNu);
        }
    }

    ocp_nlp_solver_destroy(solver);
    ocp_nlp_solver_opts_destroy(opts);
    ocp_nlp_out_destroy(nlp_out);
    ocp_nlp_in_destroy(nlp_in);
    ocp_nlp_dims_destroy(dims);
    ocp_nlp_config_destroy(config);
    ocp_nlp_plan_destroy(plan);
    return sol;
}

void check_same(const Solution &a, const Solution &b)
{
    REQUIRE(a.x.size() == b.x.size());
    REQUIRE(a.u.size() == b.u.size());
    for (size_t i = 0; i < a.x.size(); i++)
        CHECK(a.x[i] == Approx(b.x[i]).margin(1e-8));
    for (size_t i = 0; i < a.u.size(); i++)
        CHECK(a.u[i] == Approx(b.u[i]).margin(1e-8));
}

}  // namespace

TEST_CASE("PARTIAL_CONDENSING_DAQP with x0 eliminated (nbxe[0] = nx)", "[daqp_x0_elimination]")
{
    SECTION("continuous inputs")
    {
        Solution eliminated = solve(true, false);
        Solution reference = solve(false, false);
        check_same(eliminated, reference);
        CHECK(eliminated.x[0] == Approx(0.3).margin(1e-10));
        CHECK(eliminated.x[1] == Approx(-0.15).margin(1e-10));
    }

    SECTION("binary inputs")
    {
        Solution eliminated = solve(true, true);
        Solution reference = solve(false, true);
        check_same(eliminated, reference);
        // every input is at one of its bounds, and the relaxed problem has inputs within the bounds
        for (double u : eliminated.u)
            CHECK((std::abs(u - kUmin) < 1e-8 || std::abs(u - kUmax) < 1e-8));
        Solution relaxed = solve(true, false);
        int interior = 0;
        for (double u : relaxed.u)
            interior += (u > kUmin + 1e-3 && u < kUmax - 1e-3);
        CHECK(interior >= 3);
    }
}

#endif  // ACADOS_WITH_DAQP
