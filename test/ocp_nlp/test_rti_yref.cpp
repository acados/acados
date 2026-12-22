/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#include <cmath>
#include <cstdlib>
#include <vector>

#include "acados/ocp_nlp/ocp_nlp_common.h"
#include "acados/ocp_nlp/ocp_nlp_cost_conl.h"
#include "acados/ocp_nlp/ocp_nlp_cost_ls.h"
#include "acados/ocp_nlp/ocp_nlp_cost_nls.h"
#include "acados/ocp_nlp/ocp_nlp_sqp_rti.h"
#include "acados/utils/external_function_generic.h"
#include "acados_c/ocp_nlp_interface.h"
#include "blasfeo_d_aux.h"
#include "blasfeo_d_aux_ext_dep.h"
#include "catch/include/catch.hpp"

namespace
{

constexpr int kN = 5;
constexpr int kNx = 2;
constexpr int kNu = 1;
constexpr int kNy = 3;
constexpr int kNyE = 2;
constexpr double kDt = 0.2;

size_t zero_workspace_req(void *)
{
    return 0;
}

void noop_set_workspace(void *, void *)
{
}

// Discrete dynamics:
//   x0_{k+1} = x0_k + dt * x1_k
//   x1_{k+1} = x1_k + dt * (u_k - 0.1 * sin(x0_k))
void eval_disc_dyn_fun_jac(void *, ext_fun_arg_t *, void **in, ext_fun_arg_t *, void **out)
{
    auto *x_in = static_cast<struct blasfeo_dvec_args *>(in[0]);
    auto *u_in = static_cast<struct blasfeo_dvec_args *>(in[1]);
    auto *fun_out = static_cast<struct blasfeo_dvec_args *>(out[0]);
    auto *jac_out = static_cast<struct blasfeo_dmat_args *>(out[1]);

    const double x0 = BLASFEO_DVECEL(x_in->x, x_in->xi + 0);
    const double x1 = BLASFEO_DVECEL(x_in->x, x_in->xi + 1);
    const double u0 = BLASFEO_DVECEL(u_in->x, u_in->xi + 0);

    BLASFEO_DVECEL(fun_out->x, fun_out->xi + 0) = x0 + kDt * x1;
    BLASFEO_DVECEL(fun_out->x, fun_out->xi + 1) = x1 + kDt * (u0 - 0.1 * std::sin(x0));

    // BAbt has shape (nu + nx) x nx1, with rows [u; x]
    blasfeo_dgese(kNu + kNx, kNx, 0.0, jac_out->A, jac_out->ai, jac_out->aj);
    // df/du^T (row 0)
    BLASFEO_DMATEL(jac_out->A, jac_out->ai + 0, jac_out->aj + 0) = 0.0;
    BLASFEO_DMATEL(jac_out->A, jac_out->ai + 0, jac_out->aj + 1) = kDt;
    // df/dx0^T (row 1)
    BLASFEO_DMATEL(jac_out->A, jac_out->ai + 1, jac_out->aj + 0) = 1.0;
    BLASFEO_DMATEL(jac_out->A, jac_out->ai + 1, jac_out->aj + 1) = -0.1 * kDt * std::cos(x0);
    // df/dx1^T (row 2)
    BLASFEO_DMATEL(jac_out->A, jac_out->ai + 2, jac_out->aj + 0) = kDt;
    BLASFEO_DMATEL(jac_out->A, jac_out->ai + 2, jac_out->aj + 1) = 1.0;
}

// Nonlinear stage output: y(x, u) = [x0 + 0.2 * x0^2, x1, u]
void eval_nls_stage_fun_jac(void *, ext_fun_arg_t *, void **in, ext_fun_arg_t *, void **out)
{
    auto *x_in = static_cast<struct blasfeo_dvec_args *>(in[0]);
    auto *u_in = static_cast<struct blasfeo_dvec_args *>(in[1]);
    auto *y_out = static_cast<struct blasfeo_dvec *>(out[0]);
    auto *Jt_out = static_cast<struct blasfeo_dmat *>(out[1]);

    const double x0 = BLASFEO_DVECEL(x_in->x, x_in->xi + 0);
    const double x1 = BLASFEO_DVECEL(x_in->x, x_in->xi + 1);
    const double u0 = BLASFEO_DVECEL(u_in->x, u_in->xi + 0);

    BLASFEO_DVECEL(y_out, 0) = x0 + 0.2 * x0 * x0;
    BLASFEO_DVECEL(y_out, 1) = x1;
    BLASFEO_DVECEL(y_out, 2) = u0;

    blasfeo_dgese(kNu + kNx, kNy, 0.0, Jt_out, 0, 0);
    // dy/du^T (row 0)
    BLASFEO_DMATEL(Jt_out, 0, 2) = 1.0;
    // dy/dx0^T (row 1)
    BLASFEO_DMATEL(Jt_out, 1, 0) = 1.0 + 0.4 * x0;
    // dy/dx1^T (row 2)
    BLASFEO_DMATEL(Jt_out, 2, 1) = 1.0;
}

// Nonlinear terminal output: y_e(x) = [x0 + 0.2 * x0^2, x1]
void eval_nls_term_fun_jac(void *, ext_fun_arg_t *, void **in, ext_fun_arg_t *, void **out)
{
    auto *x_in = static_cast<struct blasfeo_dvec_args *>(in[0]);
    auto *y_out = static_cast<struct blasfeo_dvec *>(out[0]);
    auto *Jt_out = static_cast<struct blasfeo_dmat *>(out[1]);

    const double x0 = BLASFEO_DVECEL(x_in->x, x_in->xi + 0);
    const double x1 = BLASFEO_DVECEL(x_in->x, x_in->xi + 1);

    BLASFEO_DVECEL(y_out, 0) = x0 + 0.2 * x0 * x0;
    BLASFEO_DVECEL(y_out, 1) = x1;

    blasfeo_dgese(kNx, kNyE, 0.0, Jt_out, 0, 0);
    BLASFEO_DMATEL(Jt_out, 0, 0) = 1.0 + 0.4 * x0;
    BLASFEO_DMATEL(Jt_out, 1, 1) = 1.0;
}

struct CountingExternalFunction
{
    external_function_generic base{};
    int calls = 0;
};

using ExternalFunctionEvaluate = void (*)(void *, ext_fun_arg_t *, void **, ext_fun_arg_t *, void **);

// Implements conl_cost_fun_grad, i.e. outputs [fun, gradient wrt (u, x, z)], given conl_cost_fun_jac_hess
template <ExternalFunctionEvaluate fun_jac_hess, int nv, int nz, int ny>
void eval_conl_fun_grad(void *fun, ext_fun_arg_t *type_in, void **in, ext_fun_arg_t *, void **out)
{
    auto *grad = static_cast<struct blasfeo_dvec *>(out[1]);

    struct blasfeo_dvec grad_outer;
    struct blasfeo_dmat Jt_ux, Jt_z, W;
    double is_diag;
    blasfeo_allocate_dvec(ny, &grad_outer);
    blasfeo_allocate_dmat(nv, ny, &Jt_ux);
    blasfeo_allocate_dmat(nz > 0 ? nz : 1, ny, &Jt_z);
    blasfeo_allocate_dmat(ny, ny, &W);

    void *jac_hess_out[6] = {out[0], &grad_outer, &Jt_ux, &Jt_z, &W, &is_diag};
    fun_jac_hess(fun, type_in, in, nullptr, jac_hess_out);

    for (int i = 0; i < nv + nz; i++)
    {
        double grad_i = 0.0;
        for (int j = 0; j < ny; j++)
        {
            const double jac = i < nv ? BLASFEO_DMATEL(&Jt_ux, i, j) : BLASFEO_DMATEL(&Jt_z, i - nv, j);
            grad_i += jac * BLASFEO_DVECEL(&grad_outer, j);
        }
        BLASFEO_DVECEL(grad, i) = grad_i;
    }

    blasfeo_free_dmat(&W);
    blasfeo_free_dmat(&Jt_z);
    blasfeo_free_dmat(&Jt_ux);
    blasfeo_free_dvec(&grad_outer);
}

// Convex-over-nonlinear stage cost with quadratic outer loss (diagonal or dense W):
//   r = [x0 + 0.2*x0^2, x1, u] - y_ref
void eval_conl_stage_fun_jac_hess_impl(void *fun, void **in, void **out, bool dense_hess)
{
    static_cast<CountingExternalFunction *>(fun)->calls++;

    auto *x_in = static_cast<struct blasfeo_dvec_args *>(in[0]);
    auto *u_in = static_cast<struct blasfeo_dvec_args *>(in[1]);
    auto *y_ref = static_cast<struct blasfeo_dvec *>(in[3]);

    auto *fun_out = static_cast<double *>(out[0]);
    auto *grad_outer = static_cast<struct blasfeo_dvec *>(out[1]);
    auto *Jt_ux = static_cast<struct blasfeo_dmat *>(out[2]);
    auto *W_out = static_cast<struct blasfeo_dmat *>(out[4]);
    auto *is_diag = static_cast<double *>(out[5]);

    const double x0 = BLASFEO_DVECEL(x_in->x, x_in->xi + 0);
    const double x1 = BLASFEO_DVECEL(x_in->x, x_in->xi + 1);
    const double u0 = BLASFEO_DVECEL(u_in->x, u_in->xi + 0);

    const double off_diag = dense_hess ? 0.2 : 0.0;
    const double W[kNy * kNy] = {
        4.0, off_diag, 0.0,
        off_diag, 2.0, 0.0,
        0.0, 0.0, 0.5,
    };
    const double r[kNy] = {
        x0 + 0.2 * x0 * x0 - BLASFEO_DVECEL(y_ref, 0),
        x1 - BLASFEO_DVECEL(y_ref, 1),
        u0 - BLASFEO_DVECEL(y_ref, 2),
    };

    double Wr[kNy] = {0.0, 0.0, 0.0};
    blasfeo_dgese(kNy, kNy, 0.0, W_out, 0, 0);
    for (int i = 0; i < kNy; i++)
    {
        for (int j = 0; j < kNy; j++)
        {
            Wr[i] += W[i + kNy * j] * r[j];
            BLASFEO_DMATEL(W_out, i, j) = W[i + kNy * j];
        }
        BLASFEO_DVECEL(grad_outer, i) = Wr[i];
    }
    *fun_out = 0.5 * (r[0] * Wr[0] + r[1] * Wr[1] + r[2] * Wr[2]);

    blasfeo_dgese(kNu + kNx, kNy, 0.0, Jt_ux, 0, 0);
    BLASFEO_DMATEL(Jt_ux, 0, 2) = 1.0;
    BLASFEO_DMATEL(Jt_ux, 1, 0) = 1.0 + 0.4 * x0;
    BLASFEO_DMATEL(Jt_ux, 2, 1) = 1.0;

    *is_diag = dense_hess ? 0.0 : 1.0;
}

void eval_conl_stage_fun_jac_hess(void *fun, ext_fun_arg_t *, void **in, ext_fun_arg_t *,
                                  void **out)
{
    eval_conl_stage_fun_jac_hess_impl(fun, in, out, false);
}

void eval_conl_stage_dense_fun_jac_hess(void *fun, ext_fun_arg_t *, void **in, ext_fun_arg_t *,
                                        void **out)
{
    eval_conl_stage_fun_jac_hess_impl(fun, in, out, true);
}

void eval_conl_term_fun_jac_hess_impl(void *fun, void **in, void **out, bool dense_hess)
{
    static_cast<CountingExternalFunction *>(fun)->calls++;

    auto *x_in = static_cast<struct blasfeo_dvec_args *>(in[0]);
    auto *y_ref = static_cast<struct blasfeo_dvec *>(in[3]);

    auto *fun_out = static_cast<double *>(out[0]);
    auto *grad_outer = static_cast<struct blasfeo_dvec *>(out[1]);
    auto *Jt_ux = static_cast<struct blasfeo_dmat *>(out[2]);
    auto *W_out = static_cast<struct blasfeo_dmat *>(out[4]);
    auto *is_diag = static_cast<double *>(out[5]);

    const double x0 = BLASFEO_DVECEL(x_in->x, x_in->xi + 0);
    const double x1 = BLASFEO_DVECEL(x_in->x, x_in->xi + 1);

    const double off_diag = dense_hess ? 0.3 : 0.0;
    const double W[kNyE * kNyE] = {
        6.0, off_diag,
        off_diag, 3.0,
    };
    const double r[kNyE] = {
        x0 + 0.2 * x0 * x0 - BLASFEO_DVECEL(y_ref, 0),
        x1 - BLASFEO_DVECEL(y_ref, 1),
    };

    double Wr[kNyE] = {0.0, 0.0};
    blasfeo_dgese(kNyE, kNyE, 0.0, W_out, 0, 0);
    for (int i = 0; i < kNyE; i++)
    {
        for (int j = 0; j < kNyE; j++)
        {
            Wr[i] += W[i + kNyE * j] * r[j];
            BLASFEO_DMATEL(W_out, i, j) = W[i + kNyE * j];
        }
        BLASFEO_DVECEL(grad_outer, i) = Wr[i];
    }
    *fun_out = 0.5 * (r[0] * Wr[0] + r[1] * Wr[1]);

    blasfeo_dgese(kNx, kNyE, 0.0, Jt_ux, 0, 0);
    BLASFEO_DMATEL(Jt_ux, 0, 0) = 1.0 + 0.4 * x0;
    BLASFEO_DMATEL(Jt_ux, 1, 1) = 1.0;

    *is_diag = dense_hess ? 0.0 : 1.0;
}

void eval_conl_term_fun_jac_hess(void *fun, ext_fun_arg_t *, void **in, ext_fun_arg_t *,
                                 void **out)
{
    eval_conl_term_fun_jac_hess_impl(fun, in, out, false);
}

void eval_conl_term_dense_fun_jac_hess(void *fun, ext_fun_arg_t *, void **in, ext_fun_arg_t *,
                                       void **out)
{
    eval_conl_term_fun_jac_hess_impl(fun, in, out, true);
}

struct RtiTestSolver
{
    ocp_nlp_plan_t *plan = nullptr;
    ocp_nlp_config *config = nullptr;
    ocp_nlp_dims *dims = nullptr;
    ocp_nlp_in *nlp_in = nullptr;
    ocp_nlp_out *nlp_out = nullptr;
    void *opts = nullptr;
    ocp_nlp_solver *solver = nullptr;

    external_function_generic dyn_fun{};
    external_function_generic nls_stage_fun{};
    external_function_generic nls_term_fun{};
    CountingExternalFunction conl_stage_fun{};
    CountingExternalFunction conl_term_fun{};
    CountingExternalFunction conl_stage_fun_grad{};
    CountingExternalFunction conl_term_fun_grad{};

    RtiTestSolver(ocp_nlp_cost_t cost_type, ocp_qp_solver_t qp_solver, ocp_nlp_reg_t reg_type,
                  int qp_cond_N, bool with_slacks, bool eliminate_x0,
                  bool conl_dense_hess = false)
    {
        dyn_fun.evaluate = &eval_disc_dyn_fun_jac;
        dyn_fun.get_external_workspace_requirement = &zero_workspace_req;
        dyn_fun.set_external_workspace = &noop_set_workspace;

        nls_stage_fun.evaluate = &eval_nls_stage_fun_jac;
        nls_stage_fun.get_external_workspace_requirement = &zero_workspace_req;
        nls_stage_fun.set_external_workspace = &noop_set_workspace;

        nls_term_fun.evaluate = &eval_nls_term_fun_jac;
        nls_term_fun.get_external_workspace_requirement = &zero_workspace_req;
        nls_term_fun.set_external_workspace = &noop_set_workspace;

        conl_stage_fun.base.evaluate =
            conl_dense_hess ? &eval_conl_stage_dense_fun_jac_hess : &eval_conl_stage_fun_jac_hess;
        conl_stage_fun.base.get_external_workspace_requirement = &zero_workspace_req;
        conl_stage_fun.base.set_external_workspace = &noop_set_workspace;

        conl_term_fun.base.evaluate =
            conl_dense_hess ? &eval_conl_term_dense_fun_jac_hess : &eval_conl_term_fun_jac_hess;
        conl_term_fun.base.get_external_workspace_requirement = &zero_workspace_req;
        conl_term_fun.base.set_external_workspace = &noop_set_workspace;

        conl_stage_fun_grad.base.evaluate =
            conl_dense_hess ? &eval_conl_fun_grad<eval_conl_stage_dense_fun_jac_hess, kNu + kNx, 0, kNy>
                            : &eval_conl_fun_grad<eval_conl_stage_fun_jac_hess, kNu + kNx, 0, kNy>;
        conl_stage_fun_grad.base.get_external_workspace_requirement = &zero_workspace_req;
        conl_stage_fun_grad.base.set_external_workspace = &noop_set_workspace;

        conl_term_fun_grad.base.evaluate =
            conl_dense_hess ? &eval_conl_fun_grad<eval_conl_term_dense_fun_jac_hess, kNx, 0, kNyE>
                            : &eval_conl_fun_grad<eval_conl_term_fun_jac_hess, kNx, 0, kNyE>;
        conl_term_fun_grad.base.get_external_workspace_requirement = &zero_workspace_req;
        conl_term_fun_grad.base.set_external_workspace = &noop_set_workspace;

        plan = ocp_nlp_plan_create(kN);
        plan->nlp_solver = SQP_RTI;
        plan->ocp_qp_solver_plan.qp_solver = qp_solver;
        plan->regularization = reg_type;
        for (int i = 0; i <= kN; i++)
        {
            plan->nlp_cost[i] = cost_type;
            plan->nlp_constraints[i] = BGH;
        }
        for (int i = 0; i < kN; i++)
        {
            plan->nlp_dynamics[i] = DISCRETE_MODEL;
        }

        config = ocp_nlp_config_create(*plan);
        dims = ocp_nlp_dims_create(config);

        int nx[kN + 1];
        int nu[kN + 1];
        int nbx[kN + 1];
        int nbu[kN + 1];
        int nsbx[kN + 1];
        int ns[kN + 1];
        int nbxe[kN + 1];

        for (int i = 0; i <= kN; i++)
        {
            nx[i] = kNx;
            nu[i] = (i < kN) ? kNu : 0;
            nbu[i] = (i < kN) ? kNu : 0;
            nbx[i] = (i == 0) ? kNx : (with_slacks ? 1 : 0);
            nsbx[i] = (i > 0 && with_slacks) ? 1 : 0;
            ns[i] = nsbx[i];
            nbxe[i] = (i == 0 && eliminate_x0) ? kNx : 0;
        }

        ocp_nlp_dims_set_opt_vars(config, dims, "nx", nx);
        ocp_nlp_dims_set_opt_vars(config, dims, "nu", nu);
        ocp_nlp_dims_set_opt_vars(config, dims, "nz", std::vector<int>(kN + 1, 0).data());
        ocp_nlp_dims_set_opt_vars(config, dims, "ns", ns);

        for (int i = 0; i <= kN; i++)
        {
            int ny_i = (i < kN) ? kNy : kNyE;
            ocp_nlp_dims_set_cost(config, dims, i, "ny", &ny_i);
            ocp_nlp_dims_set_constraints(config, dims, i, "nbx", &nbx[i]);
            ocp_nlp_dims_set_constraints(config, dims, i, "nbu", &nbu[i]);
            ocp_nlp_dims_set_constraints(config, dims, i, "nsbx", &nsbx[i]);
            ocp_nlp_dims_set_constraints(config, dims, i, "nbxe", &nbxe[i]);
        }

        nlp_in = ocp_nlp_in_create(config, dims);

        // Dynamics
        for (int i = 0; i < kN; i++)
        {
            ocp_nlp_dynamics_model_set(config, dims, nlp_in, i, "disc_dyn_fun_jac", &dyn_fun);
        }

        // Cost matrices (column-major)
        double W[kNy * kNy] = {
            4.0, 0.2, 0.0,
            0.2, 2.0, 0.0,
            0.0, 0.0, 0.5,
        };
        double W_e[kNyE * kNyE] = {
            6.0, 0.3,
            0.3, 3.0,
        };
        double Vx[kNy * kNx] = {
            1.0, 0.0, 0.0,
            0.0, 1.0, 0.0,
        };
        double Vu[kNy * kNu] = {0.0, 0.0, 1.0};
        double Vx_e[kNyE * kNx] = {
            1.0, 0.0,
            0.0, 1.0,
        };

        double scaling_stage = kDt;
        double scaling_term = 1.0;
        double Z_slack[1] = {10.0};
        double z_slack[1] = {1.0};

        for (int i = 0; i < kN; i++)
        {
            ocp_nlp_cost_model_set(config, dims, nlp_in, i, "scaling", &scaling_stage);
            if (cost_type == LINEAR_LS)
            {
                ocp_nlp_cost_model_set(config, dims, nlp_in, i, "W", W);
                ocp_nlp_cost_model_set(config, dims, nlp_in, i, "Vx", Vx);
                ocp_nlp_cost_model_set(config, dims, nlp_in, i, "Vu", Vu);
            }
            else if (cost_type == NONLINEAR_LS)
            {
                ocp_nlp_cost_model_set(config, dims, nlp_in, i, "W", W);
                ocp_nlp_cost_model_set(config, dims, nlp_in, i, "nls_y_fun_jac", &nls_stage_fun);
            }
            else if (cost_type == CONVEX_OVER_NONLINEAR)
            {
                ocp_nlp_cost_model_set(config, dims, nlp_in, i, "conl_cost_fun_jac_hess",
                                       &conl_stage_fun.base);
                ocp_nlp_cost_model_set(config, dims, nlp_in, i, "conl_cost_fun_grad",
                                       &conl_stage_fun_grad.base);
            }
            if (ns[i] > 0)
            {
                ocp_nlp_cost_model_set(config, dims, nlp_in, i, "Zl", Z_slack);
                ocp_nlp_cost_model_set(config, dims, nlp_in, i, "Zu", Z_slack);
                ocp_nlp_cost_model_set(config, dims, nlp_in, i, "zl", z_slack);
                ocp_nlp_cost_model_set(config, dims, nlp_in, i, "zu", z_slack);
            }
        }
        ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "scaling", &scaling_term);
        if (cost_type == LINEAR_LS)
        {
            ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "W", W_e);
            ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "Vx", Vx_e);
        }
        else if (cost_type == NONLINEAR_LS)
        {
            ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "W", W_e);
            ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "nls_y_fun_jac", &nls_term_fun);
        }
        else if (cost_type == CONVEX_OVER_NONLINEAR)
        {
            ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "conl_cost_fun_jac_hess",
                                   &conl_term_fun.base);
            ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "conl_cost_fun_grad",
                                   &conl_term_fun_grad.base);
        }
        if (ns[kN] > 0)
        {
            ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "Zl", Z_slack);
            ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "Zu", Z_slack);
            ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "zl", z_slack);
            ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "zu", z_slack);
        }

        // Constraints
        int idxbx0[kNx] = {0, 1};
        int idxbu[kNu] = {0};
        double lbu[kNu] = {-5.0};
        double ubu[kNu] = {5.0};
        int idxbx_soft[1] = {0};
        int idxsbx[1] = {0};
        double lbx_soft[1] = {-0.8};
        double ubx_soft[1] = {0.8};

        nlp_out = ocp_nlp_out_create(config, dims);

        ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, 0, "idxbx", idxbx0);
        if (eliminate_x0)
        {
            int idxbxe0[kNx] = {0, 1};
            ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, 0, "idxbxe", idxbxe0);
        }
        for (int i = 0; i < kN; i++)
        {
            ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, i, "idxbu", idxbu);
            ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, i, "lbu", lbu);
            ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, i, "ubu", ubu);
        }
        if (with_slacks)
        {
            for (int i = 1; i <= kN; i++)
            {
                ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, i, "idxbx",
                                              idxbx_soft);
                ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, i, "lbx", lbx_soft);
                ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, i, "ubx", ubx_soft);
                ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, i, "idxsbx", idxsbx);
            }
        }

        // Options
        opts = ocp_nlp_solver_opts_create(config, dims);
        if (qp_solver == PARTIAL_CONDENSING_HPIPM)
        {
            ocp_nlp_solver_opts_set(config, opts, "qp_cond_N", &qp_cond_N);
        }
        int log_res = 1;
        ocp_nlp_solver_opts_set(config, opts, "rti_log_residuals", &log_res);
        ocp_nlp_solver_opts_set(config, opts, "rti_log_only_available_residuals", &log_res);

        solver = ocp_nlp_solver_create(config, dims, opts, nlp_in);
        ocp_nlp_precompute(solver, nlp_in, nlp_out);

        // Non-zero initial iterate
        for (int i = 0; i <= kN; i++)
        {
            double x_init[kNx] = {0.3 + 0.05 * i, -0.2 + 0.03 * i};
            ocp_nlp_out_set(config, dims, nlp_out, nlp_in, i, "x", x_init);
            if (i < kN)
            {
                double u_init[kNu] = {0.15};
                ocp_nlp_out_set(config, dims, nlp_out, nlp_in, i, "u", u_init);
            }
        }
    }

    ~RtiTestSolver()
    {
        ocp_nlp_solver_destroy(solver);
        ocp_nlp_out_destroy(nlp_out);
        ocp_nlp_in_destroy(nlp_in);
        ocp_nlp_solver_opts_destroy(opts);
        ocp_nlp_dims_destroy(dims);
        ocp_nlp_config_destroy(config);
        ocp_nlp_plan_destroy(plan);
    }

    void set_x0(const double x0[kNx])
    {
        double tmp[kNx] = {x0[0], x0[1]};
        ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, 0, "lbx", tmp);
        ocp_nlp_constraints_model_set(config, dims, nlp_in, nlp_out, 0, "ubx", tmp);
    }

    void set_yref(const double yref_stage[kNy], const double yref_term[kNyE])
    {
        for (int i = 0; i < kN; i++)
        {
            double yr[kNy] = {yref_stage[0] + 0.1 * i, yref_stage[1], yref_stage[2]};
            ocp_nlp_cost_model_set(config, dims, nlp_in, i, "yref", yr);
        }
        double yr_e[kNyE] = {yref_term[0], yref_term[1]};
        ocp_nlp_cost_model_set(config, dims, nlp_in, kN, "yref", yr_e);
    }

    int solve_phase(int phase)
    {
        ocp_nlp_solver_opts_set(config, opts, "rti_phase", &phase);
        return ocp_nlp_solve(solver, nlp_in, nlp_out);
    }
};

void compare_split_vs_combined(ocp_nlp_cost_t cost_type, ocp_qp_solver_t qp_solver,
                               ocp_nlp_reg_t reg_type, int qp_cond_N, bool with_slacks,
                               bool eliminate_x0, bool update_x0, bool update_yref,
                               bool conl_dense_hess = false)
{
    const double x0_prep[kNx] = {0.2, -0.1};
    const double x0_fb[kNx] = {0.45, 0.25};
    const double yref_prep[kNy] = {0.0, 0.0, 0.0};
    const double yref_e_prep[kNyE] = {0.0, 0.0};
    const double yref_fb[kNy] = {1.2, -0.4, 0.3};
    const double yref_e_fb[kNyE] = {1.5, -0.2};

    RtiTestSolver split_s(cost_type, qp_solver, reg_type, qp_cond_N, with_slacks, eliminate_x0,
                          conl_dense_hess);
    RtiTestSolver ref_s(cost_type, qp_solver, reg_type, qp_cond_N, with_slacks, eliminate_x0,
                        conl_dense_hess);
    RtiTestSolver baseline_s(cost_type, qp_solver, reg_type, qp_cond_N, with_slacks, eliminate_x0,
                             conl_dense_hess);

    // Baseline: preparation and feedback with original x0 / y_ref
    baseline_s.set_x0(x0_prep);
    baseline_s.set_yref(yref_prep, yref_e_prep);
    REQUIRE(baseline_s.solve_phase(PREPARATION_AND_FEEDBACK) == ACADOS_SUCCESS);

    // Split RTI: prepare with prep values, then update before feedback
    split_s.set_x0(x0_prep);
    split_s.set_yref(yref_prep, yref_e_prep);
    REQUIRE(split_s.solve_phase(PREPARATION) == ACADOS_READY);

    if (update_x0)
    {
        split_s.set_x0(x0_fb);
    }
    if (update_yref)
    {
        split_s.set_yref(yref_fb, yref_e_fb);
    }
    const int stage_calls_before_fb = split_s.conl_stage_fun.calls;
    const int term_calls_before_fb = split_s.conl_term_fun.calls;
    REQUIRE(split_s.solve_phase(FEEDBACK) == ACADOS_SUCCESS);
    if (cost_type == CONVEX_OVER_NONLINEAR)
    {
        // CONL y_ref update evaluates only the gradient in feedback, neither Jacobians nor Hessian,
        // and nothing if y_ref is unchanged.
        CHECK(split_s.conl_stage_fun.calls == stage_calls_before_fb);
        CHECK(split_s.conl_term_fun.calls == term_calls_before_fb);
        CHECK(split_s.conl_stage_fun_grad.calls == (update_yref ? kN : 0));
        CHECK(split_s.conl_term_fun_grad.calls == (update_yref ? 1 : 0));
    }

    // Reference: combined preparation and feedback with updated values
    ref_s.set_x0(update_x0 ? x0_fb : x0_prep);
    ref_s.set_yref(update_yref ? yref_fb : yref_prep, update_yref ? yref_e_fb : yref_e_prep);
    REQUIRE(ref_s.solve_phase(PREPARATION_AND_FEEDBACK) == ACADOS_SUCCESS);

    double max_diff_from_baseline = 0.0;
    for (int i = 0; i <= kN; i++)
    {
        double x_split[kNx], x_ref[kNx], x_base[kNx];
        ocp_nlp_out_get(split_s.config, split_s.dims, split_s.nlp_out, i, "x", x_split);
        ocp_nlp_out_get(ref_s.config, ref_s.dims, ref_s.nlp_out, i, "x", x_ref);
        ocp_nlp_out_get(baseline_s.config, baseline_s.dims, baseline_s.nlp_out, i, "x", x_base);
        for (int j = 0; j < kNx; j++)
        {
            CHECK(x_split[j] == Approx(x_ref[j]).margin(1e-9));
            max_diff_from_baseline = std::max(max_diff_from_baseline, std::abs(x_split[j] - x_base[j]));
        }

        if (i < kN)
        {
            double u_split[kNu], u_ref[kNu], u_base[kNu];
            ocp_nlp_out_get(split_s.config, split_s.dims, split_s.nlp_out, i, "u", u_split);
            ocp_nlp_out_get(ref_s.config, ref_s.dims, ref_s.nlp_out, i, "u", u_ref);
            ocp_nlp_out_get(baseline_s.config, baseline_s.dims, baseline_s.nlp_out, i, "u", u_base);
            for (int j = 0; j < kNu; j++)
            {
                CHECK(u_split[j] == Approx(u_ref[j]).margin(1e-9));
                max_diff_from_baseline = std::max(max_diff_from_baseline, std::abs(u_split[j] - u_base[j]));
            }

            double pi_split[kNx], pi_ref[kNx];
            ocp_nlp_out_get(split_s.config, split_s.dims, split_s.nlp_out, i, "pi", pi_split);
            ocp_nlp_out_get(ref_s.config, ref_s.dims, ref_s.nlp_out, i, "pi", pi_ref);
            for (int j = 0; j < kNx; j++)
            {
                CHECK(pi_split[j] == Approx(pi_ref[j]).margin(1e-9));
            }
        }
    }

    if (update_x0 || update_yref)
    {
        // Guard against vacuous checks: updated problem must change the solution
        CHECK(max_diff_from_baseline > 1e-2);
    }

    double res_split[4], res_ref[4];
    ocp_nlp_get(split_s.solver, "res_stat", &res_split[0]);
    ocp_nlp_get(split_s.solver, "res_eq", &res_split[1]);
    ocp_nlp_get(split_s.solver, "res_ineq", &res_split[2]);
    ocp_nlp_get(split_s.solver, "res_comp", &res_split[3]);

    ocp_nlp_get(ref_s.solver, "res_stat", &res_ref[0]);
    ocp_nlp_get(ref_s.solver, "res_eq", &res_ref[1]);
    ocp_nlp_get(ref_s.solver, "res_ineq", &res_ref[2]);
    ocp_nlp_get(ref_s.solver, "res_comp", &res_ref[3]);

    for (int i = 0; i < 4; i++)
    {
        CHECK(res_split[i] == Approx(res_ref[i]).margin(1e-9));
    }
}

// Algebraic-variable NLS callback (nx=1, nu=1, nz=2, ny=2):
//   y(x, u, z) = [x0 + 0.5*z0 - 0.3*z1, u0 + 0.25*z0 + 0.4*z1]
void eval_nls_dae_fun_jac(void *, ext_fun_arg_t *, void **in, ext_fun_arg_t *, void **out)
{
    auto *x_in = static_cast<struct blasfeo_dvec_args *>(in[0]);
    auto *u_in = static_cast<struct blasfeo_dvec_args *>(in[1]);
    auto *z_in = static_cast<struct blasfeo_dvec *>(in[2]);
    auto *y_out = static_cast<struct blasfeo_dvec *>(out[0]);
    auto *Jt_out = static_cast<struct blasfeo_dmat *>(out[1]);
    auto *Vz_out = static_cast<struct blasfeo_dmat *>(out[2]);

    const double x0 = BLASFEO_DVECEL(x_in->x, x_in->xi + 0);
    const double u0 = BLASFEO_DVECEL(u_in->x, u_in->xi + 0);
    const double z0 = BLASFEO_DVECEL(z_in, 0);
    const double z1 = BLASFEO_DVECEL(z_in, 1);

    BLASFEO_DVECEL(y_out, 0) = x0 + 0.5 * z0 - 0.3 * z1;
    BLASFEO_DVECEL(y_out, 1) = u0 + 0.25 * z0 + 0.4 * z1;

    // Jt: (nu + nx) x ny = 2 x 2, rows [u0; x0]
    blasfeo_dgese(2, 2, 0.0, Jt_out, 0, 0);
    BLASFEO_DMATEL(Jt_out, 0, 1) = 1.0;
    BLASFEO_DMATEL(Jt_out, 1, 0) = 1.0;

    // Vz: dy/dz, ny x nz = 2 x 2
    blasfeo_dgese(2, 2, 0.0, Vz_out, 0, 0);
    BLASFEO_DMATEL(Vz_out, 0, 0) = 0.5;
    BLASFEO_DMATEL(Vz_out, 0, 1) = -0.3;
    BLASFEO_DMATEL(Vz_out, 1, 0) = 0.25;
    BLASFEO_DMATEL(Vz_out, 1, 1) = 0.4;
}

// NLS callback without algebraic variables (nx=1, nu=1, nz=0, ny=6):
//   y_i(x, u) = (i + 1) * x0 + sin(u0 + i)
void eval_nls_ny6_fun_jac(void *, ext_fun_arg_t *, void **in, ext_fun_arg_t *, void **out)
{
    auto *x_in = static_cast<struct blasfeo_dvec_args *>(in[0]);
    auto *u_in = static_cast<struct blasfeo_dvec_args *>(in[1]);
    auto *y_out = static_cast<struct blasfeo_dvec *>(out[0]);
    auto *Jt_out = static_cast<struct blasfeo_dmat *>(out[1]);

    const double x0 = BLASFEO_DVECEL(x_in->x, x_in->xi + 0);
    const double u0 = BLASFEO_DVECEL(u_in->x, u_in->xi + 0);

    for (int i = 0; i < 6; i++)
    {
        BLASFEO_DVECEL(y_out, i) = (i + 1) * x0 + std::sin(u0 + i);
        // Jt: (nu + nx) x ny, rows [u0; x0]
        BLASFEO_DMATEL(Jt_out, 0, i) = std::cos(u0 + i);
        BLASFEO_DMATEL(Jt_out, 1, i) = i + 1;
    }
}

struct ConlDaeFun
{
    external_function_generic base{};
    int calls = 0;
    bool quadratic_only = true;
    bool dense_hess = true;
};

void eval_conl_dae_fun_jac_hess(void *fun, ext_fun_arg_t *, void **in, ext_fun_arg_t *,
                                void **out)
{
    auto *self = static_cast<ConlDaeFun *>(fun);
    self->calls++;

    auto *x_in = static_cast<struct blasfeo_dvec_args *>(in[0]);
    auto *u_in = static_cast<struct blasfeo_dvec_args *>(in[1]);
    auto *z_in = static_cast<struct blasfeo_dvec *>(in[2]);
    auto *y_ref = static_cast<struct blasfeo_dvec *>(in[3]);

    auto *fun_out = static_cast<double *>(out[0]);
    auto *grad_outer = static_cast<struct blasfeo_dvec *>(out[1]);
    auto *Jt_ux = static_cast<struct blasfeo_dmat *>(out[2]);
    auto *Jt_z = static_cast<struct blasfeo_dmat *>(out[3]);
    auto *W_out = static_cast<struct blasfeo_dmat *>(out[4]);
    auto *is_diag = static_cast<double *>(out[5]);

    const double x0 = BLASFEO_DVECEL(x_in->x, x_in->xi + 0);
    const double u0 = BLASFEO_DVECEL(u_in->x, u_in->xi + 0);
    const double z0 = BLASFEO_DVECEL(z_in, 0);
    const double z1 = BLASFEO_DVECEL(z_in, 1);

    const double r[2] = {
        x0 + 0.5 * z0 - 0.3 * z1 - BLASFEO_DVECEL(y_ref, 0),
        u0 + 0.25 * z0 + 0.4 * z1 - BLASFEO_DVECEL(y_ref, 1),
    };
    const double off_diag = self->dense_hess ? 0.5 : 0.0;
    const double W_base[4] = {3.0, off_diag, off_diag, 2.0};

    double quad_fun = 0.0;
    blasfeo_dgese(2, 2, 0.0, W_out, 0, 0);
    for (int i = 0; i < 2; i++)
    {
        double gi = 0.0;
        for (int j = 0; j < 2; j++)
        {
            gi += W_base[i + 2 * j] * r[j];
            BLASFEO_DMATEL(W_out, i, j) = W_base[i + 2 * j];
        }
        quad_fun += 0.5 * r[i] * gi;
        if (!self->quadratic_only)
        {
            gi += r[i] * r[i] * r[i];
            BLASFEO_DMATEL(W_out, i, i) += 3.0 * r[i] * r[i];
        }
        BLASFEO_DVECEL(grad_outer, i) = gi;
    }
    *fun_out = quad_fun;
    if (!self->quadratic_only)
    {
        *fun_out += 0.25 * (r[0] * r[0] * r[0] * r[0] + r[1] * r[1] * r[1] * r[1]);
    }

    // Jt_ux: (nu + nx) x ny = 2 x 2, rows [u0; x0]
    blasfeo_dgese(2, 2, 0.0, Jt_ux, 0, 0);
    BLASFEO_DMATEL(Jt_ux, 0, 1) = 1.0;
    BLASFEO_DMATEL(Jt_ux, 1, 0) = 1.0;

    // Jt_z = dy/dz^T, nz x ny = 2 x 2
    blasfeo_dgese(2, 2, 0.0, Jt_z, 0, 0);
    BLASFEO_DMATEL(Jt_z, 0, 0) = 0.5;
    BLASFEO_DMATEL(Jt_z, 0, 1) = 0.25;
    BLASFEO_DMATEL(Jt_z, 1, 0) = -0.3;
    BLASFEO_DMATEL(Jt_z, 1, 1) = 0.4;

    *is_diag = self->dense_hess ? 0.0 : 1.0;
}

}  // namespace

TEST_CASE("RTI allows changing y_ref between preparation and feedback for LINEAR_LS", "[rti_yref]")
{
    SECTION("PARTIAL_CONDENSING_HPIPM with partial condensing and slacks")
    {
        compare_split_vs_combined(LINEAR_LS, PARTIAL_CONDENSING_HPIPM, NO_REGULARIZE, 2, true, true,
                                  false, true);
        compare_split_vs_combined(LINEAR_LS, PARTIAL_CONDENSING_HPIPM, NO_REGULARIZE, 2, true, true,
                                  true, true);
    }

    SECTION("PARTIAL_CONDENSING_HPIPM with N2 == N and no x0 elimination")
    {
        compare_split_vs_combined(LINEAR_LS, PARTIAL_CONDENSING_HPIPM, NO_REGULARIZE, kN, false,
                                  false, true, true);
    }

    SECTION("FULL_CONDENSING_HPIPM")
    {
        compare_split_vs_combined(LINEAR_LS, FULL_CONDENSING_HPIPM, NO_REGULARIZE, 0, true, true,
                                  true, true);
    }

#ifdef ACADOS_WITH_QPOASES
    SECTION("FULL_CONDENSING_QPOASES")
    {
        compare_split_vs_combined(LINEAR_LS, FULL_CONDENSING_QPOASES, NO_REGULARIZE, 0, false, true,
                                  true, true);
    }
#endif

    SECTION("CONVEXIFY regularization")
    {
        compare_split_vs_combined(LINEAR_LS, PARTIAL_CONDENSING_HPIPM, CONVEXIFY, 2, false, true,
                                  true, true);
    }

    SECTION("Unchanged y_ref fast path")
    {
        compare_split_vs_combined(LINEAR_LS, PARTIAL_CONDENSING_HPIPM, NO_REGULARIZE, 2, true, true,
                                  true, false);
    }

    SECTION("Multiple consecutive split RTI steps with changing y_ref")
    {
        const double x0_steps[2][kNx] = {{0.2, -0.1}, {0.35, 0.15}};
        const double yref_steps[3][kNy] = {{0.0, 0.0, 0.0}, {1.0, -0.3, 0.2}, {-0.6, 0.4, -0.1}};
        const double yref_e_steps[3][kNyE] = {{0.0, 0.0}, {1.2, -0.1}, {-0.8, 0.3}};

        RtiTestSolver split_s(LINEAR_LS, PARTIAL_CONDENSING_HPIPM, NO_REGULARIZE, 2, true, true);
        RtiTestSolver ref_s(LINEAR_LS, PARTIAL_CONDENSING_HPIPM, NO_REGULARIZE, 2, true, true);

        split_s.set_x0(x0_steps[0]);
        split_s.set_yref(yref_steps[0], yref_e_steps[0]);

        for (int step = 0; step < 2; step++)
        {
            const int expected_prep = (step == 0) ? ACADOS_READY : ACADOS_SUCCESS;
            REQUIRE(split_s.solve_phase(PREPARATION) == expected_prep);
            split_s.set_x0(x0_steps[step]);
            split_s.set_yref(yref_steps[step + 1], yref_e_steps[step + 1]);
            REQUIRE(split_s.solve_phase(FEEDBACK) == ACADOS_SUCCESS);

            ref_s.set_x0(x0_steps[step]);
            ref_s.set_yref(yref_steps[step + 1], yref_e_steps[step + 1]);
            REQUIRE(ref_s.solve_phase(PREPARATION_AND_FEEDBACK) == ACADOS_SUCCESS);

            for (int i = 0; i <= kN; i++)
            {
                double x_split[kNx], x_ref[kNx];
                ocp_nlp_out_get(split_s.config, split_s.dims, split_s.nlp_out, i, "x", x_split);
                ocp_nlp_out_get(ref_s.config, ref_s.dims, ref_s.nlp_out, i, "x", x_ref);
                for (int j = 0; j < kNx; j++)
                {
                    CHECK(x_split[j] == Approx(x_ref[j]).margin(1e-9));
                }
            }
        }
    }
}

TEST_CASE("RTI allows changing y_ref between preparation and feedback for NONLINEAR_LS",
          "[rti_yref]")
{
    SECTION("PARTIAL_CONDENSING_HPIPM with slacks and x0 update")
    {
        compare_split_vs_combined(NONLINEAR_LS, PARTIAL_CONDENSING_HPIPM, NO_REGULARIZE, 2, true,
                                  true, false, true);
        compare_split_vs_combined(NONLINEAR_LS, PARTIAL_CONDENSING_HPIPM, NO_REGULARIZE, 2, true,
                                  true, true, true);
    }

    SECTION("FULL_CONDENSING_HPIPM")
    {
        compare_split_vs_combined(NONLINEAR_LS, FULL_CONDENSING_HPIPM, NO_REGULARIZE, 0, false,
                                  true, true, true);
    }
}

TEST_CASE("RTI allows changing y_ref between preparation and feedback for CONVEX_OVER_NONLINEAR",
          "[rti_yref]")
{
    SECTION("Diagonal outer Hessian")
    {
        compare_split_vs_combined(CONVEX_OVER_NONLINEAR, PARTIAL_CONDENSING_HPIPM, NO_REGULARIZE, 2,
                                  true, true, true, true, false);
    }

    SECTION("Dense non-diagonal outer Hessian")
    {
        compare_split_vs_combined(CONVEX_OVER_NONLINEAR, PARTIAL_CONDENSING_HPIPM, NO_REGULARIZE, 2,
                                  true, true, true, true, true);
    }
}

TEST_CASE("Cost update_qp_vectors matches update_qp_matrices with algebraic variables (nz > 0)",
          "[rti_yref]")
{
    auto verify_dae_cost_module = [](ocp_nlp_cost_t cost_type, bool conl_dense_hess) {
        ocp_nlp_cost_config config;
        if (cost_type == NONLINEAR_LS)
        {
            ocp_nlp_cost_nls_config_initialize_default(&config, 0);
        }
        else if (cost_type == CONVEX_OVER_NONLINEAR)
        {
            ocp_nlp_cost_conl_config_initialize_default(&config, 0);
        }
        else
        {
            ocp_nlp_cost_ls_config_initialize_default(&config, 0);
        }

        void *dims_mem = std::malloc(config.dims_calculate_size(&config));
        void *dims = config.dims_assign(&config, dims_mem);
        int nx = 1, nu = 1, nz = 2, ny = 2, ns = 1;
        config.dims_set(&config, dims, "nx", &nx);
        config.dims_set(&config, dims, "nu", &nu);
        config.dims_set(&config, dims, "nz", &nz);
        config.dims_set(&config, dims, "ny", &ny);
        config.dims_set(&config, dims, "ns", &ns);

        void *model_mem = std::malloc(config.model_calculate_size(&config, dims));
        void *model = config.model_assign(&config, dims, model_mem);

        void *opts_mem = std::malloc(config.opts_calculate_size(&config, dims));
        void *opts = config.opts_assign(&config, dims, opts_mem);
        config.opts_initialize_default(&config, dims, opts);
        config.opts_update(&config, dims, opts);

        void *mem_buf = std::malloc(config.memory_calculate_size(&config, dims, opts));
        void *mem = config.memory_assign(&config, dims, opts, mem_buf);

        void *work_buf = std::malloc(config.workspace_calculate_size(&config, dims, opts));

        external_function_generic nls_dae_fun{};
        nls_dae_fun.evaluate = &eval_nls_dae_fun_jac;
        nls_dae_fun.get_external_workspace_requirement = &zero_workspace_req;
        nls_dae_fun.set_external_workspace = &noop_set_workspace;

        ConlDaeFun conl_dae_fun{};
        conl_dae_fun.quadratic_only = true;
        conl_dae_fun.dense_hess = conl_dense_hess;
        conl_dae_fun.base.evaluate = &eval_conl_dae_fun_jac_hess;
        conl_dae_fun.base.get_external_workspace_requirement = &zero_workspace_req;
        conl_dae_fun.base.set_external_workspace = &noop_set_workspace;

        ConlDaeFun conl_dae_fun_grad = conl_dae_fun;
        conl_dae_fun_grad.base.evaluate = &eval_conl_fun_grad<eval_conl_dae_fun_jac_hess, 2, 2, 2>;

        double W[4] = {3.0, 0.5, 0.5, 2.0};
        double scaling = 0.25;
        double Z_slack[1] = {4.0};
        double z_slack[1] = {0.5};
        double y_ref_0[2] = {0.1, -0.2};
        double y_ref_1[2] = {1.3, 0.7};

        config.model_set(&config, dims, model, "scaling", &scaling);
        config.model_set(&config, dims, model, "Zl", Z_slack);
        config.model_set(&config, dims, model, "Zu", Z_slack);
        config.model_set(&config, dims, model, "zl", z_slack);
        config.model_set(&config, dims, model, "zu", z_slack);
        if (cost_type == NONLINEAR_LS)
        {
            config.model_set(&config, dims, model, "W", W);
            config.model_set(&config, dims, model, "nls_y_fun_jac", &nls_dae_fun);
        }
        else if (cost_type == CONVEX_OVER_NONLINEAR)
        {
            config.model_set(&config, dims, model, "conl_cost_fun_jac_hess", &conl_dae_fun.base);
            config.model_set(&config, dims, model, "conl_cost_fun_grad", &conl_dae_fun_grad.base);
        }
        else
        {
            config.model_set(&config, dims, model, "W", W);
            double Vx[2] = {1.0, 0.0};
            double Vu[2] = {0.0, 1.0};
            double Vz[4] = {0.5, 0.25, -0.3, 0.4};
            config.model_set(&config, dims, model, "Vx", Vx);
            config.model_set(&config, dims, model, "Vu", Vu);
            config.model_set(&config, dims, model, "Vz", Vz);
        }

        struct blasfeo_dvec ux, z_alg, Z_qp;
        struct blasfeo_dmat RSQrq, dzdux_tran;
        blasfeo_allocate_dvec(nu + nx + 2 * ns, &ux);
        blasfeo_allocate_dvec(nz, &z_alg);
        blasfeo_allocate_dvec(2 * ns, &Z_qp);
        blasfeo_allocate_dmat(nu + nx, nu + nx, &RSQrq);
        blasfeo_allocate_dmat(nu + nx, nz, &dzdux_tran);

        double ux_vals[4] = {0.4, -0.6, 0.2, 0.1};
        double z_vals[2] = {0.8, -0.5};
        double dzdux_vals[4] = {0.3, -0.7, 0.2, 0.9};
        blasfeo_pack_dvec(4, ux_vals, 1, &ux, 0);
        blasfeo_pack_dvec(2, z_vals, 1, &z_alg, 0);
        blasfeo_pack_dmat(2, 2, dzdux_vals, 2, &dzdux_tran, 0, 0);
        blasfeo_dgese(2, 2, 0.0, &RSQrq, 0, 0);

        config.memory_set(&config, dims, mem, "ux_ptr", &ux);
        config.memory_set(&config, dims, mem, "z_alg_ptr", &z_alg);
        config.memory_set(&config, dims, mem, "dzdux_tran_ptr", &dzdux_tran);
        config.memory_set(&config, dims, mem, "RSQrq_ptr", &RSQrq);
        config.memory_set(&config, dims, mem, "Z_ptr", &Z_qp);

        config.precompute(&config, dims, model, opts, mem, work_buf);
        config.initialize(&config, dims, model, opts, mem, work_buf);

        // Preparation with y_ref_0, then feedback update_qp_vectors with y_ref_1
        config.model_set(&config, dims, model, "y_ref", y_ref_0);
        config.update_qp_matrices(&config, dims, model, opts, mem, work_buf);
        const int calls_after_prep = conl_dae_fun.calls;

        config.model_set(&config, dims, model, "y_ref", y_ref_1);
        config.update_qp_vectors(&config, dims, model, opts, mem, work_buf);
        if (cost_type == CONVEX_OVER_NONLINEAR)
        {
            CHECK(conl_dae_fun.calls == calls_after_prep);
            CHECK(conl_dae_fun_grad.calls == 1);
        }

        auto *grad_vec = static_cast<struct blasfeo_dvec *>(config.memory_get(mem, "grad"));
        double grad_from_vectors[4];
        blasfeo_unpack_dvec(4, grad_vec, 0, grad_from_vectors, 1);

        // Full update_qp_matrices directly with y_ref_1
        config.update_qp_matrices(&config, dims, model, opts, mem, work_buf);
        double grad_from_matrices[4];
        blasfeo_unpack_dvec(4, grad_vec, 0, grad_from_matrices, 1);

        for (int i = 0; i < 4; i++)
        {
            CHECK(grad_from_vectors[i] == Approx(grad_from_matrices[i]).margin(1e-12));
        }

        blasfeo_free_dmat(&dzdux_tran);
        blasfeo_free_dmat(&RSQrq);
        blasfeo_free_dvec(&Z_qp);
        blasfeo_free_dvec(&z_alg);
        blasfeo_free_dvec(&ux);
        std::free(work_buf);
        std::free(mem_buf);
        std::free(opts_mem);
        std::free(model_mem);
        std::free(dims_mem);
    };

    SECTION("LINEAR_LS with nz > 0") { verify_dae_cost_module(LINEAR_LS, false); }
    SECTION("NONLINEAR_LS with nz > 0") { verify_dae_cost_module(NONLINEAR_LS, false); }
    SECTION("CONVEX_OVER_NONLINEAR with nz > 0 (diagonal outer Hess)")
    {
        verify_dae_cost_module(CONVEX_OVER_NONLINEAR, false);
    }
    SECTION("CONVEX_OVER_NONLINEAR with nz > 0 (dense outer Hess)")
    {
        verify_dae_cost_module(CONVEX_OVER_NONLINEAR, true);
    }
}

// NOTE: outer_hess_is_diag is only detected for ny > 4, so ny = 6 is needed to cover the diagonal W branch.
TEST_CASE("Cost update_qp_vectors matches update_qp_matrices for diagonal and dense W with ny > 4",
          "[rti_yref]")
{
    auto verify_ny6 = [](ocp_nlp_cost_t cost_type, bool dense_W) {
        const bool is_nls = (cost_type == NONLINEAR_LS);
        ocp_nlp_cost_config config;
        if (is_nls)
        {
            ocp_nlp_cost_nls_config_initialize_default(&config, 0);
        }
        else
        {
            ocp_nlp_cost_ls_config_initialize_default(&config, 0);
        }

        constexpr int ny_c = 6;
        int nx = 1, nu = 1, nz = is_nls ? 0 : 2, ny = ny_c, ns = 0;
        std::vector<char> dims_mem(config.dims_calculate_size(&config));
        void *dims = config.dims_assign(&config, dims_mem.data());
        config.dims_set(&config, dims, "nx", &nx);
        config.dims_set(&config, dims, "nu", &nu);
        config.dims_set(&config, dims, "nz", &nz);
        config.dims_set(&config, dims, "ny", &ny);
        config.dims_set(&config, dims, "ns", &ns);

        std::vector<char> model_mem(config.model_calculate_size(&config, dims));
        void *model = config.model_assign(&config, dims, model_mem.data());
        std::vector<char> opts_mem(config.opts_calculate_size(&config, dims));
        void *opts = config.opts_assign(&config, dims, opts_mem.data());
        config.opts_initialize_default(&config, dims, opts);
        config.opts_update(&config, dims, opts);
        std::vector<char> mem_buf(config.memory_calculate_size(&config, dims, opts));
        void *mem = config.memory_assign(&config, dims, opts, mem_buf.data());
        std::vector<char> work_buf(config.workspace_calculate_size(&config, dims, opts));
        void *work = work_buf.data();

        external_function_generic nls_fun{};
        nls_fun.evaluate = &eval_nls_ny6_fun_jac;
        nls_fun.get_external_workspace_requirement = &zero_workspace_req;
        nls_fun.set_external_workspace = &noop_set_workspace;

        double W[ny_c * ny_c] = {0.0};
        for (int i = 0; i < ny_c; i++)
        {
            W[i * (ny_c + 1)] = 1.0 + i;
        }
        if (dense_W)
        {
            W[1] = 0.5;
            W[ny_c] = 0.5;
        }
        double scaling = 0.25;
        double y_ref_0[ny_c] = {0.1, -0.2, 0.3, 0.0, 0.5, -0.4};
        double y_ref_1[ny_c] = {1.3, 0.7, -0.9, 0.6, -0.1, 0.8};

        config.model_set(&config, dims, model, "scaling", &scaling);
        config.model_set(&config, dims, model, "W", W);
        if (is_nls)
        {
            config.model_set(&config, dims, model, "nls_y_fun_jac", &nls_fun);
            REQUIRE(static_cast<ocp_nlp_cost_nls_model *>(model)->outer_hess_is_diag ==
                    (dense_W ? 0.0 : 1.0));
        }
        else
        {
            double Vx[ny_c] = {1.0, 0.0, 0.5, -1.0, 2.0, 0.3};
            double Vu[ny_c] = {0.0, 1.0, -0.5, 0.7, 0.2, -1.5};
            double Vz[ny_c * 2] = {0.5, 0.2, 0.0, -0.4, 1.0, 0.1, -0.3, 0.4, 0.6, 0.0, -0.2, 0.9};
            config.model_set(&config, dims, model, "Vx", Vx);
            config.model_set(&config, dims, model, "Vu", Vu);
            config.model_set(&config, dims, model, "Vz", Vz);
            REQUIRE(static_cast<ocp_nlp_cost_ls_model *>(model)->outer_hess_is_diag ==
                    (dense_W ? 0.0 : 1.0));
        }

        struct blasfeo_dvec ux, z_alg, Z_qp;
        struct blasfeo_dmat RSQrq, dzdux_tran;
        blasfeo_allocate_dvec(2, &ux);
        blasfeo_allocate_dvec(2, &z_alg);
        blasfeo_allocate_dvec(2, &Z_qp);
        blasfeo_allocate_dmat(2, 2, &RSQrq);
        blasfeo_allocate_dmat(2, 2, &dzdux_tran);
        double ux_vals[2] = {0.4, -0.6};
        double z_vals[2] = {0.8, -0.5};
        double dzdux_vals[4] = {0.3, -0.7, 0.2, 0.9};
        blasfeo_pack_dvec(2, ux_vals, 1, &ux, 0);
        blasfeo_pack_dvec(2, z_vals, 1, &z_alg, 0);
        blasfeo_pack_dmat(2, 2, dzdux_vals, 2, &dzdux_tran, 0, 0);

        config.memory_set(&config, dims, mem, "ux_ptr", &ux);
        config.memory_set(&config, dims, mem, "z_alg_ptr", &z_alg);
        config.memory_set(&config, dims, mem, "dzdux_tran_ptr", &dzdux_tran);
        config.memory_set(&config, dims, mem, "RSQrq_ptr", &RSQrq);
        config.memory_set(&config, dims, mem, "Z_ptr", &Z_qp);

        config.precompute(&config, dims, model, opts, mem, work);
        config.initialize(&config, dims, model, opts, mem, work);

        auto *grad_vec = static_cast<struct blasfeo_dvec *>(config.memory_get(mem, "grad"));
        auto *fun_ptr = static_cast<double *>(config.memory_get(mem, "fun"));

        // Preparation with y_ref_0
        config.model_set(&config, dims, model, "y_ref", y_ref_0);
        config.update_qp_matrices(&config, dims, model, opts, mem, work);
        double grad_prep[2];
        blasfeo_unpack_dvec(2, grad_vec, 0, grad_prep, 1);

        // Feedback with y_ref_1
        config.model_set(&config, dims, model, "y_ref", y_ref_1);
        config.update_qp_vectors(&config, dims, model, opts, mem, work);
        double grad_from_vectors[2];
        blasfeo_unpack_dvec(2, grad_vec, 0, grad_from_vectors, 1);

        // Full update with y_ref_1
        config.update_qp_matrices(&config, dims, model, opts, mem, work);
        double grad_from_matrices[2];
        blasfeo_unpack_dvec(2, grad_vec, 0, grad_from_matrices, 1);

        for (int i = 0; i < 2; i++)
        {
            CHECK(grad_from_vectors[i] == Approx(grad_from_matrices[i]).margin(1e-12));
            CHECK(std::abs(grad_from_vectors[i] - grad_prep[i]) > 1e-2);
        }

        if (!is_nls)
        {
            // compute_fun eliminates z via y_ref_tilde instead of y_eval
            const double fun_from_matrices = *fun_ptr;
            config.compute_fun(&config, dims, model, opts, mem, work);
            CHECK(fun_from_matrices == Approx(*fun_ptr).margin(1e-12));
        }

        blasfeo_free_dmat(&dzdux_tran);
        blasfeo_free_dmat(&RSQrq);
        blasfeo_free_dvec(&Z_qp);
        blasfeo_free_dvec(&z_alg);
        blasfeo_free_dvec(&ux);
    };

    SECTION("LINEAR_LS, diagonal W, nz > 0") { verify_ny6(LINEAR_LS, false); }
    SECTION("LINEAR_LS, dense W, nz > 0") { verify_ny6(LINEAR_LS, true); }
    SECTION("NONLINEAR_LS, diagonal W") { verify_ny6(NONLINEAR_LS, false); }
    SECTION("NONLINEAR_LS, dense W") { verify_ny6(NONLINEAR_LS, true); }
}

TEST_CASE("CONL y_ref update is exact for non-quadratic outer loss",
          "[rti_yref]")
{
    ocp_nlp_cost_config config;
    ocp_nlp_cost_conl_config_initialize_default(&config, 0);

    void *dims_mem = std::malloc(config.dims_calculate_size(&config));
    void *dims = config.dims_assign(&config, dims_mem);
    int nx = 1, nu = 1, nz = 2, ny = 2, ns = 1;
    config.dims_set(&config, dims, "nx", &nx);
    config.dims_set(&config, dims, "nu", &nu);
    config.dims_set(&config, dims, "nz", &nz);
    config.dims_set(&config, dims, "ny", &ny);
    config.dims_set(&config, dims, "ns", &ns);

    void *model_mem = std::malloc(config.model_calculate_size(&config, dims));
    void *model = config.model_assign(&config, dims, model_mem);

    void *opts_mem = std::malloc(config.opts_calculate_size(&config, dims));
    void *opts = config.opts_assign(&config, dims, opts_mem);
    config.opts_initialize_default(&config, dims, opts);
    config.opts_update(&config, dims, opts);

    void *mem_buf = std::malloc(config.memory_calculate_size(&config, dims, opts));
    void *mem = config.memory_assign(&config, dims, opts, mem_buf);
    void *work_buf = std::malloc(config.workspace_calculate_size(&config, dims, opts));

    ConlDaeFun conl_dae_fun{};
    conl_dae_fun.quadratic_only = false;
    conl_dae_fun.dense_hess = true;
    conl_dae_fun.base.evaluate = &eval_conl_dae_fun_jac_hess;
    conl_dae_fun.base.get_external_workspace_requirement = &zero_workspace_req;
    conl_dae_fun.base.set_external_workspace = &noop_set_workspace;

    ConlDaeFun conl_dae_fun_grad = conl_dae_fun;
    conl_dae_fun_grad.base.evaluate = &eval_conl_fun_grad<eval_conl_dae_fun_jac_hess, 2, 2, 2>;

    double scaling = 0.25;
    double Z_slack[1] = {4.0};
    double z_slack[1] = {0.5};
    double y_ref_0[2] = {0.1, -0.2};
    double y_ref_1[2] = {1.3, 0.7};
    double y_ref_2[2] = {-0.8, 0.4};

    config.model_set(&config, dims, model, "scaling", &scaling);
    config.model_set(&config, dims, model, "Zl", Z_slack);
    config.model_set(&config, dims, model, "Zu", Z_slack);
    config.model_set(&config, dims, model, "zl", z_slack);
    config.model_set(&config, dims, model, "zu", z_slack);
    config.model_set(&config, dims, model, "conl_cost_fun_jac_hess", &conl_dae_fun.base);
    config.model_set(&config, dims, model, "conl_cost_fun_grad", &conl_dae_fun_grad.base);

    struct blasfeo_dvec ux, z_alg, Z_qp;
    struct blasfeo_dmat RSQrq, dzdux_tran;
    blasfeo_allocate_dvec(nu + nx + 2 * ns, &ux);
    blasfeo_allocate_dvec(nz, &z_alg);
    blasfeo_allocate_dvec(2 * ns, &Z_qp);
    blasfeo_allocate_dmat(nu + nx, nu + nx, &RSQrq);
    blasfeo_allocate_dmat(nu + nx, nz, &dzdux_tran);

    double ux_vals[4] = {0.4, -0.6, 0.2, 0.1};
    double z_vals[2] = {0.8, -0.5};
    double dzdux_vals[4] = {0.3, -0.7, 0.2, 0.9};
    blasfeo_pack_dvec(4, ux_vals, 1, &ux, 0);
    blasfeo_pack_dvec(2, z_vals, 1, &z_alg, 0);
    blasfeo_pack_dmat(2, 2, dzdux_vals, 2, &dzdux_tran, 0, 0);
    blasfeo_dgese(2, 2, 0.0, &RSQrq, 0, 0);

    config.memory_set(&config, dims, mem, "ux_ptr", &ux);
    config.memory_set(&config, dims, mem, "z_alg_ptr", &z_alg);
    config.memory_set(&config, dims, mem, "dzdux_tran_ptr", &dzdux_tran);
    config.memory_set(&config, dims, mem, "RSQrq_ptr", &RSQrq);
    config.memory_set(&config, dims, mem, "Z_ptr", &Z_qp);

    config.precompute(&config, dims, model, opts, mem, work_buf);
    config.initialize(&config, dims, model, opts, mem, work_buf);

    // Output of the inner function at (ux, z_alg)
    const double y[2] = {
        ux_vals[1] + 0.5 * z_vals[0] - 0.3 * z_vals[1],
        ux_vals[0] + 0.25 * z_vals[0] + 0.4 * z_vals[1],
    };
    // Jt_ux_tilde = Jt_ux + dzdux_tran * Jt_z (rows [u0; x0], cols [y0, y1])
    const double Jt_ux_tilde[2][2] = {
        {0.0 + dzdux_vals[0] * 0.5 + dzdux_vals[2] * (-0.3),
         1.0 + dzdux_vals[0] * 0.25 + dzdux_vals[2] * 0.4},
        {1.0 + dzdux_vals[1] * 0.5 + dzdux_vals[3] * (-0.3),
         0.0 + dzdux_vals[1] * 0.25 + dzdux_vals[3] * 0.4},
    };

    auto *grad_vec = static_cast<struct blasfeo_dvec *>(config.memory_get(mem, "grad"));

    auto check_grad_at = [&](const double y_ref_new[2]) {
        const double r[2] = {y[0] - y_ref_new[0], y[1] - y_ref_new[1]};
        const double g_outer[2] = {
            3.0 * r[0] + 0.5 * r[1] + r[0] * r[0] * r[0],
            0.5 * r[0] + 2.0 * r[1] + r[1] * r[1] * r[1],
        };
        const double expected_grad[4] = {
            scaling * (Jt_ux_tilde[0][0] * g_outer[0] + Jt_ux_tilde[0][1] * g_outer[1]),
            scaling * (Jt_ux_tilde[1][0] * g_outer[0] + Jt_ux_tilde[1][1] * g_outer[1]),
            scaling * (Z_slack[0] * ux_vals[2] + z_slack[0]),
            scaling * (Z_slack[0] * ux_vals[3] + z_slack[0]),
        };

        double actual_grad[4];
        blasfeo_unpack_dvec(4, grad_vec, 0, actual_grad, 1);
        for (int i = 0; i < 4; i++)
        {
            CHECK(actual_grad[i] == Approx(expected_grad[i]).margin(1e-12));
        }
    };

    // Preparation phase at y_ref_0
    config.model_set(&config, dims, model, "y_ref", y_ref_0);
    config.update_qp_matrices(&config, dims, model, opts, mem, work_buf);
    REQUIRE(conl_dae_fun.calls == 1);
    REQUIRE(conl_dae_fun_grad.calls == 0);
    check_grad_at(y_ref_0);
    const auto *fun = static_cast<double *>(config.memory_get(mem, "fun"));
    const double fun_prep = *fun;

    // Consecutive y_ref updates, including reverting to y_ref_0:
    // one gradient evaluation each, no evaluation of Jacobians and Hessian, cost value is not modified
    int expected_grad_calls = 0;
    for (double *y_ref_new : {y_ref_1, y_ref_2, y_ref_0})
    {
        config.model_set(&config, dims, model, "y_ref", y_ref_new);
        config.update_qp_vectors(&config, dims, model, opts, mem, work_buf);
        expected_grad_calls++;
        CHECK(conl_dae_fun.calls == 1);
        CHECK(conl_dae_fun_grad.calls == expected_grad_calls);
        CHECK(*fun == fun_prep);
        check_grad_at(y_ref_new);
    }

    // Unchanged y_ref: no evaluation
    config.update_qp_vectors(&config, dims, model, opts, mem, work_buf);
    CHECK(conl_dae_fun_grad.calls == expected_grad_calls);

    blasfeo_free_dmat(&dzdux_tran);
    blasfeo_free_dmat(&RSQrq);
    blasfeo_free_dvec(&Z_qp);
    blasfeo_free_dvec(&z_alg);
    blasfeo_free_dvec(&ux);
    std::free(work_buf);
    std::free(mem_buf);
    std::free(opts_mem);
    std::free(model_mem);
    std::free(dims_mem);
}
