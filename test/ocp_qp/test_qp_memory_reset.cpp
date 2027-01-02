/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */


#include <cmath>
#include <cstdlib>
#include <cstring>
#include <vector>

#include "blasfeo_d_aux.h"
#include "catch/include/catch.hpp"

#include "acados/dense_qp/dense_qp_common.h"
#include "acados/dense_qp/dense_qp_hpipm.h"
#include "acados/ocp_qp/ocp_qp_common.h"
#include "acados/ocp_qp/ocp_qp_xcond_solver.h"
#ifdef ACADOS_WITH_DAQP
#include "acados/ocp_qp/ocp_qp_daqp.h"
#endif
#ifdef ACADOS_WITH_OSQP
#include "acados/ocp_qp/ocp_qp_osqp.h"
#endif
#ifdef ACADOS_WITH_QPDUNES
#include "acados/ocp_qp/ocp_qp_qpdunes.h"
#endif
#include "acados_c/dense_qp_interface.h"
#include "acados_c/ocp_qp_interface.h"

namespace {

void init_simple_ocp_dims(ocp_qp_xcond_solver_config *config,
                          ocp_qp_xcond_solver_dims *dims, int N, int nx, int nu)
{
    int z = 0;
    for (int ii = 0; ii <= N; ii++)
    {
        int nxi = nx;
        int nui = (ii < N) ? nu : 0;
        config->dims_set(config, dims, ii, "nx", &nxi);
        config->dims_set(config, dims, ii, "nu", &nui);
        config->dims_set(config, dims, ii, "nbx", &z);
        config->dims_set(config, dims, ii, "nbu", &z);
        config->dims_set(config, dims, ii, "ng", &z);
        config->dims_set(config, dims, ii, "ns", &z);
    }
}

ocp_qp_in *build_simple_ocp_qp(ocp_qp_dims *dim, int N, int nx, int nu, double xN_ref)
{
    ocp_qp_in *qp_in = ocp_qp_in_create(dim);
    for (int ii = 0; ii < N; ii++)
    {
        blasfeo_dgese(nx + nu, nx + nu, 0.0, &qp_in->RSQrq[ii], 0, 0);
        for (int k = 0; k < nx + nu; k++)
            BLASFEO_DMATEL(&qp_in->RSQrq[ii], k, k) = 2.0;
        blasfeo_dvecse(nx + nu, 0.0, &qp_in->rqz[ii], 0);

        blasfeo_dgese(nx, nx + nu, 0.0, &qp_in->BAbt[ii], 0, 0);
        BLASFEO_DMATEL(&qp_in->BAbt[ii], 0, 0) = 1.0;
        BLASFEO_DMATEL(&qp_in->BAbt[ii], 1, 1) = 1.0;
        blasfeo_dvecse(nx, 0.0, &qp_in->b[ii], 0);
    }
    blasfeo_dgese(nx, nx, 0.0, &qp_in->RSQrq[N], 0, 0);
    for (int k = 0; k < nx; k++)
        BLASFEO_DMATEL(&qp_in->RSQrq[N], k, k) = 2.0;
    blasfeo_dvecse(nx, -xN_ref, &qp_in->rqz[N], 0);
    return qp_in;
}

double max_ux_diff(const ocp_qp_out *a, const ocp_qp_out *b, const ocp_qp_dims *dim)
{
    double max_diff = 0.0;
    for (int ii = 0; ii <= dim->N; ii++)
    {
        int n = dim->nx[ii] + dim->nu[ii];
        for (int k = 0; k < n; k++)
        {
            double d = std::fabs(BLASFEO_DVECEL(&a->ux[ii], k) - BLASFEO_DVECEL(&b->ux[ii], k));
            if (d > max_diff) max_diff = d;
        }
    }
    return max_diff;
}

}  // namespace

TEST_CASE("ocp_qp_xcond_solver_memory_reset frees heap state and solves identically",
          "[qp_memory_reset]")
{
    const int N = 5;
    const int nx = 2;
    const int nu = 1;

    std::vector<ocp_qp_solver_t> solvers = {
        PARTIAL_CONDENSING_HPIPM,
        FULL_CONDENSING_HPIPM,
#ifdef ACADOS_WITH_DAQP
        PARTIAL_CONDENSING_DAQP,
#endif
#ifdef ACADOS_WITH_OSQP
        PARTIAL_CONDENSING_OSQP,
#endif
#ifdef ACADOS_WITH_QPDUNES
        PARTIAL_CONDENSING_QPDUNES,
#endif
    };

    for (ocp_qp_solver_t solver_type : solvers)
    {
        ocp_qp_solver_plan_t plan;
        plan.qp_solver = solver_type;

        ocp_qp_xcond_solver_config *config = ocp_qp_xcond_solver_config_create(plan);
        ocp_qp_xcond_solver_dims *dims = ocp_qp_xcond_solver_dims_create(config, N);
        init_simple_ocp_dims(config, dims, N, nx, nu);

        ocp_qp_in *qp_in = build_simple_ocp_qp(dims->orig_dims, N, nx, nu, 1.5);
        ocp_qp_out *qp_out_ref = ocp_qp_out_create(dims->orig_dims);
        ocp_qp_out *qp_out = ocp_qp_out_create(dims->orig_dims);

        void *opts = ocp_qp_xcond_solver_opts_create(config, dims);
        ocp_qp_solver *solver = ocp_qp_create(config, dims, opts);
        ocp_qp_xcond_solver_memory *smem = (ocp_qp_xcond_solver_memory *) solver->mem;

        // Reference solve on fresh solver
        REQUIRE(ocp_qp_solve(solver, qp_in, qp_out_ref) == 0);

        // Multiple resets in a row (including double terminate) must not crash or leak
        REQUIRE_NOTHROW(solver->config->terminate(solver->config, solver->mem, solver->work));
        REQUIRE_NOTHROW(solver->config->terminate(solver->config, solver->mem, solver->work));
        REQUIRE_NOTHROW(solver->config->memory_reset(solver->config, dims, qp_in, qp_out,
                                                     opts, solver->mem, solver->work));
        REQUIRE_NOTHROW(solver->config->memory_reset(solver->config, dims, qp_in, qp_out,
                                                     opts, solver->mem, solver->work));

#ifdef ACADOS_WITH_OSQP
        if (solver_type == PARTIAL_CONDENSING_OSQP)
        {
            ocp_qp_osqp_memory *omem = (ocp_qp_osqp_memory *) smem->solver_memory;
            REQUIRE(omem->osqp_solver == nullptr);
            REQUIRE(omem->first_run == 1);
        }
#endif
#ifdef ACADOS_WITH_DAQP
        if (solver_type == PARTIAL_CONDENSING_DAQP)
        {
            ocp_qp_daqp_memory *dmem = (ocp_qp_daqp_memory *) smem->solver_memory;
            REQUIRE(dmem->setup_done == 0);
        }
#endif

        // Solve with different RHS, then reset and verify exact match to fresh reference
        blasfeo_dvecse(nx, -4.0, &qp_in->rqz[N], 0);
        REQUIRE(ocp_qp_solve(solver, qp_in, qp_out) == 0);
        REQUIRE(max_ux_diff(qp_out_ref, qp_out, dims->orig_dims) > 0.1);

        blasfeo_dvecse(nx, -1.5, &qp_in->rqz[N], 0);
        REQUIRE_NOTHROW(solver->config->memory_reset(solver->config, dims, qp_in, qp_out,
                                                     opts, solver->mem, solver->work));
        REQUIRE(ocp_qp_solve(solver, qp_in, qp_out) == 0);
        REQUIRE(max_ux_diff(qp_out_ref, qp_out, dims->orig_dims) < 1e-8);

#ifdef ACADOS_WITH_QPDUNES
        if (solver_type == PARTIAL_CONDENSING_QPDUNES)
        {
            ocp_qp_qpdunes_memory *qmem = (ocp_qp_qpdunes_memory *) smem->solver_memory;
            REQUIRE(qmem->qpData.intervals != nullptr);
            solver->config->terminate(solver->config, solver->mem, solver->work);
            REQUIRE(qmem->qpData.intervals == nullptr);
            // Second terminate is a safe no-op
            REQUIRE_NOTHROW(solver->config->terminate(solver->config, solver->mem, solver->work));
        }
#endif

        free(qp_in);
        free(qp_out_ref);
        free(qp_out);
        free(opts);
        free(solver);
        free(dims);
        free(config);
    }
}

#ifdef ACADOS_WITH_OSQP
TEST_CASE("ocp_qp_osqp_memory_reset resets solver cleanly without exit", "[qp_memory_reset]")
{
    const int N = 5, nx = 2, nu = 1;
    qp_solver_config *cfg = ocp_qp_xcond_solver_config_create((ocp_qp_solver_plan_t){ PARTIAL_CONDENSING_OSQP })->qp_solver;
    ocp_qp_dims *dims = ocp_qp_dims_create(N);
    dims->N = N;
    for (int i = 0; i <= N; i++)
    {
        dims->nx[i] = nx;
        dims->nu[i] = (i < N) ? nu : 0;
        dims->nb[i] = 0; dims->ng[i] = 0; dims->ns[i] = 0;
        dims->nbx[i] = 0; dims->nbu[i] = 0; dims->nbxe[i] = 0; dims->nbue[i] = 0; dims->nge[i] = 0;
    }

    ocp_qp_in *qp_in = build_simple_ocp_qp(dims, N, nx, nu, 1.0);
    ocp_qp_out *qp_out_ref = ocp_qp_out_create(dims);
    ocp_qp_out *qp_out = ocp_qp_out_create(dims);

    void *opts = std::calloc(1, cfg->opts_calculate_size(cfg, dims));
    cfg->opts_assign(cfg, dims, opts);
    cfg->opts_initialize_default(cfg, dims, opts);
    void *mem = std::calloc(1, cfg->memory_calculate_size(cfg, dims, opts));
    cfg->memory_assign(cfg, dims, opts, mem);
    void *work = std::calloc(1, cfg->workspace_calculate_size(cfg, dims, opts));

    REQUIRE(cfg->evaluate(cfg, qp_in, qp_out_ref, opts, mem, work) == 0);
    ocp_qp_osqp_memory *omem = (ocp_qp_osqp_memory *) mem;
    REQUIRE(omem->osqp_solver != nullptr);

    cfg->memory_reset(cfg, qp_in, qp_out, opts, mem, work);
    REQUIRE(omem->osqp_solver == nullptr);
    REQUIRE(omem->first_run == 1);

    blasfeo_dvecse(nx, -2.5, &qp_in->rqz[N], 0);
    REQUIRE(cfg->evaluate(cfg, qp_in, qp_out, opts, mem, work) == 0);
    REQUIRE(omem->osqp_solver != nullptr);

    blasfeo_dvecse(nx, -1.0, &qp_in->rqz[N], 0);
    cfg->memory_reset(cfg, qp_in, qp_out, opts, mem, work);
    REQUIRE(cfg->evaluate(cfg, qp_in, qp_out, opts, mem, work) == 0);
    REQUIRE(max_ux_diff(qp_out_ref, qp_out, dims) < 1e-8);

    cfg->terminate(cfg, mem, work);
    REQUIRE(omem->osqp_solver == nullptr);
    cfg->terminate(cfg, mem, work);

    std::free(qp_in);
    std::free(qp_out_ref);
    std::free(qp_out);
    std::free(opts);
    std::free(mem);
    std::free(work);
}
#endif

#ifdef ACADOS_WITH_QPDUNES
TEST_CASE("ocp_qp_qpdunes_memory_reset and terminate free qpData cleanly", "[qp_memory_reset]")
{
    const int N = 5, nx = 2, nu = 1;
    qp_solver_config *cfg = ocp_qp_xcond_solver_config_create((ocp_qp_solver_plan_t){ PARTIAL_CONDENSING_QPDUNES })->qp_solver;
    ocp_qp_dims *dims = ocp_qp_dims_create(N);
    dims->N = N;
    for (int i = 0; i <= N; i++)
    {
        dims->nx[i] = nx;
        dims->nu[i] = (i < N) ? nu : 0;
        dims->nb[i] = 0; dims->ng[i] = 0; dims->ns[i] = 0;
        dims->nbx[i] = 0; dims->nbu[i] = 0; dims->nbxe[i] = 0; dims->nbue[i] = 0; dims->nge[i] = 0;
    }

    ocp_qp_in *qp_in = build_simple_ocp_qp(dims, N, nx, nu, 1.0);
    ocp_qp_out *qp_out_ref = ocp_qp_out_create(dims);
    ocp_qp_out *qp_out = ocp_qp_out_create(dims);

    void *opts = std::calloc(1, cfg->opts_calculate_size(cfg, dims));
    cfg->opts_assign(cfg, dims, opts);
    cfg->opts_initialize_default(cfg, dims, opts);
    void *mem = std::calloc(1, cfg->memory_calculate_size(cfg, dims, opts));
    cfg->memory_assign(cfg, dims, opts, mem);
    void *work = std::calloc(1, cfg->workspace_calculate_size(cfg, dims, opts));

    ocp_qp_qpdunes_memory *qmem = (ocp_qp_qpdunes_memory *) mem;
    REQUIRE(qmem->qpData.intervals != nullptr);
    REQUIRE(cfg->evaluate(cfg, qp_in, qp_out_ref, opts, mem, work) == 0);

    cfg->terminate(cfg, mem, work);
    REQUIRE(qmem->qpData.intervals == nullptr);

    cfg->memory_reset(cfg, qp_in, qp_out, opts, mem, work);
    REQUIRE(qmem->firstRun == 1);
    REQUIRE(qmem->qpData.intervals != nullptr);
    REQUIRE(cfg->evaluate(cfg, qp_in, qp_out, opts, mem, work) == 0);
    REQUIRE(max_ux_diff(qp_out_ref, qp_out, dims) < 1e-6);

    cfg->terminate(cfg, mem, work);
    REQUIRE(qmem->qpData.intervals == nullptr);
    cfg->terminate(cfg, mem, work);

    std::free(qp_in);
    std::free(qp_out_ref);
    std::free(qp_out);
    std::free(opts);
    std::free(mem);
    std::free(work);
}
#endif

TEST_CASE("dense_qp_hpipm_memory_reset resets workspace cleanly without exit", "[qp_memory_reset]")
{
    const int nv = 3, ne = 1, nb = 0, ng = 0, ns = 0;
    qp_solver_config *cfg = ocp_qp_xcond_solver_config_create((ocp_qp_solver_plan_t){ FULL_CONDENSING_HPIPM })->qp_solver;
    dense_qp_dims *dims = dense_qp_dims_create();
    d_dense_qp_dim_set_all(nv, ne, nb, ng, ns, dims);

    dense_qp_in *qp_in = dense_qp_in_create(cfg, dims);
    dense_qp_out *qp_out_ref = dense_qp_out_create(cfg, dims);
    dense_qp_out *qp_out = dense_qp_out_create(cfg, dims);

    blasfeo_dgese(nv, nv, 0.0, qp_in->Hv, 0, 0);
    for (int i = 0; i < nv; i++) BLASFEO_DMATEL(qp_in->Hv, i, i) = 2.0;
    blasfeo_dvecse(nv, -1.0, qp_in->gz, 0);
    blasfeo_dvecse(ne, 0.0, qp_in->b, 0);

    void *opts = std::calloc(1, cfg->opts_calculate_size(cfg, dims));
    cfg->opts_assign(cfg, dims, opts);
    cfg->opts_initialize_default(cfg, dims, opts);
    void *mem = std::calloc(1, cfg->memory_calculate_size(cfg, dims, opts));
    cfg->memory_assign(cfg, dims, opts, mem);
    void *work = std::calloc(1, cfg->workspace_calculate_size(cfg, dims, opts));

    REQUIRE(cfg->evaluate(cfg, qp_in, qp_out_ref, opts, mem, work) == 0);

    blasfeo_dvecse(nv, -3.0, qp_in->gz, 0);
    REQUIRE(cfg->evaluate(cfg, qp_in, qp_out, opts, mem, work) == 0);

    blasfeo_dvecse(nv, -1.0, qp_in->gz, 0);
    cfg->memory_reset(cfg, qp_in, qp_out, opts, mem, work);
    REQUIRE(cfg->evaluate(cfg, qp_in, qp_out, opts, mem, work) == 0);
    for (int i = 0; i < nv; i++)
        REQUIRE(std::fabs(BLASFEO_DVECEL(qp_out_ref->v, i) - BLASFEO_DVECEL(qp_out->v, i)) < 1e-10);

    std::free(qp_in);
    std::free(qp_out_ref);
    std::free(qp_out);
    std::free(opts);
    std::free(mem);
    std::free(work);
    std::free(dims);
}
