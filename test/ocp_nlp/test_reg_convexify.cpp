/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#include <cmath>
#include <cstdlib>

#include "acados/ocp_nlp/ocp_nlp_reg_convexify.h"
#include "acados/ocp_nlp/ocp_nlp_reg_project_reduc_hess.h"
#include "acados/utils/math.h"
#include "blasfeo_d_aux.h"
#include "blasfeo_d_aux_ext_dep.h"
#include "catch/include/catch.hpp"


namespace
{

class ConvexifyFixture
{
 public:
    ConvexifyFixture()
    {
        config_memory_ = std::malloc(ocp_nlp_reg_config_calculate_size());
        config_ = static_cast<ocp_nlp_reg_config *>(ocp_nlp_reg_config_assign(config_memory_));
        ocp_nlp_reg_convexify_config_initialize_default(config_);

        constexpr int N = 1;
        dims_memory_ = std::malloc(config_->dims_calculate_size(N));
        dims_ = config_->dims_assign(N, dims_memory_);
        dims_->nx[0] = 1;
        dims_->nx[1] = 1;
        dims_->nu[0] = 2;
        dims_->nu[1] = 0;

        opts_memory_ = std::malloc(config_->opts_calculate_size());
        opts_ = config_->opts_assign(opts_memory_);
        config_->opts_initialize_default(config_, dims_, opts_);

        memory_memory_ = std::malloc(config_->memory_calculate_size(config_, dims_, opts_));
        memory_ = config_->memory_assign(config_, dims_, opts_, memory_memory_);

        blasfeo_allocate_dmat(4, 3, &RSQrq_[0]);
        blasfeo_allocate_dmat(2, 1, &RSQrq_[1]);
        blasfeo_allocate_dmat(4, 1, &BAbt_[0]);
        blasfeo_allocate_dvec(3, &rq_[0]);
        blasfeo_allocate_dvec(1, &rq_[1]);
        blasfeo_allocate_dvec(1, &b_[0]);

        blasfeo_dgese(4, 3, 0.0, &RSQrq_[0], 0, 0);
        blasfeo_dgese(2, 1, 0.0, &RSQrq_[1], 0, 0);
        blasfeo_dgese(4, 1, 0.0, &BAbt_[0], 0, 0);
        blasfeo_dvecse(3, 0.0, &rq_[0], 0);
        blasfeo_dvecse(1, 0.0, &rq_[1], 0);
        blasfeo_dvecse(1, 0.0, &b_[0], 0);

        // Construct a control Hessian that becomes indefinite after the lower-triangular update.
        // Convexify should detect and regularize it. R = [[0.25, -0.75], [-0.75, 0.25]]
        const double delta = static_cast<ocp_nlp_reg_convexify_opts *>(opts_)->delta;
        BLASFEO_DMATEL(&RSQrq_[0], 0, 0) = 1.0;
        BLASFEO_DMATEL(&RSQrq_[0], 1, 1) = 1.0;
        BLASFEO_DMATEL(&RSQrq_[0], 2, 2) = 1.0;
        BLASFEO_DMATEL(&RSQrq_[1], 0, 0) = delta - 0.75;
        BLASFEO_DMATEL(&BAbt_[0], 0, 0) = 1.0;
        BLASFEO_DMATEL(&BAbt_[0], 1, 0) = 1.0;

        config_->memory_set(config_, dims_, memory_, "RSQrq_ptr", RSQrq_);
        config_->memory_set(config_, dims_, memory_, "rq_ptr", rq_);
        config_->memory_set(config_, dims_, memory_, "BAbt_ptr", BAbt_);
        config_->memory_set(config_, dims_, memory_, "b_ptr", b_);
    }

    ~ConvexifyFixture()
    {
        blasfeo_free_dvec(&b_[0]);
        blasfeo_free_dvec(&rq_[1]);
        blasfeo_free_dvec(&rq_[0]);
        blasfeo_free_dmat(&BAbt_[0]);
        blasfeo_free_dmat(&RSQrq_[1]);
        blasfeo_free_dmat(&RSQrq_[0]);
        std::free(memory_memory_);
        std::free(opts_memory_);
        std::free(dims_memory_);
        std::free(config_memory_);
    }

    void regularize() { config_->regularize(config_, dims_, opts_, memory_); }

    void regularize_lhs() { config_->regularize_lhs(config_, dims_, opts_, memory_); }

    void regularize_rhs() { config_->regularize_rhs(config_, dims_, opts_, memory_); }

    void check_control_hessian(const char *phase) const
    {
        const double r00 = BLASFEO_DMATEL(&RSQrq_[0], 0, 0);
        const double r10 = BLASFEO_DMATEL(&RSQrq_[0], 1, 0);
        const double r11 = BLASFEO_DMATEL(&RSQrq_[0], 1, 1);
        const double r01 = r10; // only lower triangular is stored

        INFO(phase);
        // INFO("regularized result is \nRSQ[0]");
        // blasfeo_print_dmat(3, 3, (blasfeo_dmat *)&RSQrq_[0], 0, 0);
        // INFO("\nRSQ[1]");
        // blasfeo_print_dmat(1, 1, (blasfeo_dmat *)&RSQrq_[1], 0, 0);

        CHECK(std::isfinite(r00));
        CHECK(std::isfinite(r01));
        CHECK(std::isfinite(r10));
        CHECK(std::isfinite(r11));
        CHECK(r01 == Approx(r10).margin(1e-12));
        CHECK(r00 > 0.0);
        CHECK(r11 > 0.0);
        CHECK(r00 * r11 - r10 * r10 > 0.0);
    }

 private:
    void *config_memory_;
    void *dims_memory_;
    void *opts_memory_;
    void *memory_memory_;
    ocp_nlp_reg_config *config_;
    ocp_nlp_reg_dims *dims_;
    void *opts_;
    void *memory_;
    struct blasfeo_dmat RSQrq_[2];
    struct blasfeo_dmat BAbt_[1];
    struct blasfeo_dvec rq_[2];
    struct blasfeo_dvec b_[1];
};

}  // namespace


TEST_CASE("convexify uses the updated lower triangle", "[convexify]")
{
    ConvexifyFixture fixture;

    SECTION("full regularization")
    {
        fixture.regularize();
        fixture.check_control_hessian("after regularize");
    }

    SECTION("split regularization")
    {
        fixture.regularize_lhs();
        fixture.check_control_hessian("after regularize_lhs");
        fixture.regularize_rhs();
        fixture.check_control_hessian("after regularize_rhs");
    }
}


TEST_CASE("project_reduc_hess symmetric pivoting", "[project_reduc_hess]")
{
    // Two-stage OCP with N = 2:
    //   stage 0: nu=3, nx=2 (large PD Hessian)
    //   stage 1: nu=4, nx=1 (indefinite R_1 with well-conditioned nonzero pivots
    //                        triggering diagonal pivoting at jj >= 1)
    //   stage 2: nu=0, nx=2 (exercises nu[ss] == 0 path)
    void *cfg_mem = std::malloc(ocp_nlp_reg_config_calculate_size());
    ocp_nlp_reg_config *cfg = static_cast<ocp_nlp_reg_config *>(ocp_nlp_reg_config_assign(cfg_mem));
    ocp_nlp_reg_project_reduc_hess_config_initialize_default(cfg);

    constexpr int N = 2;
    void *dims_mem = std::malloc(cfg->dims_calculate_size(N));
    ocp_nlp_reg_dims *dims = cfg->dims_assign(N, dims_mem);
    dims->nu[0] = 3; dims->nx[0] = 2;
    dims->nu[1] = 4; dims->nx[1] = 1;
    dims->nu[2] = 0; dims->nx[2] = 2;

    void *opts_mem = std::malloc(cfg->opts_calculate_size());
    ocp_nlp_reg_project_reduc_hess_opts *opts =
        static_cast<ocp_nlp_reg_project_reduc_hess_opts *>(cfg->opts_assign(opts_mem));
    cfg->opts_initialize_default(cfg, dims, opts);

    void *mem_mem = std::malloc(cfg->memory_calculate_size(cfg, dims, opts));
    void *mem = cfg->memory_assign(cfg, dims, opts, mem_mem);

    struct blasfeo_dmat RSQrq[N + 1];
    struct blasfeo_dmat BAbt[N];
    blasfeo_allocate_dmat(5, 5, &RSQrq[0]);
    blasfeo_allocate_dmat(5, 5, &RSQrq[1]);
    blasfeo_allocate_dmat(2, 2, &RSQrq[2]);
    blasfeo_allocate_dmat(5, 1, &BAbt[0]);
    blasfeo_allocate_dmat(5, 2, &BAbt[1]);

    const double R1[4][4] = {
        { 1.0, 0.5,    0.2,     0.0    },
        { 0.5, 2.0,    1.0,     0.5    },
        { 0.2, 1.0,    2.3965,  1.0515 },
        { 0.0, 0.5,    1.0515, -0.5435 },
    };
    const double S1[4] = {0.5, -0.3, 0.7, -0.4};
    const double Q1 = 2.0;
    const double B1[2][4] = {
        { 0.1, -0.2,  0.15, 0.05},
        {-0.1,  0.1, -0.05, 0.2 },
    };
    const double A1[2] = {0.3, -0.1};

    auto reset_problem = [&](bool with_dynamics)
    {
        blasfeo_dgese(5, 5, 0.0, &RSQrq[0], 0, 0);
        blasfeo_dgese(5, 5, 0.0, &RSQrq[1], 0, 0);
        blasfeo_dgese(2, 2, 0.0, &RSQrq[2], 0, 0);
        blasfeo_dgese(5, 1, 0.0, &BAbt[0], 0, 0);
        blasfeo_dgese(5, 2, 0.0, &BAbt[1], 0, 0);

        for (int i = 0; i < 5; i++) BLASFEO_DMATEL(&RSQrq[0], i, i) = 1000.0;
        BLASFEO_DMATEL(&BAbt[0], 0, 0) = 1.0;
        BLASFEO_DMATEL(&BAbt[0], 1, 0) = 0.5;
        BLASFEO_DMATEL(&BAbt[0], 2, 0) = -0.5;
        BLASFEO_DMATEL(&BAbt[0], 3, 0) = 0.8;
        BLASFEO_DMATEL(&BAbt[0], 4, 0) = -0.6;

        for (int j = 0; j < 4; j++)
        {
            for (int i = j; i < 4; i++)
                BLASFEO_DMATEL(&RSQrq[1], i, j) = R1[i][j];
            BLASFEO_DMATEL(&RSQrq[1], 4, j) = S1[j];
        }
        BLASFEO_DMATEL(&RSQrq[1], 4, 4) = Q1;

        if (with_dynamics)
        {
            for (int j = 0; j < 4; j++)
            {
                BLASFEO_DMATEL(&BAbt[1], j, 0) = B1[0][j];
                BLASFEO_DMATEL(&BAbt[1], j, 1) = B1[1][j];
            }
            BLASFEO_DMATEL(&BAbt[1], 4, 0) = A1[0];
            BLASFEO_DMATEL(&BAbt[1], 4, 1) = A1[1];
        }

        BLASFEO_DMATEL(&RSQrq[2], 0, 0) = 1.0;
        BLASFEO_DMATEL(&RSQrq[2], 1, 1) = 1.0;
    };

    char field_rsq[] = "RSQrq_ptr";
    char field_bab[] = "BAbt_ptr";
    char field_piv[] = "pivoting";

    reset_problem(true);
    cfg->memory_set(cfg, dims, mem, field_rsq, RSQrq);
    cfg->memory_set(cfg, dims, mem, field_bab, BAbt);

    // Reference solution with pivoting = 0
    int piv_off = 0;
    cfg->opts_set(cfg, opts, field_piv, &piv_off);
    cfg->regularize(cfg, dims, opts, mem);

    double RSQ1_nopiv_dyn[5][5];
    for (int j = 0; j < 5; j++)
        for (int i = j; i < 5; i++)
            RSQ1_nopiv_dyn[i][j] = BLASFEO_DMATEL(&RSQrq[1], i, j);

    // Reference solution without stage-1 dynamics coupling (BAbt[1] = 0)
    reset_problem(false);
    cfg->regularize(cfg, dims, opts, mem);
    double RSQ1_nopiv_nodyn[5][5];
    for (int j = 0; j < 5; j++)
        for (int i = j; i < 5; i++)
            RSQ1_nopiv_nodyn[i][j] = BLASFEO_DMATEL(&RSQrq[1], i, j);

    SECTION("pivoting = 1 matches pivoting = 0 with nonzero BAbt coupling")
    {
        reset_problem(true);
        int piv_on = 1;
        cfg->opts_set(cfg, opts, field_piv, &piv_on);
        cfg->regularize(cfg, dims, opts, mem);

        for (int j = 0; j < 5; j++)
            for (int i = j; i < 5; i++)
                CHECK(std::fabs(BLASFEO_DMATEL(&RSQrq[1], i, j) - RSQ1_nopiv_dyn[i][j]) < 1e-10);
        CHECK(std::fabs(BLASFEO_DMATEL(&RSQrq[1], 4, 4) - 2870.9515552075) < 1e-7);
    }

    SECTION("pivoting = 1 matches pivoting = 0 with BAbt[1] = 0 and makes R_1_reg PD")
    {
        reset_problem(false);
        int piv_on = 1;
        cfg->opts_set(cfg, opts, field_piv, &piv_on);
        cfg->regularize(cfg, dims, opts, mem);

        for (int j = 0; j < 5; j++)
            for (int i = j; i < 5; i++)
                CHECK(std::fabs(BLASFEO_DMATEL(&RSQrq[1], i, j) - RSQ1_nopiv_nodyn[i][j]) < 1e-10);

        double R1_reg[16], V[16], d[4], e[4];
        for (int j = 0; j < 4; j++)
            for (int i = 0; i < 4; i++)
                R1_reg[j * 4 + i] = BLASFEO_DMATEL(&RSQrq[1], i > j ? i : j, i < j ? i : j);
        acados_eigen_decomposition(4, R1_reg, V, d, e);
        for (int i = 0; i < 4; i++)
            CHECK(d[i] >= opts->min_eig - 1e-10);
    }

    SECTION("split regularize_lhs with pivoting = 1 matches pivoting = 0")
    {
        reset_problem(true);
        int piv_on = 1;
        cfg->opts_set(cfg, opts, field_piv, &piv_on);
        cfg->regularize_lhs(cfg, dims, opts, mem);

        for (int j = 0; j < 5; j++)
            for (int i = j; i < 5; i++)
                CHECK(std::fabs(BLASFEO_DMATEL(&RSQrq[1], i, j) - RSQ1_nopiv_dyn[i][j]) < 1e-10);
    }

    blasfeo_free_dmat(&BAbt[1]);
    blasfeo_free_dmat(&BAbt[0]);
    blasfeo_free_dmat(&RSQrq[2]);
    blasfeo_free_dmat(&RSQrq[1]);
    blasfeo_free_dmat(&RSQrq[0]);
    std::free(mem_mem);
    std::free(opts_mem);
    std::free(dims_mem);
    std::free(cfg_mem);
}
