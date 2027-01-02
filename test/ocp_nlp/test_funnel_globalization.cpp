/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#include <cstdlib>
#include <cstring>

#include "catch/include/catch.hpp"
#include "blasfeo_d_aux.h"

#include "acados/ocp_nlp/ocp_nlp_common.h"
#include "acados/ocp_nlp/ocp_nlp_constraints_common.h"
#include "acados/ocp_nlp/ocp_nlp_globalization_common.h"
#include "acados/ocp_nlp/ocp_nlp_globalization_funnel.h"
#include "acados/utils/mem.h"

namespace
{

struct blasfeo_dvec *dummy_constraints_memory_get_fun_ptr(void *memory_)
{
    (void) memory_;
    static double zero_buf[4] = {0.0, 0.0, 0.0, 0.0};
    static struct blasfeo_dvec zero_vec;
    zero_vec.mem = zero_buf;
    zero_vec.pa = zero_buf;
    zero_vec.m = 1;
    return &zero_vec;
}

void *dummy_cost_memory_get_fun(void *memory_, const char *field)
{
    (void) memory_;
    (void) field;
    static double zero = 0.0;
    return &zero;
}

}  // namespace

TEST_CASE("funnel_penalty_parameter_update", "[funnel]")
{
    ocp_nlp_globalization_funnel_opts opts;
    ocp_nlp_globalization_opts glob_opts;
    opts.globalization_opts = &glob_opts;
    opts.penalty_eta = 1e-6;
    opts.penalty_contraction = 0.5;
    opts.initial_penalty_parameter = 1.0;

    ocp_nlp_opts nlp_opts;
    memset(&nlp_opts, 0, sizeof(nlp_opts));
    nlp_opts.print_level = 0;

    SECTION("zero_infeasibility_reduction_with_negative_obj_reduction_does_not_zero_penalty")
    {
        ocp_nlp_globalization_funnel_memory mem;
        mem.penalty_parameter = 1.0;

        update_funnel_penalty_parameter(&mem, &opts, &nlp_opts, -0.5, 0.0);
        REQUIRE(mem.penalty_parameter == Approx(1.0).margin(1e-12));

        // Negative predicted infeasibility reduction should also not collapse penalty to zero.
        update_funnel_penalty_parameter(&mem, &opts, &nlp_opts, -0.5, -0.1);
        REQUIRE(mem.penalty_parameter == Approx(1.0).margin(1e-12));
    }

    SECTION("positive_infeasibility_reduction_contracts_penalty_normally")
    {
        ocp_nlp_globalization_funnel_memory mem;
        mem.penalty_parameter = 1.0;

        // 1.0 * (-2.0) + 1.0 = -1.0 < 1e-6 * 1.0 -> contract to min(0.5 * 1.0, ~1.0 / 2.0) = 0.5
        update_funnel_penalty_parameter(&mem, &opts, &nlp_opts, -2.0, 1.0);
        REQUIRE(mem.penalty_parameter == Approx(0.5).margin(1e-12));
    }
}

TEST_CASE("funnel_initial_penalty_parameter_is_honored", "[funnel]")
{
    ocp_nlp_globalization_config glob_cfg;
    ocp_nlp_globalization_funnel_config_initialize_default(&glob_cfg);

    ocp_nlp_constraints_config constr_cfg;
    memset(&constr_cfg, 0, sizeof(constr_cfg));
    constr_cfg.memory_get_fun_ptr = &dummy_constraints_memory_get_fun_ptr;
    ocp_nlp_constraints_config *constr_cfgs[1] = {&constr_cfg};

    ocp_nlp_cost_config cost_cfg;
    memset(&cost_cfg, 0, sizeof(cost_cfg));
    cost_cfg.memory_get = &dummy_cost_memory_get_fun;
    ocp_nlp_cost_config *cost_cfgs[1] = {&cost_cfg};

    ocp_nlp_config config;
    memset(&config, 0, sizeof(config));
    config.globalization = &glob_cfg;
    config.constraints = constr_cfgs;
    config.cost = cost_cfgs;

    ocp_nlp_dims dims;
    memset(&dims, 0, sizeof(dims));
    int zero = 0;
    dims.N = 0;
    dims.nx = &zero;
    dims.ni = &zero;

    void *raw_opts = calloc(1, glob_cfg.opts_calculate_size(&glob_cfg, &dims));
    ocp_nlp_globalization_funnel_opts *opts =
        (ocp_nlp_globalization_funnel_opts *) glob_cfg.opts_assign(&glob_cfg, &dims, raw_opts);
    glob_cfg.opts_initialize_default(&glob_cfg, &dims, opts);

    double init_pen = 0.25;
    glob_cfg.opts_set(&glob_cfg, opts, "funnel_initial_penalty_parameter", &init_pen);

    ocp_nlp_opts nlp_opts;
    memset(&nlp_opts, 0, sizeof(nlp_opts));
    nlp_opts.globalization = opts;

    ocp_nlp_memory nlp_mem;
    memset(&nlp_mem, 0, sizeof(nlp_mem));
    void *dummy_constr_mems[1] = {NULL};
    nlp_mem.constraints = dummy_constr_mems;
    // Matches ocp_nlp_sqp() setting objective_multiplier = 1.0 before initialize_memory().
    nlp_mem.objective_multiplier = 1.0;

    void *raw_mem = calloc(1, glob_cfg.memory_calculate_size(&glob_cfg, &dims));
    nlp_mem.globalization = glob_cfg.memory_assign(&glob_cfg, &dims, raw_mem);

    // Set penalty_parameter to a sentinel value to verify initialize_memory applies init_pen.
    ((ocp_nlp_globalization_funnel_memory *) nlp_mem.globalization)->penalty_parameter = 0.99;
    config.globalization->initialize_memory(&config, &dims, &nlp_mem, &nlp_opts);

    ocp_nlp_globalization_funnel_memory *fmem =
        (ocp_nlp_globalization_funnel_memory *) nlp_mem.globalization;
    REQUIRE(fmem->penalty_parameter == Approx(init_pen).margin(1e-15));
    REQUIRE(nlp_mem.objective_multiplier == Approx(init_pen).margin(1e-15));

    // Verify memory_reset also restores initial_penalty_parameter and keeps multiplier in sync.
    fmem->penalty_parameter = 0.75;
    nlp_mem.objective_multiplier = 0.75;
    config.globalization->memory_reset(&config, &dims, &nlp_opts, &nlp_mem, NULL);
    REQUIRE(fmem->penalty_parameter == Approx(init_pen).margin(1e-15));
    REQUIRE(nlp_mem.objective_multiplier == Approx(init_pen).margin(1e-15));

    free(raw_mem);
    free(raw_opts);
}
