{% import "common/casadi_declarations.in.h" as casadi %}
/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#ifndef {{ name }}_p_global_PRECOMPUTE_FUN
#define {{ name }}_p_global_PRECOMPUTE_FUN

#ifdef __cplusplus
extern "C" {
#endif

{{ casadi::casadi(name=name ~ "_p_global_precompute_fun") }}

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif  // {{ name }}_p_global_PRECOMPUTE_FUN
