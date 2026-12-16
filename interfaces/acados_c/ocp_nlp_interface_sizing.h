/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

/*
 * Opt-in C99 / C++14 constexpr sizing helpers for acados_c OCP NLP plans.
 *
 * Example zero-malloc C++14 static-memory usage:
 *
 *   constexpr acados_size_t kOutBytes = ocp_nlp_plan_out_calculate_size(&plan, &dims);
 *   static_assert(kOutBytes <= kEmbeddedRamBudget, "ocp_nlp_out exceeds RAM budget");
 *   alignas(64) static unsigned char out_raw_memory[kOutBytes] = {};
 *   ocp_nlp_out *out = ocp_nlp_out_assign(config, runtime_dims, out_raw_memory);
 */

#ifndef INTERFACES_ACADOS_C_OCP_NLP_INTERFACE_SIZING_H_
#define INTERFACES_ACADOS_C_OCP_NLP_INTERFACE_SIZING_H_

#ifdef __cplusplus
extern "C" {
#endif

#include "acados/ocp_nlp/ocp_nlp_common_sizing.h"
#include "acados/ocp_qp/ocp_qp_partial_condensing_sizing.h"
#include "acados_c/ocp_nlp_interface.h"

ACADOS_CONSTEXPR acados_size_t ocp_nlp_plan_calculate_size_self(int N)
{
    // N - number of shooting nodes
    acados_size_t bytes = sizeof(ocp_nlp_plan_t);
    bytes += N * sizeof(sim_solver_plan_t);
    bytes += (N + 1) * sizeof(ocp_nlp_cost_t);
    bytes += N * sizeof(ocp_nlp_dynamics_t);
    bytes += (N+1) * sizeof(ocp_nlp_constraints_t);
    return bytes;
}

ACADOS_CONSTEXPR acados_size_t ocp_nlp_plan_out_calculate_size(
        const ocp_nlp_plan_t *plan, const ocp_nlp_dims *dims)
{
    if (!plan || !dims || plan->N != dims->N)
    {
        return 0;
    }
    return ocp_nlp_out_calculate_size_self(dims);
}

ACADOS_CONSTEXPR acados_size_t ocp_nlp_plan_workspace_calculate_size(
        const ocp_nlp_plan_t *plan, ocp_nlp_dims *dims, const ocp_nlp_opts *opts,
        acados_size_t module_ws_size, acados_size_t ext_fun_ws_size)
{
    if (!plan || !dims || !opts || plan->N != dims->N)
    {
        return 0;
    }
    return ocp_nlp_workspace_calculate_size_self(dims, opts, module_ws_size, ext_fun_ws_size);
}

/*
 * Demonstrates how acados_c dispatches over ocp_nlp_plan_t enums directly to
 * module *_self sizing functions at compile time (bypassing runtime vtables).
 * Only PARTIAL_CONDENSING_HPIPM is wired up in this PoC; a full implementation
 * dispatches all plan->ocp_qp_solver_plan / nlp_dynamics / nlp_cost /
 * nlp_constraints enums the same way.
 */
ACADOS_CONSTEXPR acados_size_t ocp_nlp_plan_xcond_memory_calculate_size(
        const ocp_nlp_plan_t *plan,
        ocp_qp_partial_condensing_dims *dims,
        const ocp_qp_partial_condensing_opts *opts,
        int with_sparsity)
{
    if (!plan || !dims || !opts)
    {
        return 0;
    }
    switch (plan->ocp_qp_solver_plan.qp_solver)
    {
        case PARTIAL_CONDENSING_HPIPM:
            return ocp_qp_partial_condensing_memory_calculate_size_self(dims, opts, with_sparsity);
        default:
            return 0;
    }
}

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif  // INTERFACES_ACADOS_C_OCP_NLP_INTERFACE_SIZING_H_
