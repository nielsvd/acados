/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

/*
 * TEMPORARY RFC DRAFT-PR TEST HELPER (not needed in a full contribution).
 *
 * Runs the unmodified C99 libacados/HPIPM/BLASFEO sizing APIs in a separate
 * translation unit so this PoC can prove 0-byte parity against C++14 constexpr
 * sizing without modifying external/blasfeo or external/hpipm and without
 * porting every acados module (e.g., IRK, LINEAR_LS, BGH, ocp_qp_hpipm, DAQP).
 * In a full contribution, this oracle is removed and tests call both
 * constexpr and runtime acados APIs directly in the same translation unit.
 */

#include "runtime_size_oracle.h"

#include <stdlib.h>

#include "acados/ocp_nlp/ocp_nlp_common.h"
#include "acados/ocp_nlp/ocp_nlp_sqp.h"
#include "acados/ocp_qp/ocp_qp_common.h"
#include "acados/ocp_qp/ocp_qp_partial_condensing.h"
#include "acados/utils/external_function_generic.h"
#include "acados_c/ocp_nlp_interface.h"

typedef struct
{
    external_function_generic base;
    size_t ws_bytes;
} dummy_ext_fun_t;

static size_t dummy_get_ext_ws(void *self)
{
    return ((dummy_ext_fun_t *) self)->ws_bytes;
}

oracle_pcond_result oracle_pcond_sizes(const oracle_pcond_params *p)
{
    oracle_pcond_result res = {0};

    ocp_qp_xcond_config cfg;
    ocp_qp_partial_condensing_config_initialize_default(&cfg);

    size_t dims_bytes = cfg.dims_calculate_size(&cfg, p->N);
    void *dims_mem = calloc(1, dims_bytes);
    ocp_qp_partial_condensing_dims *dims =
        (ocp_qp_partial_condensing_dims *) cfg.dims_assign(&cfg, p->N, dims_mem);

    for (int i = 0; i <= p->N; i++)
    {
        int vals[9] = {
            p->nx[i], p->nu[i], p->nbx[i], p->nbu[i], p->ng[i],
            p->ns[i], p->nbxe[i], p->nbue[i], p->nge[i]
        };
        const char *fields[9] = {
            "nx", "nu", "nbx", "nbu", "ng", "ns", "nbxe", "nbue", "nge"
        };
        for (int k = 0; k < 9; k++)
        {
            cfg.dims_set(&cfg, dims, i, fields[k], &vals[k]);
        }
    }

    int with_sparsity = p->with_sparsity;
    cfg.dims_set(&cfg, dims, 0, "with_sparsity", &with_sparsity);

    size_t opts_bytes = cfg.opts_calculate_size(dims);
    void *opts_mem = calloc(1, opts_bytes);
    void *opts = cfg.opts_assign(dims, opts_mem);
    cfg.opts_initialize_default(dims, opts);

    int N2 = p->N2;
    cfg.opts_set(opts, "N", &N2);
    if (p->block_size_was_set)
    {
        cfg.opts_set(opts, "block_size", (void *) p->block_size);
    }
    cfg.opts_update(dims, opts);

    res.dims_size = ocp_qp_dims_calculate_size(p->N);
    res.in_size = ocp_qp_in_calculate_size(dims->orig_dims);
    res.out_size = ocp_qp_out_calculate_size(dims->orig_dims);
    res.seed_size = ocp_qp_seed_calculate_size(dims->orig_dims);
    res.res_size = ocp_qp_res_calculate_size(dims->orig_dims);
    res.res_ws_size = ocp_qp_res_workspace_calculate_size(dims->orig_dims);
    res.pcond_mem_size = cfg.memory_calculate_size(dims, opts);

    free(opts_mem);
    free(dims_mem);

    return res;
}

static size_t compute_module_ws_size(
        const ocp_nlp_config *config, const ocp_nlp_dims *dims,
        const ocp_nlp_opts *opts, int sum_mode)
{
    int N = dims->N;
    if (sum_mode)
    {
        size_t total = config->qp_solver->workspace_calculate_size(
            config->qp_solver, dims->qp_solver, opts->qp_solver_opts);
        for (int i = 0; i < N; i++)
            total += config->dynamics[i]->workspace_calculate_size(
                config->dynamics[i], dims->dynamics[i], opts->dynamics[i]);
        for (int i = 0; i <= N; i++)
            total += config->cost[i]->workspace_calculate_size(
                config->cost[i], dims->cost[i], opts->cost[i]);
        for (int i = 0; i <= N; i++)
            total += config->constraints[i]->workspace_calculate_size(
                config->constraints[i], dims->constraints[i], opts->constraints[i]);
        return total;
    }

    size_t size_tmp = config->qp_solver->workspace_calculate_size(
        config->qp_solver, dims->qp_solver, opts->qp_solver_opts);
    int tmp = 0;
    for (int i = 0; i < N; i++)
    {
        tmp = config->dynamics[i]->workspace_calculate_size(
            config->dynamics[i], dims->dynamics[i], opts->dynamics[i]);
        tmp += config->cost[i]->workspace_calculate_size(
            config->cost[i], dims->cost[i], opts->cost[i]);
        size_tmp = (size_t) tmp > size_tmp ? (size_t) tmp : size_tmp;
    }
    tmp += config->cost[N]->workspace_calculate_size(
        config->cost[N], dims->cost[N], opts->cost[N]);
    size_tmp = (size_t) tmp > size_tmp ? (size_t) tmp : size_tmp;
    for (int i = 0; i <= N; i++)
    {
        tmp = config->constraints[i]->workspace_calculate_size(
            config->constraints[i], dims->constraints[i], opts->constraints[i]);
        size_tmp = (size_t) tmp > size_tmp ? (size_t) tmp : size_tmp;
    }
    return size_tmp;
}

static size_t compute_ext_fun_ws_size(
        const ocp_nlp_config *config, const ocp_nlp_dims *dims,
        const ocp_nlp_opts *opts, const ocp_nlp_in *in, int sum_mode)
{
    int N = dims->N;
    size_t total = 0;
    for (int i = 0; i <= N; i++)
    {
        size_t s = config->constraints[i]->get_external_fun_workspace_requirement(
            config->constraints[i], dims->constraints[i], opts->constraints[i], in->constraints[i]);
        total = sum_mode ? (total + s) : (s > total ? s : total);
    }
    for (int i = 0; i <= N; i++)
    {
        size_t s = config->cost[i]->get_external_fun_workspace_requirement(
            config->cost[i], dims->cost[i], opts->cost[i], in->cost[i]);
        total = sum_mode ? (total + s) : (s > total ? s : total);
    }
    for (int i = 0; i < N; i++)
    {
        size_t s = config->dynamics[i]->get_external_fun_workspace_requirement(
            config->dynamics[i], dims->dynamics[i], opts->dynamics[i], in->dynamics[i]);
        total = sum_mode ? (total + s) : (s > total ? s : total);
    }
    return total;
}

oracle_nlp_result oracle_nlp_check(
        const oracle_nlp_params *p,
        void *static_out_raw_memory,
        size_t static_out_raw_memory_bytes)
{
    oracle_nlp_result res = {0};

    ocp_nlp_plan_t *plan = ocp_nlp_plan_create(p->N);
    plan->nlp_solver = SQP;
    plan->ocp_qp_solver_plan.qp_solver = PARTIAL_CONDENSING_HPIPM;
    plan->regularization = NO_REGULARIZE;
    plan->globalization = FIXED_STEP;

    for (int i = 0; i < p->N; i++)
    {
        plan->nlp_dynamics[i] = CONTINUOUS_MODEL;
        plan->sim_solver_plan[i].sim_solver = IRK;
    }
    for (int i = 0; i <= p->N; i++)
    {
        plan->nlp_cost[i] = LINEAR_LS;
        plan->nlp_constraints[i] = BGH;
    }

    ocp_nlp_config *config = ocp_nlp_config_create(*plan);
    ocp_nlp_dims *dims = ocp_nlp_dims_create(config);

    ocp_nlp_dims_set_opt_vars(config, dims, "nx", p->nx);
    ocp_nlp_dims_set_opt_vars(config, dims, "nu", p->nu);
    ocp_nlp_dims_set_opt_vars(config, dims, "nz", p->nz);
    ocp_nlp_dims_set_opt_vars(config, dims, "ns", p->ns);

    for (int i = 0; i <= p->N; i++)
    {
        ocp_nlp_dims_set_constraints(config, dims, i, "nbx", &p->nbx[i]);
        ocp_nlp_dims_set_constraints(config, dims, i, "nbu", &p->nbu[i]);
        ocp_nlp_dims_set_constraints(config, dims, i, "ng", &p->ng[i]);

        int ny = p->nx[i] + p->nu[i];
        ocp_nlp_dims_set_cost(config, dims, i, "ny", &ny);
    }
    ocp_nlp_dims_set_global(config, dims, "np_global", p->np_global);

    ocp_nlp_in *in = ocp_nlp_in_create(config, dims);
    ocp_nlp_sqp_opts *sqp_opts = (ocp_nlp_sqp_opts *) ocp_nlp_solver_opts_create(config, dims);

    int ext_qp_res = p->ext_qp_res;
    int reuse_workspace = p->reuse_workspace;
    ocp_nlp_solver_opts_set(config, sqp_opts, "ext_qp_res", &ext_qp_res);
    ocp_nlp_solver_opts_set(config, sqp_opts, "reuse_workspace", &reuse_workspace);
    ocp_nlp_opts *opts = sqp_opts->nlp_opts;

    res.nlp_out_size = ocp_nlp_out_calculate_size(config, dims);

    int using_static_out = 0;
    ocp_nlp_out *out = NULL;
    if (static_out_raw_memory != NULL && res.nlp_out_size == static_out_raw_memory_bytes && dims->nx[0] >= 1)
    {
        /* Assign ocp_nlp_out directly into caller's compile-time-sized static buffer (no malloc). */
        out = ocp_nlp_out_assign(config, dims, static_out_raw_memory);
        using_static_out = 1;

        double *x_set = (double *) calloc((size_t) dims->nx[0], sizeof(double));
        double *x_get = (double *) calloc((size_t) dims->nx[0], sizeof(double));
        if (x_set && x_get)
        {
            x_set[0] = 42.5;
            ocp_nlp_out_set(config, dims, out, in, 0, "x", x_set);
            ocp_nlp_out_get(config, dims, out, 0, "x", x_get);
            res.static_out_ok = (x_get[0] == 42.5) ? 1 : 0;
        }
        free(x_set);
        free(x_get);
    }
    else
    {
        out = ocp_nlp_out_create(config, dims);
    }

    dummy_ext_fun_t dummy_fun = {{NULL, NULL, NULL}, 0};
    if (p->dummy_ext_fun_ws > 0)
    {
        dummy_fun.base.get_external_workspace_requirement = &dummy_get_ext_ws;
        dummy_fun.ws_bytes = p->dummy_ext_fun_ws;
        ocp_nlp_constraints_model_set(config, dims, in, out, 0, "nl_constr_h_fun", &dummy_fun.base);
    }

    int sum_mode = !opts->reuse_workspace;
#if defined(ACADOS_WITH_OPENMP)
    sum_mode = 1;
#endif

    res.module_ws_size = compute_module_ws_size(config, dims, opts, sum_mode);
    res.ext_fun_ws_size = compute_ext_fun_ws_size(config, dims, opts, in, sum_mode);
    res.nlp_ws_size = ocp_nlp_workspace_calculate_size(config, dims, opts, in);

    ocp_nlp_solver_opts_destroy(sqp_opts);
    if (!using_static_out)
    {
        ocp_nlp_out_destroy(out);
    }
    ocp_nlp_in_destroy(in);
    ocp_nlp_dims_destroy(dims);
    ocp_nlp_config_destroy(config);
    ocp_nlp_plan_destroy(plan);

    return res;
}
