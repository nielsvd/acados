/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

// 1. Temporary Draft-PR constexpr BLASFEO/HPIPM shims (keeps external/ untouched).
#include "mock_blasfeo_hpipm_constexpr.hpp"

// 2. Opt-in acados_c sizing header (transitively pulls in module *_sizing.h) + C99 runtime oracle.
#include "acados_c/ocp_nlp_interface_sizing.h"
#include "runtime_size_oracle.h"

#include <cstdio>

namespace
{

template <int MaxN>
struct StaticQpDims
{
    int nx[MaxN + 1];
    int nu[MaxN + 1];
    int nb[MaxN + 1];
    int nbx[MaxN + 1];
    int nbu[MaxN + 1];
    int ng[MaxN + 1];
    int ns[MaxN + 1];
    int nbxe[MaxN + 1];
    int nbue[MaxN + 1];
    int nge[MaxN + 1];
    ocp_qp_dims d;

    constexpr StaticQpDims()
        : nx{}, nu{}, nb{}, nbx{}, nbu{}, ng{}, ns{}, nbxe{}, nbue{}, nge{}, d{}
    {
        d.nx = nx;
        d.nu = nu;
        d.nb = nb;
        d.nbx = nbx;
        d.nbu = nbu;
        d.ng = ng;
        d.ns = ns;
        d.nbxe = nbxe;
        d.nbue = nbue;
        d.nge = nge;
    }

    constexpr void set(
            int N, const int *nx_in, const int *nu_in,
            const int *nbx_in, const int *nbu_in, const int *ng_in, const int *ns_in,
            const int *nbxe_in, const int *nbue_in, const int *nge_in)
    {
        d.N = N;
        for (int i = 0; i <= N; i++)
        {
            nx[i] = nx_in[i];
            nu[i] = nu_in[i];
            nbx[i] = nbx_in[i];
            nbu[i] = nbu_in[i];
            nb[i] = nbx_in[i] + nbu_in[i];
            ng[i] = ng_in[i];
            ns[i] = ns_in[i];
            nbxe[i] = nbxe_in ? nbxe_in[i] : 0;
            nbue[i] = nbue_in ? nbue_in[i] : 0;
            nge[i] = nge_in ? nge_in[i] : 0;
        }
    }
};

template <int MaxN>
struct ConstexprPcondBundle
{
    StaticQpDims<MaxN> orig, red, pcond_qp;
    int dims_block_size[MaxN + 1];
    int opts_block_size[MaxN + 1];
    struct d_cond_qp_arg cond_arg[MaxN + 1];
    struct d_part_cond_qp_arg hpipm_pcond_opts;
    ocp_qp_partial_condensing_dims pcond;
    ocp_qp_partial_condensing_opts opts;

    constexpr ConstexprPcondBundle()
        : orig(), red(), pcond_qp(), dims_block_size{}, opts_block_size{},
          cond_arg{}, hpipm_pcond_opts{}, pcond{}, opts{}
    {
        pcond.orig_dims = &orig.d;
        pcond.red_dims = &red.d;
        pcond.pcond_dims = &pcond_qp.d;
        pcond.block_size = dims_block_size;

        for (int i = 0; i <= MaxN; i++)
        {
            cond_arg[i].cond_alg = 0;
            cond_arg[i].cond_last_stage = (i == MaxN) ? 1 : 0;
            cond_arg[i].comp_prim_sol = 1;
            cond_arg[i].comp_dual_sol_eq = 1;
            cond_arg[i].comp_dual_sol_ineq = 1;
            cond_arg[i].square_root_alg = 1;
        }
        hpipm_pcond_opts.cond_arg = cond_arg;
        opts.hpipm_pcond_opts = &hpipm_pcond_opts;
        opts.block_size = opts_block_size;
    }

    constexpr void init_dims(
            int N, int N2, const int *nx, const int *nu,
            const int *nbx, const int *nbu, const int *ng, const int *ns,
            const int *nbxe, const int *nbue, const int *nge,
            bool block_size_was_set, const int *block_size)
    {
        orig.set(N, nx, nu, nbx, nbu, ng, ns, nbxe, nbue, nge);
        red.d.N = N;
        pcond_qp.d.N = N2;
        pcond.N2 = N2;
        opts.N2 = N2;
        opts.block_size_was_set = block_size_was_set;
        hpipm_pcond_opts.N2 = N2;

        for (int i = 0; i <= N2; i++)
        {
            cond_arg[i].cond_last_stage = (i == N2) ? 1 : 0;
            if (block_size_was_set)
            {
                opts_block_size[i] = block_size[i];
            }
        }
    }
};

template <int MaxN>
struct ConstexprNlpBundle
{
    StaticQpDims<MaxN> qp_orig;
    ocp_qp_xcond_solver_dims qp_solver_dims;
    int nv[MaxN + 1], nx[MaxN + 1], nu[MaxN + 1], nz[MaxN + 1], ns[MaxN + 1], ni[MaxN + 1];
    ocp_nlp_plan_t plan;
    ocp_nlp_dims dims;
    ocp_nlp_opts opts;

    constexpr ConstexprNlpBundle()
        : qp_orig(), qp_solver_dims{}, nv{}, nx{}, nu{}, nz{}, ns{}, ni{},
          plan{}, dims{}, opts{}
    {
        qp_solver_dims.orig_dims = &qp_orig.d;
        dims.nv = nv;
        dims.nx = nx;
        dims.nu = nu;
        dims.nz = nz;
        dims.ns = ns;
        dims.ni = ni;
        dims.qp_solver = &qp_solver_dims;
    }

    constexpr void init(
            int N, const int *nx_in, const int *nu_in, const int *nz_in, const int *ns_in,
            const int *nbx_in, const int *nbu_in, const int *ng_in,
            int np_global, int ext_qp_res, int reuse_workspace)
    {
        plan.N = N;
        dims.N = N;
        dims.np_global = np_global;
        opts.ext_qp_res = ext_qp_res;
        opts.reuse_workspace = reuse_workspace;
        qp_orig.set(N, nx_in, nu_in, nbx_in, nbu_in, ng_in, ns_in, nullptr, nullptr, nullptr);

        for (int i = 0; i <= N; i++)
        {
            nx[i] = nx_in[i];
            nu[i] = nu_in[i];
            nz[i] = nz_in[i];
            ns[i] = ns_in[i];
            nv[i] = nu_in[i] + nx_in[i] + 2 * ns_in[i];
            ni[i] = nbx_in[i] + nbu_in[i] + ng_in[i] + ns_in[i];
        }
    }
};

/* --------------------------------------------------------------------------
 * Compile-time constexpr evaluation + static_assert proofs
 * -------------------------------------------------------------------------- */

constexpr acados_size_t eval_compile_time_pcond_bytes()
{
    ConstexprPcondBundle<15> b;
    const int nx[16]   = {4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4};
    const int nu[16]   = {2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 0};
    const int nbx[16]  = {4, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 4};
    const int nbu[16]  = {2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 0};
    const int ng[16]   = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2};
    const int ns[16]   = {0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2};
    const int nbxe[16] = {4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    const int zeros[16] = {};
    b.init_dims(15, 3, nx, nu, nbx, nbu, ng, ns, nbxe, zeros, zeros, false, nullptr);
    if (ocp_qp_partial_condensing_compute_dims(&b.pcond, &b.opts) != 0)
    {
        return 0;
    }
    ocp_nlp_plan_t plan = {};
    plan.ocp_qp_solver_plan.qp_solver = PARTIAL_CONDENSING_HPIPM;
    return ocp_nlp_plan_xcond_memory_calculate_size(&plan, &b.pcond, &b.opts, 1);
}

constexpr int eval_bad_block_size_returns_neg1()
{
    ConstexprPcondBundle<10> b;
    const int nx[11] = {3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3};
    const int nu[11] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0};
    const int zeros[11] = {};
    const int bad_bs[4] = {4, 3, 2, 0};  // sums to 9 != N(10)
    b.init_dims(10, 3, nx, nu, zeros, zeros, zeros, zeros, zeros, zeros, zeros, true, bad_bs);
    return ocp_qp_partial_condensing_compute_dims(&b.pcond, &b.opts);
}

constexpr int kN5 = 5;
constexpr int kN5Nx[kN5 + 1]  = {4, 5, 4, 6, 4, 5};
constexpr int kN5Nu[kN5 + 1]  = {2, 3, 2, 1, 2, 0};
constexpr int kN5Nz[kN5 + 1]  = {1, 2, 0, 3, 1, 0};
constexpr int kN5Ns[kN5 + 1]  = {0, 1, 2, 1, 3, 2};
constexpr int kN5Nbx[kN5 + 1] = {4, 2, 1, 3, 2, 4};
constexpr int kN5Nbu[kN5 + 1] = {2, 2, 1, 1, 2, 0};
constexpr int kN5Ng[kN5 + 1]  = {1, 0, 2, 1, 3, 2};

constexpr acados_size_t eval_compile_time_nlp_out_bytes()
{
    ConstexprNlpBundle<kN5> b;
    b.init(kN5, kN5Nx, kN5Nu, kN5Nz, kN5Ns, kN5Nbx, kN5Nbu, kN5Ng, 4, 1, 1);
    return ocp_nlp_plan_out_calculate_size(&b.plan, &b.dims);
}

constexpr acados_size_t eval_compile_time_nlp_ws_base_bytes()
{
    ConstexprNlpBundle<kN5> b;
    b.init(kN5, kN5Nx, kN5Nu, kN5Nz, kN5Ns, kN5Nbx, kN5Nbu, kN5Ng, 4, 1, 1);
    return ocp_nlp_plan_workspace_calculate_size(&b.plan, &b.dims, &b.opts, 0, 0);
}

constexpr acados_size_t eval_mismatched_plan_N_returns_zero()
{
    ConstexprNlpBundle<kN5> b;
    b.init(kN5, kN5Nx, kN5Nu, kN5Nz, kN5Ns, kN5Nbx, kN5Nbu, kN5Ng, 4, 1, 1);
    b.plan.N = kN5 + 1;
    return ocp_nlp_plan_out_calculate_size(&b.plan, &b.dims);
}

constexpr acados_size_t kPcondBytes = eval_compile_time_pcond_bytes();
constexpr acados_size_t kPlanBytes = ocp_nlp_plan_calculate_size_self(kN5);
constexpr acados_size_t kNlpOutBytes = eval_compile_time_nlp_out_bytes();
constexpr acados_size_t kNlpWsBaseBytes = eval_compile_time_nlp_ws_base_bytes();
constexpr acados_size_t kEmbeddedRamBudget = 512 * 1024;

static_assert(kPcondBytes > 0 && kPcondBytes <= kEmbeddedRamBudget,
              "Partial condensing size must evaluate at compile time");
static_assert(eval_bad_block_size_returns_neg1() == -1,
              "Mismatched block_size sum must return -1 in constexpr");
static_assert(kPlanBytes > 0, "Plan size must evaluate at compile time");
static_assert(kNlpOutBytes > 0 && kNlpOutBytes <= kEmbeddedRamBudget,
              "NLP out static buffer must fit embedded RAM budget");
static_assert(kNlpWsBaseBytes > 0, "NLP workspace base size must evaluate at compile time");
static_assert(eval_mismatched_plan_N_returns_zero() == 0,
              "Mismatched plan->N != dims->N must return 0 in constexpr");

alignas(64) static unsigned char g_pcond_raw_memory[kPcondBytes] = {};
alignas(64) static unsigned char g_nlp_out_raw_memory[kNlpOutBytes] = {};

/* --------------------------------------------------------------------------
 * Runtime parity verification against C99 oracle
 * -------------------------------------------------------------------------- */

int g_failures = 0;

void check_eq(const char *label, size_t got, size_t expected)
{
    if (got != expected)
    {
        std::printf("FAIL [%s]: constexpr=%zu != oracle=%zu (diff=%lld)\n",
                    label, got, expected,
                    static_cast<long long>(got) - static_cast<long long>(expected));
        g_failures++;
    }
}

template <int MaxN>
void verify_pcond_case(
        const char *name, int N, int N2, int with_sparsity,
        bool block_size_was_set, const int *block_size,
        const int *nx, const int *nu, const int *nbx, const int *nbu,
        const int *ng, const int *ns, const int *nbxe, const int *nbue, const int *nge)
{
    ConstexprPcondBundle<MaxN> b;
    b.init_dims(N, N2, nx, nu, nbx, nbu, ng, ns, nbxe, nbue, nge, block_size_was_set, block_size);
    if (ocp_qp_partial_condensing_compute_dims(&b.pcond, &b.opts) != 0)
    {
        std::printf("FAIL [%s]: compute_dims failed\n", name);
        g_failures++;
        return;
    }

    size_t dims_sz = ocp_qp_dims_calculate_size_self(N);
    size_t in_sz = ocp_qp_in_calculate_size_self(&b.orig.d, with_sparsity);
    size_t out_sz = ocp_qp_out_calculate_size_self(&b.orig.d);
    size_t seed_sz = ocp_qp_seed_calculate_size_self(&b.orig.d);
    size_t res_sz = ocp_qp_res_calculate_size_self(&b.orig.d);
    size_t res_ws_sz = ocp_qp_res_workspace_calculate_size_self(&b.orig.d);
    size_t pcond_sz = ocp_qp_partial_condensing_memory_calculate_size_self(&b.pcond, &b.opts, with_sparsity);

    oracle_pcond_params op = {
        N, N2, with_sparsity, block_size_was_set ? 1 : 0, block_size,
        nx, nu, nbx, nbu, ng, ns, nbxe, nbue, nge
    };
    oracle_pcond_result r = oracle_pcond_sizes(&op);

    std::printf("Case %-34s: dims=%zu in=%zu out=%zu seed=%zu res=%zu res_ws=%zu pcond=%zu\n",
                name, dims_sz, in_sz, out_sz, seed_sz, res_sz, res_ws_sz, pcond_sz);

    check_eq(name, dims_sz, r.dims_size);
    check_eq(name, in_sz, r.in_size);
    check_eq(name, out_sz, r.out_size);
    check_eq(name, seed_sz, r.seed_size);
    check_eq(name, res_sz, r.res_size);
    check_eq(name, res_ws_sz, r.res_ws_size);
    check_eq(name, pcond_sz, r.pcond_mem_size);
}

template <int MaxN>
void verify_nlp_case(
        const char *name, int N,
        const int *nx, const int *nu, const int *nz, const int *ns,
        const int *nbx, const int *nbu, const int *ng,
        int np_global, int ext_qp_res, int reuse_workspace, size_t dummy_ext_fun_ws,
        void *static_raw_memory, size_t static_raw_memory_bytes)
{
    ConstexprNlpBundle<MaxN> b;
    b.init(N, nx, nu, nz, ns, nbx, nbu, ng, np_global, ext_qp_res, reuse_workspace);

    oracle_nlp_params np = {
        N, nx, nu, nz, ns, nbx, nbu, ng, np_global, ext_qp_res, reuse_workspace, dummy_ext_fun_ws
    };
    oracle_nlp_result r = oracle_nlp_check(&np, static_raw_memory, static_raw_memory_bytes);

    size_t nlp_out_sz = ocp_nlp_plan_out_calculate_size(&b.plan, &b.dims);
    size_t nlp_ws_base = ocp_nlp_plan_workspace_calculate_size(&b.plan, &b.dims, &b.opts, 0, 0);
    size_t nlp_ws_sz = ocp_nlp_plan_workspace_calculate_size(
        &b.plan, &b.dims, &b.opts, r.module_ws_size, r.ext_fun_ws_size);

    std::printf("Case %-34s: nlp_out=%zu nlp_ws=%zu (mod=%zu ext=%zu static=%d)\n",
                name, nlp_out_sz, nlp_ws_sz, r.module_ws_size, r.ext_fun_ws_size, r.static_out_ok);

    if (static_raw_memory != nullptr && r.static_out_ok != 1)
    {
        std::printf("FAIL [%s]: static_out_ok=%d\n", name, r.static_out_ok);
        g_failures++;
    }
    check_eq(name, nlp_out_sz, r.nlp_out_size);
    check_eq(name, nlp_ws_sz, r.nlp_ws_size);
    check_eq(name, nlp_ws_base + r.module_ws_size + r.ext_fun_ws_size, r.nlp_ws_size);
}

}  // namespace

int main()
{
    if (g_pcond_raw_memory[0] != 0)
    {
        return 1;
    }

    // --- Chain 1: ocp_qp_common + ocp_qp_partial_condensing ---
    {
        const int nx[11]   = {4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4};
        const int nu[11]   = {2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 0};
        const int nbx[11]  = {4, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2};
        const int nbu[11]  = {2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 0};
        const int ng[11]   = {0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2};
        const int ns[11]   = {};
        const int nbxe[11] = {4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        const int zeros[11] = {};
        const int uneven_bs[4] = {5, 3, 2, 0};

        verify_pcond_case<10>("pcond_N10_N2_5_sparsity0",
                              10, 5, 0, false, nullptr,
                              nx, nu, nbx, nbu, ng, ns, nbxe, zeros, zeros);
        verify_pcond_case<10>("pcond_N10_N2_5_sparsity1",
                              10, 5, 1, false, nullptr,
                              nx, nu, nbx, nbu, ng, ns, nbxe, zeros, zeros);
        verify_pcond_case<10>("pcond_N10_N2_3_custom_blocks",
                              10, 3, 1, true, uneven_bs,
                              nx, nu, nbx, nbu, ng, ns, nbxe, zeros, zeros);
    }

    {
        const int nx[21]   = {3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3};
        const int nu[21]   = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0};
        const int nbx[21]  = {3, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3};
        const int nbu[21]  = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0};
        const int ng[21]   = {1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 2};
        const int ns[21]   = {0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 2};
        const int nbxe[21] = {3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        const int zeros[21] = {};

        verify_pcond_case<20>("pcond_N20_N2_20_identity",
                              20, 20, 0, false, nullptr,
                              nx, nu, nbx, nbu, ng, ns, nbxe, zeros, zeros);
    }

    {
        const int nx[16]   = {5, 6, 4, 7, 5, 5, 8, 4, 6, 5, 5, 4, 6, 5, 7, 5};
        const int nu[16]   = {2, 3, 1, 2, 4, 2, 3, 1, 2, 3, 2, 1, 3, 2, 4, 0};
        const int nbx[16]  = {5, 2, 3, 1, 4, 2, 3, 2, 1, 3, 2, 2, 4, 1, 3, 5};
        const int nbu[16]  = {2, 3, 0, 2, 3, 1, 2, 1, 2, 2, 1, 1, 2, 2, 3, 0};
        const int ng[16]   = {1, 2, 0, 3, 1, 2, 1, 0, 2, 1, 3, 1, 0, 2, 1, 4};
        const int ns[16]   = {2, 1, 2, 0, 3, 1, 2, 1, 0, 2, 1, 3, 1, 2, 0, 3};
        const int nbxe[16] = {5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        const int nbue[16] = {1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        const int nge[16]  = {0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        const int uneven_bs4[5] = {6, 4, 3, 2, 0};

        verify_pcond_case<15>("pcond_N15_N2_3_nonuniform",
                              15, 3, 1, false, nullptr,
                              nx, nu, nbx, nbu, ng, ns, nbxe, nbue, nge);
        verify_pcond_case<15>("pcond_N15_N2_4_nonuniform_custom",
                              15, 4, 0, true, uneven_bs4,
                              nx, nu, nbx, nbu, ng, ns, nbxe, nbue, nge);
    }

    // --- Chain 2: ocp_nlp_common + acados_c static-buffer assign ---
    verify_nlp_case<kN5>("nlp_N5_ext0_reuse1_static",
                         kN5, kN5Nx, kN5Nu, kN5Nz, kN5Ns, kN5Nbx, kN5Nbu, kN5Ng,
                         0, 0, 1, 0, g_nlp_out_raw_memory, sizeof(g_nlp_out_raw_memory));
    verify_nlp_case<kN5>("nlp_N5_ext1_reuse1_static_extfun",
                         kN5, kN5Nx, kN5Nu, kN5Nz, kN5Ns, kN5Nbx, kN5Nbu, kN5Ng,
                         4, 1, 1, 1024, g_nlp_out_raw_memory, sizeof(g_nlp_out_raw_memory));
    verify_nlp_case<kN5>("nlp_N5_ext1_reuse0_extfun",
                         kN5, kN5Nx, kN5Nu, kN5Nz, kN5Ns, kN5Nbx, kN5Nbu, kN5Ng,
                         7, 1, 0, 1024, nullptr, 0);

    {
        const int nx[13]  = {6, 6, 7, 5, 6, 8, 6, 5, 7, 6, 6, 5, 6};
        const int nu[13]  = {3, 2, 3, 2, 4, 3, 2, 3, 2, 3, 2, 3, 0};
        const int nz[13]  = {2, 2, 0, 1, 2, 3, 0, 1, 2, 0, 1, 2, 0};
        const int ns[13]  = {1, 2, 0, 3, 1, 2, 1, 0, 2, 1, 3, 1, 4};
        const int nbx[13] = {6, 2, 3, 1, 4, 2, 3, 2, 1, 3, 2, 2, 5};
        const int nbu[13] = {3, 2, 2, 1, 3, 2, 1, 2, 2, 2, 1, 2, 0};
        const int ng[13]  = {0, 1, 2, 0, 3, 1, 2, 1, 0, 2, 1, 2, 3};

        verify_nlp_case<12>("nlp_N12_ext1_reuse1_extfun", 12,
                            nx, nu, nz, ns, nbx, nbu, ng, 5, 1, 1, 2048, nullptr, 0);
        verify_nlp_case<12>("nlp_N12_ext0_reuse0", 12,
                            nx, nu, nz, ns, nbx, nbu, ng, 5, 0, 0, 0, nullptr, 0);
    }

    if (g_failures > 0)
    {
        std::printf("FAILED: %d parity assertion(s) failed.\n", g_failures);
        return 1;
    }

    std::printf("PASSED: all C++14 constexpr sizing & static-memory checks match C99 oracle (0-byte diff).\n");
    return 0;
}
