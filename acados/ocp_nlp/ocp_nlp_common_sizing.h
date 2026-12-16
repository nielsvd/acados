/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#ifndef ACADOS_OCP_NLP_OCP_NLP_COMMON_SIZING_H_
#define ACADOS_OCP_NLP_OCP_NLP_COMMON_SIZING_H_

#ifdef __cplusplus
extern "C" {
#endif

// blasfeo
#include "blasfeo_d_aux.h"
// acados
#include "acados/ocp_nlp/ocp_nlp_common.h"
#include "acados/ocp_qp/ocp_qp_common_sizing.h"
#include "acados/utils/mem_sizing.h"

/* out */
ACADOS_CONSTEXPR acados_size_t ocp_nlp_out_calculate_size_self(const ocp_nlp_dims *dims)
{
    // extract dims
    int N = dims->N;
    int *nv = dims->nv;
    int *nx = dims->nx;
    int *ni = dims->ni;
    int *nz = dims->nz;

    acados_size_t size = sizeof(ocp_nlp_out);

    size += 3 * (N + 1) * sizeof(struct blasfeo_dvec);  // ux, lam, z
    size += 1 * N * sizeof(struct blasfeo_dvec);        // pi

    for (int i = 0; i < N; i++)
    {
        size += 1 * blasfeo_memsize_dvec(nv[i]);      // ux
        size += 1 * blasfeo_memsize_dvec(nz[i]);      // z
        size += 1 * blasfeo_memsize_dvec(2 * ni[i]);  // lam
        size += 1 * blasfeo_memsize_dvec(nx[i + 1]);  // pi
    }
    size += 1 * blasfeo_memsize_dvec(nv[N]);      // ux
    size += 1 * blasfeo_memsize_dvec(nz[N]);      // z
    size += 1 * blasfeo_memsize_dvec(2 * ni[N]);  // lam

    size += 8;   // initial align
    size += 8;   // blasfeo_struct align
    size += 64;  // blasfeo_mem align

    acados_make_int_multiple_of(8, &size);

    return size;
}

/* workspace */
ACADOS_CONSTEXPR acados_size_t ocp_nlp_workspace_calculate_size_self(
        ocp_nlp_dims *dims, const ocp_nlp_opts *opts,
        acados_size_t module_ws_size, acados_size_t ext_fun_ws_size)
{
    int N = dims->N;
    int np_global = dims->np_global;

    int *nx = dims->nx;
    int *ni = dims->ni;
    int *ns = dims->ns;
    int *nv = dims->nv;

    acados_size_t size = 0;

    // nlp
    size += sizeof(ocp_nlp_workspace);

    // tmp_nlp_out
    size += ocp_nlp_out_calculate_size_self(dims);

    // weight_merit_fun
    size += ocp_nlp_out_calculate_size_self(dims);

    // tmp_qp_out
    size += ocp_qp_out_calculate_size_self(dims->qp_solver->orig_dims);

    // qp_seed
    size += ocp_qp_seed_calculate_size_self(dims->qp_solver->orig_dims);

    if (opts->ext_qp_res)
    {
        // qp_res
        size += ocp_qp_res_calculate_size_self(dims->qp_solver->orig_dims);
        // qp_res_ws
        size += ocp_qp_res_workspace_calculate_size_self(dims->qp_solver->orig_dims);
    }

    // blasfeo_dvec
    int nv_max = 0;
    int nx_max = 0;
    int ni_max = 0;
    int ns_max = 0;

    for (int i = 0; i <= N; i++)
    {
        nx_max = nx_max > nx[i] ? nx_max : nx[i];
        nv_max = nv_max > nv[i] ? nv_max : nv[i];
        ni_max = ni_max > ni[i] ? ni_max : ni[i];
        ns_max = ns_max > ns[i] ? ns_max : ns[i];
    }
    size += 1 * blasfeo_memsize_dvec(nx_max);  // dxnext_dy
    size += 1 * blasfeo_memsize_dvec(nv_max);  // tmp_nv
    size += 1 * blasfeo_memsize_dvec(2*ni_max);  // tmp_2ni

    size += 1 * blasfeo_memsize_dvec(np_global); //  tmp_np_global;

    // array of pointers
    // cost
    size += (N+1)*sizeof(void *);
    // dynamics
    size += N*sizeof(void *);
    // constraints
    size += (N+1)*sizeof(void *);

    // doubles
    size += nv_max * sizeof(double); // tmp_nv_double

    // module workspace
    size += module_ws_size;

    size += (ni_max + ns_max) * sizeof(int);

    size += 64; // ext_fun_workspace_size align
    size += ext_fun_ws_size;

    size += 8; // struct align
    size += 64; // blasfeo align
    return size;
}

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif  // ACADOS_OCP_NLP_OCP_NLP_COMMON_SIZING_H_
