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
 * This C99 oracle and its plain-C parameter structs only exist to demonstrate
 * and verify the constexpr sizing concept without modifying external/blasfeo
 * or external/hpipm (keeping their real runtime symbols isolated from the
 * macro shims in mock_blasfeo_hpipm_constexpr.hpp) and without porting all
 * other acados modules (forwarding un-ported submodule workspace sizes back to
 * the C++14 test). Once BLASFEO, HPIPM (and perhaps other backends like DAQP),
 * and the remaining acados modules expose constexpr sizing, this file and the
 * mock shim disappear completely.
 */

#ifndef TEST_CONSTEXPR_SIZING_RUNTIME_SIZE_ORACLE_H_
#define TEST_CONSTEXPR_SIZING_RUNTIME_SIZE_ORACLE_H_

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct
{
    int N;
    int N2;
    int with_sparsity;
    int block_size_was_set;
    const int *block_size;
    const int *nx;
    const int *nu;
    const int *nbx;
    const int *nbu;
    const int *ng;
    const int *ns;
    const int *nbxe;
    const int *nbue;
    const int *nge;
} oracle_pcond_params;

typedef struct
{
    size_t dims_size;
    size_t in_size;
    size_t out_size;
    size_t seed_size;
    size_t res_size;
    size_t res_ws_size;
    size_t pcond_mem_size;
} oracle_pcond_result;

oracle_pcond_result oracle_pcond_sizes(const oracle_pcond_params *p);

typedef struct
{
    int N;
    const int *nx;
    const int *nu;
    const int *nz;
    const int *ns;
    const int *nbx;
    const int *nbu;
    const int *ng;
    int np_global;
    int ext_qp_res;
    int reuse_workspace;
    size_t dummy_ext_fun_ws;
} oracle_nlp_params;

typedef struct
{
    size_t nlp_out_size;
    size_t nlp_ws_size;
    size_t module_ws_size;
    size_t ext_fun_ws_size;
    int static_out_ok;
} oracle_nlp_result;

oracle_nlp_result oracle_nlp_check(
        const oracle_nlp_params *p,
        void *static_out_raw_memory,
        size_t static_out_raw_memory_bytes);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif  // TEST_CONSTEXPR_SIZING_RUNTIME_SIZE_ORACLE_H_
