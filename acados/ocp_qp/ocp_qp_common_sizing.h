/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#ifndef ACADOS_OCP_QP_OCP_QP_COMMON_SIZING_H_
#define ACADOS_OCP_QP_OCP_QP_COMMON_SIZING_H_

#ifdef __cplusplus
extern "C" {
#endif

// hpipm
#include "hpipm/include/hpipm_d_ocp_qp.h"
#include "hpipm/include/hpipm_d_ocp_qp_dim.h"
#include "hpipm/include/hpipm_d_ocp_qp_res.h"
#include "hpipm/include/hpipm_d_ocp_qp_seed.h"
#include "hpipm/include/hpipm_d_ocp_qp_sol.h"
// acados
#include "acados/ocp_qp/ocp_qp_common.h"
#include "acados/utils/mem_sizing.h"

/* dims */
ACADOS_CONSTEXPR acados_size_t ocp_qp_dims_calculate_size_self(int N)
{
    acados_size_t size = sizeof(ocp_qp_dims);

    size += d_ocp_qp_dim_memsize(N);
    size += sizeof(qp_dims_info);
    acados_make_int_multiple_of(8, &size);

    size += 8;

    return size;
}

/* in */
ACADOS_CONSTEXPR acados_size_t ocp_qp_in_calculate_size_self(ocp_qp_dims *dims, int with_sparsity)
{
    acados_size_t size = sizeof(ocp_qp_in);
    size += d_ocp_qp_memsize(dims);
    if (with_sparsity)
    {
        size += sizeof(qp_in_info);
        size += sizeof(ocp_qp_in);
        size += d_ocp_qp_memsize(dims);
    }
    size += ocp_qp_dims_calculate_size_self(dims->N);  // TODO(all): remove !!!
    size += 2*8; // aligns

    acados_make_int_multiple_of(8, &size);

    return size;
}

/* out */
ACADOS_CONSTEXPR acados_size_t ocp_qp_out_calculate_size_self(ocp_qp_dims *dims)
{
    acados_size_t size = sizeof(ocp_qp_out);
    size += d_ocp_qp_sol_memsize(dims);
    size += ocp_qp_dims_calculate_size_self(dims->N);  // TODO(all): remove !!!
    size += sizeof(qp_info); // TODO move to memory !!!

    size += 2*8; // align
    acados_make_int_multiple_of(8, &size);

    return size;
}

/* res */
ACADOS_CONSTEXPR acados_size_t ocp_qp_res_calculate_size_self(ocp_qp_dims *dims)
{
    acados_size_t size = sizeof(ocp_qp_res);
    size += d_ocp_qp_res_memsize(dims);
    return size;
}

ACADOS_CONSTEXPR acados_size_t ocp_qp_res_workspace_calculate_size_self(ocp_qp_dims *dims)
{
    acados_size_t size = sizeof(ocp_qp_res_ws);
    size += d_ocp_qp_res_ws_memsize(dims);
    return size;
}

/* seed */
ACADOS_CONSTEXPR acados_size_t ocp_qp_seed_calculate_size_self(ocp_qp_dims *dims)
{
    acados_size_t size = sizeof(ocp_qp_seed);
    size += d_ocp_qp_seed_memsize(dims);
    return size;
}

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif  // ACADOS_OCP_QP_OCP_QP_COMMON_SIZING_H_
