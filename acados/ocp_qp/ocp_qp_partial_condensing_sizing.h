/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#ifndef ACADOS_OCP_QP_OCP_QP_PARTIAL_CONDENSING_SIZING_H_
#define ACADOS_OCP_QP_OCP_QP_PARTIAL_CONDENSING_SIZING_H_

#ifdef __cplusplus
extern "C" {
#endif

// hpipm
#include "hpipm/include/hpipm_d_ocp_qp_red.h"
#include "hpipm/include/hpipm_d_part_cond.h"
// acados
#include "acados/ocp_qp/ocp_qp_common_sizing.h"
#include "acados/ocp_qp/ocp_qp_partial_condensing.h"
#include "acados/utils/mem_sizing.h"

ACADOS_CONSTEXPR int ocp_qp_partial_condensing_compute_dims(
        ocp_qp_partial_condensing_dims *dims, const ocp_qp_partial_condensing_opts *opts)
{
    // populate dimensions of reduced qp
    d_ocp_qp_dim_reduce_eq_dof(dims->orig_dims, dims->red_dims);

    // populate dimensions from options: N2, block_size
    dims->pcond_dims->N = opts->N2;
    if (opts->block_size_was_set)
    {
        int tmp_sum = 0;
        for (int i=0; i<opts->N2+1; i++)
        {
            dims->block_size[i] = opts->block_size[i];
            tmp_sum += dims->block_size[i];
        }
        if (tmp_sum != dims->orig_dims->N)
        {
            return -1;
        }
    }
    else
    {
        d_part_cond_qp_compute_block_size(dims->red_dims->N, opts->N2, dims->block_size);
    }

    d_part_cond_qp_compute_dim(dims->red_dims, dims->block_size, dims->pcond_dims);
    return 0;
}

ACADOS_CONSTEXPR acados_size_t ocp_qp_partial_condensing_memory_calculate_size_self(
        ocp_qp_partial_condensing_dims *dims, const ocp_qp_partial_condensing_opts *opts,
        int with_sparsity)
{
    acados_size_t size = 0;

    size += sizeof(ocp_qp_partial_condensing_memory);

    size += ocp_qp_in_calculate_size_self(dims->pcond_dims, with_sparsity);
    size += ocp_qp_out_calculate_size_self(dims->pcond_dims);
    size += ocp_qp_seed_calculate_size_self(dims->pcond_dims);

    size += ocp_qp_in_calculate_size_self(dims->red_dims, with_sparsity);
    size += ocp_qp_out_calculate_size_self(dims->red_dims);
    size += ocp_qp_seed_calculate_size_self(dims->red_dims);

    // hpipm_pcond_work
    size += sizeof(struct d_part_cond_qp_ws);
    size += d_part_cond_qp_ws_memsize(dims->red_dims, dims->block_size, dims->pcond_dims, opts->hpipm_pcond_opts);

    size += sizeof(struct d_ocp_qp_reduce_eq_dof_ws);
    size += d_ocp_qp_reduce_eq_dof_ws_memsize(dims->orig_dims);

    size += 3*8;  // aligns
    acados_make_int_multiple_of(8, &size);

    return size;
}

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif  // ACADOS_OCP_QP_OCP_QP_PARTIAL_CONDENSING_SIZING_H_
