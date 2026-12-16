/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

/*
 * ============================================================================
 * TEMPORARY RFC DRAFT-PR TEST SHIM (DO NOT MERGE INTO PRODUCTION AS-IS)
 * ============================================================================
 *
 * Purpose:
 *   Keep external/blasfeo and external/hpipm 100% unmodified in this RFC
 *   Draft PR while still proving end-to-end C++14 constexpr constant-evaluation
 *   of acados's *_self sizing call chains against the real C99 runtime oracle.
 *
 * Include order requirement in C++14 test translation units:
 *   1. Real BLASFEO & HPIPM headers (sets include guards, defines structs and
 *      target constants such as D_PS, D_PLD, CACHE_LINE_SIZE).
 *   2. This header ("mock_blasfeo_hpipm_constexpr.hpp"), which provides
 *      constexpr mirrors matching the checked-out external/blasfeo and
 *      external/hpipm implementations and redirects the C symbols via macros.
 *   3. acados headers containing ACADOS_CONSTEXPR *_self definitions.
 *
 * If upstream BLASFEO and HPIPM (and perhaps other backends like DAQP) later
 * mark their sizing/dim functions constexpr (or BLASFEO_CONSTEXPR /
 * HPIPM_CONSTEXPR / DAQP_CONSTEXPR), this shim disappears.
 */

#ifndef TEST_CONSTEXPR_SIZING_MOCK_BLASFEO_HPIPM_CONSTEXPR_HPP_
#define TEST_CONSTEXPR_SIZING_MOCK_BLASFEO_HPIPM_CONSTEXPR_HPP_

#include <stddef.h>

#include "blasfeo_target.h"
#include "blasfeo_block_size.h"
#include "blasfeo_common.h"
#include "blasfeo_d_aux.h"
#include "hpipm_common.h"
#include "hpipm_d_cond.h"
#include "hpipm_d_ocp_qp.h"
#include "hpipm_d_ocp_qp_dim.h"
#include "hpipm_d_ocp_qp_red.h"
#include "hpipm_d_ocp_qp_res.h"
#include "hpipm_d_ocp_qp_seed.h"
#include "hpipm_d_ocp_qp_sol.h"
#include "hpipm_d_part_cond.h"

/* --------------------------------------------------------------------------
 * BLASFEO sizing shims (mirroring external/blasfeo/auxiliary/)
 * -------------------------------------------------------------------------- */

static constexpr size_t acados_mock_blasfeo_memsize_dmat(int m, int n)
{
#if defined(MF_COLMAJ) || defined(LA_EXTERNAL_BLAS_WRAPPER)
    int tmp = m < n ? m : n;
    size_t memsize = (m * n + tmp) * sizeof(double);
#else  // MF_PANELMAJ
    const int bs = D_PS;
    const int nc = D_PLD;
    const int al = bs * nc;
    int pm = (m + bs - 1) / bs * bs;
    int cn = (n + nc - 1) / nc * nc;
    int tmp = m < n ? (m + al - 1) / al * al : (n + al - 1) / al * al;
    size_t memsize = (pm * cn + tmp) * sizeof(double);
#endif
    memsize = (memsize + CACHE_LINE_SIZE - 1) / CACHE_LINE_SIZE * CACHE_LINE_SIZE;
    return memsize;
}

static constexpr size_t acados_mock_blasfeo_memsize_dvec(int m)
{
#if defined(MF_COLMAJ) || defined(LA_EXTERNAL_BLAS_WRAPPER)
    size_t memsize = m * sizeof(double);
#else  // MF_PANELMAJ
    const int bs = D_PS;
    int pm = (m + bs - 1) / bs * bs;
    size_t memsize = pm * sizeof(double);
#endif
    return memsize;
}

/* --------------------------------------------------------------------------
 * HPIPM OCP QP sizing & dim-manipulation shims (mirroring external/hpipm/)
 * -------------------------------------------------------------------------- */

static constexpr hpipm_size_t acados_mock_d_ocp_qp_dim_memsize(int N)
{
    hpipm_size_t size = 0;

    size += 10 * (N + 1) * sizeof(int);

    size = (size + 8 - 1) / 8 * 8;  // make multiple of 8 bytes

    return size;
}

static constexpr hpipm_size_t acados_mock_d_ocp_qp_memsize(struct d_ocp_qp_dim *dim)
{
    int N = dim->N;
    int *nx = dim->nx;
    int *nu = dim->nu;
    int *nb = dim->nb;
    int *ng = dim->ng;
    int *ns = dim->ns;
    int *nbue = dim->nbue;
    int *nbxe = dim->nbxe;
    int *nge = dim->nge;

    int ii = 0;

    int nvt = 0;
    int net = 0;
    int nct = 0;
    for (ii = 0; ii < N; ii++)
    {
        nvt += nx[ii] + nu[ii] + 2 * ns[ii];
        net += nx[ii + 1];
        nct += 2 * nb[ii] + 2 * ng[ii] + 2 * ns[ii];
    }
    nvt += nx[ii] + nu[ii] + 2 * ns[ii];
    nct += 2 * nb[ii] + 2 * ng[ii] + 2 * ns[ii];

    hpipm_size_t size = 0;

    size += 5 * (N + 1) * sizeof(int);
    size += 3 * (N + 1) * sizeof(int *);
    size += 2 * (N + 1) * sizeof(struct blasfeo_dmat);
    size += 1 * N * sizeof(struct blasfeo_dmat);
    size += 5 * (N + 1) * sizeof(struct blasfeo_dvec);
    size += 1 * N * sizeof(struct blasfeo_dvec);

    for (ii = 0; ii < N; ii++)
    {
        size += nb[ii] * sizeof(int);
        size += (nb[ii] + ng[ii]) * sizeof(int);
        size += (nbue[ii] + nbxe[ii] + nge[ii]) * sizeof(int);
        size += acados_mock_blasfeo_memsize_dmat(nu[ii] + nx[ii] + 1, nx[ii + 1]);
        size += acados_mock_blasfeo_memsize_dmat(nu[ii] + nx[ii] + 1, nu[ii] + nx[ii]);
        size += acados_mock_blasfeo_memsize_dmat(nu[ii] + nx[ii], ng[ii]);
        size += acados_mock_blasfeo_memsize_dvec(2 * ns[ii]);
    }
    ii = N;
    size += nb[ii] * sizeof(int);
    size += (nb[ii] + ng[ii]) * sizeof(int);
    size += (nbue[ii] + nbxe[ii] + nge[ii]) * sizeof(int);
    size += acados_mock_blasfeo_memsize_dmat(nu[ii] + nx[ii] + 1, nu[ii] + nx[ii]);
    size += acados_mock_blasfeo_memsize_dmat(nu[ii] + nx[ii], ng[ii]);
    size += acados_mock_blasfeo_memsize_dvec(2 * ns[ii]);

    size += 1 * acados_mock_blasfeo_memsize_dvec(nvt);
    size += 1 * acados_mock_blasfeo_memsize_dvec(net);
    size += 3 * acados_mock_blasfeo_memsize_dvec(nct);

    size += (N + 1) * sizeof(int);

    size = (size + 63) / 64 * 64;
    size += 64;

    return size;
}

static constexpr hpipm_size_t acados_mock_d_ocp_qp_sol_memsize(struct d_ocp_qp_dim *dim)
{
    int N = dim->N;
    int *nx = dim->nx;
    int *nu = dim->nu;
    int *nb = dim->nb;
    int *ng = dim->ng;
    int *ns = dim->ns;

    int ii = 0;

    int nvt = 0;
    int net = 0;
    int nct = 0;
    for (ii = 0; ii < N; ii++)
    {
        nvt += nu[ii] + nx[ii] + 2 * ns[ii];
        net += nx[ii + 1];
        nct += 2 * nb[ii] + 2 * ng[ii] + 2 * ns[ii];
    }
    nvt += nu[ii] + nx[ii] + 2 * ns[ii];
    nct += 2 * nb[ii] + 2 * ng[ii] + 2 * ns[ii];

    hpipm_size_t size = 0;

    size += 3 * (N + 1) * sizeof(struct blasfeo_dvec);
    size += 1 * N * sizeof(struct blasfeo_dvec);

    size += 1 * acados_mock_blasfeo_memsize_dvec(nvt);
    size += 1 * acados_mock_blasfeo_memsize_dvec(net);
    size += 2 * acados_mock_blasfeo_memsize_dvec(nct);

    size = (size + 63) / 64 * 64;
    size += 64;

    return size;
}

/* HPIPM's sol, seed, and res share the exact same vector layout and byte count. */
static constexpr hpipm_size_t acados_mock_d_ocp_qp_seed_memsize(struct d_ocp_qp_dim *dim)
{
    return acados_mock_d_ocp_qp_sol_memsize(dim);
}

static constexpr hpipm_size_t acados_mock_d_ocp_qp_res_memsize(struct d_ocp_qp_dim *dim)
{
    return acados_mock_d_ocp_qp_sol_memsize(dim);
}

static constexpr hpipm_size_t acados_mock_d_ocp_qp_res_ws_memsize(struct d_ocp_qp_dim *dim)
{
    int ii = 0;

    int N = dim->N;
    int *nb = dim->nb;
    int *ng = dim->ng;
    int *ns = dim->ns;

    int nbM = 0;
    int ngM = 0;
    int nsM = 0;
    for (ii = 0; ii <= N; ii++)
    {
        nbM = nb[ii] > nbM ? nb[ii] : nbM;
        ngM = ng[ii] > ngM ? ng[ii] : ngM;
        nsM = ns[ii] > nsM ? ns[ii] : nsM;
    }

    hpipm_size_t size = 0;

    size += 4 * sizeof(struct blasfeo_dvec);

    size += 2 * acados_mock_blasfeo_memsize_dvec(nbM + ngM);
    size += 1 * acados_mock_blasfeo_memsize_dvec(nsM);
    size += 1 * acados_mock_blasfeo_memsize_dvec(2 * nbM + 2 * ngM + 2 * nsM);

    size = (size + 63) / 64 * 64;
    size += 1 * 64;

    return size;
}

static constexpr void acados_mock_d_ocp_qp_dim_reduce_eq_dof(
        struct d_ocp_qp_dim *dim, struct d_ocp_qp_dim *dim_red)
{
    int ii = 0;

    dim_red->nu[0] = dim->nu[0] - dim->nbue[0];
    dim_red->nx[0] = dim->nx[0] - dim->nbxe[0];
    dim_red->nbu[0] = dim->nbu[0] - dim->nbue[0];
    dim_red->nbx[0] = dim->nbx[0] - dim->nbxe[0];
    dim_red->nb[0] = dim_red->nbu[0] + dim_red->nbx[0];
    dim_red->ng[0] = dim->ng[0];
    dim_red->ns[0] = dim->ns[0];
    dim_red->nbue[0] = 0;
    dim_red->nbxe[0] = 0;
    dim_red->nge[0] = dim->nge[0];

    for (ii = 1; ii <= dim->N; ii++)
    {
        dim_red->nu[ii] = dim->nu[ii] - dim->nbue[ii];
        dim_red->nx[ii] = dim->nx[ii];
        dim_red->nbu[ii] = dim->nbu[ii] - dim->nbue[ii];
        dim_red->nbx[ii] = dim->nbx[ii];
        dim_red->nb[ii] = dim_red->nbu[ii] + dim_red->nbx[ii];
        dim_red->ng[ii] = dim->ng[ii];
        dim_red->ns[ii] = dim->ns[ii];
        dim_red->nbue[ii] = 0;
        dim_red->nbxe[ii] = dim->nbxe[ii];
        dim_red->nge[ii] = dim->nge[ii];
    }
}

static constexpr hpipm_size_t acados_mock_d_ocp_qp_reduce_eq_dof_ws_memsize(struct d_ocp_qp_dim *dim)
{
    int ii = 0;

    int N = dim->N;
    int *nu = dim->nu;
    int *nx = dim->nx;
    int *nb = dim->nb;
    int *ng = dim->ng;

    int nuxM = nu[0] + nx[0];
    int nbgM = nb[0] + ng[0];
    for (ii = 1; ii <= N; ii++)
    {
        nuxM = nu[ii] + nx[ii] > nuxM ? nu[ii] + nx[ii] : nuxM;
        nbgM = nb[ii] + ng[ii] > nbgM ? nb[ii] + ng[ii] : nbgM;
    }

    hpipm_size_t size = 0;

    size += 2 * nuxM * sizeof(int);
    size += nbgM * sizeof(int);

    size += 3 * sizeof(struct blasfeo_dvec);

    size += 2 * acados_mock_blasfeo_memsize_dvec(nuxM);
    size += 1 * acados_mock_blasfeo_memsize_dvec(nbgM);

    size = (size + 63) / 64 * 64;
    size += 64;

    return size;
}

static constexpr void acados_mock_d_part_cond_qp_compute_block_size(int N, int N2, int *block_size)
{
    int ii = 0;

    if (N2 == 0 && N == 0)
    {
        block_size[0] = 0;
        return;
    }

    int bs0 = N / N2;

    for (ii = 0; ii < N - N2 * bs0; ii++)
        block_size[ii] = bs0 + 1;
    for (; ii < N2; ii++)
        block_size[ii] = bs0;
    block_size[N2] = 0;
}

static constexpr void acados_mock_d_part_cond_qp_compute_dim(
        struct d_ocp_qp_dim *ocp_dim, int *block_size, struct d_ocp_qp_dim *part_dense_dim)
{
    int *nx = ocp_dim->nx;
    int *nu = ocp_dim->nu;
    int *nb = ocp_dim->nb;
    int *nbx = ocp_dim->nbx;
    int *nbu = ocp_dim->nbu;
    int *ng = ocp_dim->ng;
    int *ns = ocp_dim->ns;
    int *nbxe = ocp_dim->nbxe;
    int *nbue = ocp_dim->nbue;
    int *nge = ocp_dim->nge;

    int N2 = part_dense_dim->N;
    int *nx2 = part_dense_dim->nx;
    int *nu2 = part_dense_dim->nu;
    int *nb2 = part_dense_dim->nb;
    int *nbx2 = part_dense_dim->nbx;
    int *nbu2 = part_dense_dim->nbu;
    int *ng2 = part_dense_dim->ng;
    int *ns2 = part_dense_dim->ns;
    int *nbxe2 = part_dense_dim->nbxe;
    int *nbue2 = part_dense_dim->nbue;
    int *nge2 = part_dense_dim->nge;

    int ii = 0;
    int jj = 0;
    int N_tmp = 0;

    for (ii = 0; ii < N2; ii++)
    {
        nx2[ii] = nx[N_tmp + 0];
        nu2[ii] = nu[N_tmp + 0];
        nbx2[ii] = nbx[N_tmp + 0];
        nbu2[ii] = nbu[N_tmp + 0];
        nb2[ii] = nb[N_tmp + 0];
        ng2[ii] = ng[N_tmp + 0];
        ns2[ii] = ns[N_tmp + 0];
        nbxe2[ii] = nbxe[N_tmp + 0];
        nbue2[ii] = nbue[N_tmp + 0];
        nge2[ii] = nge[N_tmp + 0];
        for (jj = 1; jj < block_size[ii]; jj++)
        {
            nx2[ii] += 0;
            nu2[ii] += nu[N_tmp + jj];
            nbx2[ii] += 0;
            nbu2[ii] += nbu[N_tmp + jj];
            nb2[ii] += nbu[N_tmp + jj];
            ng2[ii] += ng[N_tmp + jj] + nbx[N_tmp + jj];
            ns2[ii] += ns[N_tmp + jj];
            nbxe2[ii] += 0;
            nbue2[ii] += nbue[N_tmp + jj];
            nge2[ii] += nge[N_tmp + jj] + nbxe[N_tmp + jj];
        }
        N_tmp += block_size[ii];
    }

    ii = N2;
    nx2[ii] = nx[N_tmp + 0];
    nu2[ii] = nu[N_tmp + 0];
    nbx2[ii] = nbx[N_tmp + 0];
    nbu2[ii] = nbu[N_tmp + 0];
    nb2[ii] = nb[N_tmp + 0];
    ng2[ii] = ng[N_tmp + 0];
    ns2[ii] = ns[N_tmp + 0];
    nbxe2[ii] = nbxe[N_tmp + 0];
    nbue2[ii] = nbue[N_tmp + 0];
    nge2[ii] = nge[N_tmp + 0];
    for (jj = 1; jj < block_size[ii] + 1; jj++)
    {
        nx2[ii] += 0;
        nu2[ii] += nu[N_tmp + jj];
        nbx2[ii] += 0;
        nbu2[ii] += nbu[N_tmp + jj];
        nb2[ii] += nbu[N_tmp + jj];
        ng2[ii] += ng[N_tmp + jj] + nbx[N_tmp + jj];
        ns2[ii] += ns[N_tmp + jj];
        nbxe2[ii] += 0;
        nbue2[ii] += nbue[N_tmp + jj];
        nge2[ii] += nge[N_tmp + jj] + nbxe[N_tmp + jj];
    }
}

static constexpr hpipm_size_t acados_mock_d_cond_qp_ws_memsize(
        struct d_ocp_qp_dim *ocp_dim, struct d_cond_qp_arg *cond_arg)
{
    int ii = 0;
    int nu_tmp = 0;

    int N = ocp_dim->N;
    int *nx = ocp_dim->nx;
    int *nu = ocp_dim->nu;
    int *nb = ocp_dim->nb;
    int *ng = ocp_dim->ng;

    int nxM = 0;
    int nuM = 0;
    int nbM = 0;
    int ngM = 0;

    for (ii = 0; ii < N; ii++)
    {
        nxM = nx[ii] > nxM ? nx[ii] : nxM;
        nuM = nu[ii] > nuM ? nu[ii] : nuM;
        nbM = nb[ii] > nbM ? nb[ii] : nbM;
        ngM = ng[ii] > ngM ? ng[ii] : ngM;
    }
    ii = N;
    nxM = nx[ii] > nxM ? nx[ii] : nxM;
    nuM = nu[ii] > nuM ? nu[ii] : nuM;
    nbM = nb[ii] > nbM ? nb[ii] : nbM;
    ngM = ng[ii] > ngM ? ng[ii] : ngM;

    hpipm_size_t size = 0;

    size += 1 * N * sizeof(struct blasfeo_dmat);
    size += 1 * N * sizeof(struct blasfeo_dvec);
    size += 2 * sizeof(struct blasfeo_dvec);
    if (cond_arg->cond_alg == 0)
    {
        size += 1 * (N + 1) * sizeof(struct blasfeo_dmat);
        size += 2 * sizeof(struct blasfeo_dmat);
        size += 1 * (N + 1) * sizeof(struct blasfeo_dvec);
    }
    else
    {
        size += 1 * sizeof(struct blasfeo_dmat);
    }
    size += 1 * (nbM + ngM) * sizeof(int);

    nu_tmp = 0;
    for (ii = 0; ii < N; ii++)
    {
        nu_tmp += nu[ii];
        size += acados_mock_blasfeo_memsize_dmat(nu_tmp + nx[0] + 1, nx[ii + 1]);
    }
    if (cond_arg->cond_alg == 0)
    {
        for (ii = 0; ii <= N; ii++)
            size += acados_mock_blasfeo_memsize_dmat(nu[ii] + nx[ii] + 1, nu[ii] + nx[ii]);
        size += acados_mock_blasfeo_memsize_dmat(nxM + 1, nxM);
        size += acados_mock_blasfeo_memsize_dmat(nuM + nxM + 1, nxM);
        for (ii = 0; ii <= N; ii++)
            size += acados_mock_blasfeo_memsize_dvec(nu[ii] + nx[ii]);
    }
    else
    {
        nu_tmp = 0;
        for (ii = 0; ii < N; ii++)
            nu_tmp += nu[ii];
        size += acados_mock_blasfeo_memsize_dmat(nu_tmp + nxM + 1, nxM);
    }

    for (ii = 0; ii < N; ii++)
        size += 1 * acados_mock_blasfeo_memsize_dvec(nx[ii + 1]);
    size += 1 * acados_mock_blasfeo_memsize_dvec(nbM + ngM);
    size += 1 * acados_mock_blasfeo_memsize_dvec(nuM + nxM);

    size += 1 * 64;
    size += 1 * 8;

    size = (size + 63) / 64 * 64;

    return size;
}

static constexpr hpipm_size_t acados_mock_d_part_cond_qp_ws_memsize(
        struct d_ocp_qp_dim *ocp_dim, int *block_size,
        struct d_ocp_qp_dim *part_dense_dim, struct d_part_cond_qp_arg *part_cond_arg)
{
    struct d_ocp_qp_dim tmp_ocp_dim = {};

    int ii = 0;
    int N2 = part_dense_dim->N;

    hpipm_size_t size = 0;

    size += (N2 + 1) * sizeof(struct d_cond_qp_ws);

    int N_tmp = 0;
    for (ii = 0; ii <= N2; ii++)
    {
        tmp_ocp_dim.N = block_size[ii];
        tmp_ocp_dim.nx = ocp_dim->nx + N_tmp;
        tmp_ocp_dim.nu = ocp_dim->nu + N_tmp;
        tmp_ocp_dim.nbx = ocp_dim->nbx + N_tmp;
        tmp_ocp_dim.nbu = ocp_dim->nbu + N_tmp;
        tmp_ocp_dim.nb = ocp_dim->nb + N_tmp;
        tmp_ocp_dim.ng = ocp_dim->ng + N_tmp;
        tmp_ocp_dim.ns = ocp_dim->ns + N_tmp;

        size += acados_mock_d_cond_qp_ws_memsize(&tmp_ocp_dim, part_cond_arg->cond_arg + ii);

        N_tmp += block_size[ii];
    }

    size = (size + 63) / 64 * 64;
    size += 1 * 64;

    return size;
}

/* Redirect BLASFEO & HPIPM symbols for downstream acados *_self headers */
#define blasfeo_memsize_dmat acados_mock_blasfeo_memsize_dmat
#define blasfeo_memsize_dvec acados_mock_blasfeo_memsize_dvec
#define d_ocp_qp_dim_memsize acados_mock_d_ocp_qp_dim_memsize
#define d_ocp_qp_memsize acados_mock_d_ocp_qp_memsize
#define d_ocp_qp_sol_memsize acados_mock_d_ocp_qp_sol_memsize
#define d_ocp_qp_seed_memsize acados_mock_d_ocp_qp_seed_memsize
#define d_ocp_qp_res_memsize acados_mock_d_ocp_qp_res_memsize
#define d_ocp_qp_res_ws_memsize acados_mock_d_ocp_qp_res_ws_memsize
#define d_ocp_qp_dim_reduce_eq_dof acados_mock_d_ocp_qp_dim_reduce_eq_dof
#define d_ocp_qp_reduce_eq_dof_ws_memsize acados_mock_d_ocp_qp_reduce_eq_dof_ws_memsize
#define d_part_cond_qp_compute_block_size acados_mock_d_part_cond_qp_compute_block_size
#define d_part_cond_qp_compute_dim acados_mock_d_part_cond_qp_compute_dim
#define d_part_cond_qp_ws_memsize acados_mock_d_part_cond_qp_ws_memsize

#endif  // TEST_CONSTEXPR_SIZING_MOCK_BLASFEO_HPIPM_CONSTEXPR_HPP_
