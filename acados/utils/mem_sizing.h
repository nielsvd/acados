/*
 * Copyright (c) The acados authors.
 *
 * This file is part of acados.
 *
 * Licensed under the 2-Clause BSD License.
 */

#ifndef ACADOS_UTILS_MEM_SIZING_H_
#define ACADOS_UTILS_MEM_SIZING_H_

#ifdef __cplusplus
extern "C" {
#endif

#include "acados/utils/types.h"

ACADOS_CONSTEXPR void acados_make_int_multiple_of(acados_size_t num, acados_size_t *size)
{
    // avoid changes for num < 2
    if(num>1)
    // round integer size up to next multiple of num;
    *size = (*size + num - 1) / num * num;
}

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif  // ACADOS_UTILS_MEM_SIZING_H_
