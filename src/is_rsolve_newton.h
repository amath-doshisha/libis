/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef ISYS_RSOLVE_NEWTON_H
#define ISYS_RSOLVE_NEWTON_H

#include<is_rmulti.h>

enum { RSOLVE_NEWTON_SUCCESS=0,
       RSOLVE_NEWTON_FAILED=1,
       RSOLVE_NEWTON_FAILED_MORESTEP,
       RSOLVE_NEWTON_FAILED_STEPMAX
};

void libis_rsolve_func_residual(int m, rmulti *norm, rmulti **F, rmulti **x, func_t *fF);
int libis_rsolve_newton(int m, rmulti **x, func_t *fF, int step_max, int debug);
int libis_rsolve_krawczyk(int m, rmulti **e, rmulti **x, func_t *fF, int debug);

#endif
