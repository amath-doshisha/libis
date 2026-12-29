/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_IRSOLVE_H
#define IS_IRSOLVE_H

#include<is_rmulti.h>

// solve A*X=B where A(n,n), B(n,m) and X(n,m)
int libis_irmat_lsolve_irmat_irmat(int n, int m, rmulti **X0, rmulti **X1, int LDX, rmulti **A0, rmulti **A1, int LDA, rmulti **B0, rmulti **B1, int LDB);
// solve X*A=B where A(n,n), B(m,n) and X(m,n)
int libis_irmat_rsolve_irmat_irmat(int n, int m, rmulti **X0, rmulti **X1, int LDX, rmulti **A0, rmulti **A1, int LDA, rmulti **B0, rmulti **B1, int LDB);

void libis_irsolve(int n, int NRHS, rmulti **B0, rmulti **B1, int LDB, rmulti **A0, rmulti **A1, int LDA, int *info);
void libis_irsolve_lu(int n, int NRHS, rmulti **B0, rmulti **B1, int LDB, rmulti **A0, rmulti **A1, int LDA, int *info);
void libis_irsolve_lu_decomp(int n, rmulti **A0, rmulti **A1, int LDA, int *p0, int *p1, int *info);
void libis_irsolve_lu_backsubs(int n, int NRHS, rmulti **B0, rmulti **B1, int LDB, rmulti **A0, rmulti **A1, int LDA, int *p0, int *p1);
void libis_irsolve_gauss_sweeper(int n, int NRHS, rmulti **B0, rmulti **B1, int LDB, rmulti **A0, rmulti **A1, int LDA, int *info);

#endif
