/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_ICSOLVE_H
#define IS_ICSOLVE_H

#include<is_cmulti.h>


// solve A*X=B where A(n,n), B(n,m) and X(n,m)
int libis_icmat_lsolve_icmat_icmat(int n, int m, cmulti **X0, cmulti **X1, int LDX, cmulti **A0, cmulti **A1, int LDA, cmulti **B0, cmulti **B1, int LDB);
int libis_icmat_lsolve_icmat_irmat(int n, int m, cmulti **X0, cmulti **X1, int LDX, cmulti **A0, cmulti **A1, int LDA, rmulti **B0, rmulti **B1, int LDB);
int libis_icmat_lsolve_irmat_icmat(int n, int m, cmulti **X0, cmulti **X1, int LDX, rmulti **A0, rmulti **A1, int LDA, cmulti **B0, cmulti **B1, int LDB);
// solve X*A=B where A(n,n), B(m,n) and X(m,n)
int libis_icmat_rsolve_icmat_icmat(int n, int m, cmulti **X0, cmulti **X1, int LDX, cmulti **A0, cmulti **A1, int LDA, cmulti **B0, cmulti **B1, int LDB);
int libis_icmat_rsolve_icmat_irmat(int n, int m, cmulti **X0, cmulti **X1, int LDX, cmulti **A0, cmulti **A1, int LDA, rmulti **B0, rmulti **B1, int LDB);
int libis_icmat_rsolve_irmat_icmat(int n, int m, cmulti **X0, cmulti **X1, int LDX, rmulti **A0, rmulti **A1, int LDA, cmulti **B0, cmulti **B1, int LDB);


void libis_icsolve(int n, int NRHS, cmulti **B0, cmulti **B1, int LDB, cmulti **A0, cmulti **A1, int LDA, int *info);
void libis_icsolve_gauss_sweeper(int n, int NRHS, cmulti **B0, cmulti **B1, int LDB, cmulti **A0, cmulti **A1, int LDA, int *info);

#endif
