/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_CSOLVE_H
#define IS_CSOLVE_H

#include<is_cmulti.h>

/**
 @file  is_csolve.h
 @brief 多倍長精度複素数型 cmultiによる線形方程式A*X=Bの解法に関する関数の宣言.
 */


// solve A*X=B where A(n,n), B(n,m) and X(n,m)
int libis_cmat_lsolve_cmat_cmat(int n, int m, cmulti **X, int LDX, cmulti **A, int LDA, cmulti **B, int LDB);
int libis_cmat_lsolve_cmat_rmat(int n, int m, cmulti **X, int LDX, cmulti **A, int LDA, rmulti **B, int LDB);
int libis_cmat_lsolve_rmat_cmat(int n, int m, cmulti **X, int LDX, rmulti **A, int LDA, cmulti **B, int LDB);

// solve X*A=B where A(n,n), B(m,n) and X(m,n)
int libis_cmat_rsolve_cmat_cmat(int n, int m, cmulti **X, int LDX, cmulti **A, int LDA, cmulti **B, int LDB);
int libis_cmat_rsolve_cmat_rmat(int n, int m, cmulti **X, int LDX, cmulti **A, int LDA, rmulti **B, int LDB);
int libis_cmat_rsolve_rmat_cmat(int n, int m, cmulti **X, int LDX, rmulti **A, int LDA, cmulti **B, int LDB);

// Sove A*X=B by LU decomposition
// X: input=B, output=X
// A: input=A, output=destroyed
void libis_csolve(int n, int NRHS, cmulti **B, int LDB, cmulti **A, int LDA, int *info);

// R=B-A*X
void libis_csolve_residual(int n, int NRHS, cmulti **R, int LDR, cmulti **A, int LDA, cmulti **X, int LDX, cmulti **B, int LDB);

// Sove A*X=B by LU decomposition
// X: input=B, output=X
// A: input=A, output=destroyed
void libis_csolve_lu(int n, int NRHS, cmulti **B, int LDB, cmulti **A, int LDA, int *info);
void libis_csolve_lu_decomp(int n, cmulti **A, int LDA, int *p, int *info);
void libis_csolve_lu_backsubs(int n, int NRHS, cmulti **B, int LDB, cmulti **A, int LDA, int *p);

// Sove A*X=B by Gauss sweeper
// X: input=B, output=X
// A: input=A, output=destroyed
void libis_csolve_gauss_sweeper(int n, int NRHS, cmulti **B, int LDB, cmulti **A, int LDA, int *info);

#endif
