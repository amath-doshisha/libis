/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_DSOLVE_H
#define IS_DSOLVE_H

// Sove A*X=B by LU decomposition
// X: input=B, output=X
// A: input=A, output=destroyed
int libis_dsolve(int n, int NRHS, double *B, int LDB, double *A, int LDA);

// R=B-A*X
void libis_dsolve_residual(int n, int NRHS, double *R, int LDR, double *A, int LDA, double *X, int LDX, double *B, int LDB);

// Sove A*X=B by LU decomposition
// X: input=B, output=X
// A: input=A, output=destroyed
int libis_dsolve_gauss_lu(int n, int NRHS, double *B, int LDB, double *A, int LDA);

// Sove A*X=B by Gauss sweeper
// X: input=B, output=X
// A: input=A, output=destroyed
int libis_dsolve_gauss_sweeper(int n, int NRHS, double *B, int LDB, double *A, int LDA);

#endif
