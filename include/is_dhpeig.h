/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_DHPEIG_H
#define IS_DHPEIG_H

// ニュートン型反復の最大反復回数
#define DHPEIG_STEP_MAX 35

enum { DHPEIG_NONE=0, DHPEIG_CONVERGENT, DHPEIG_DIVERGENT, DHPEIG_SINGULAR, DHPEIG_NUM };

// Hyperplane constrained method. Returns k converged real eigenpairs (0 <= k <= n).
// Only the first k columns of X and entries of Lambda are valid.
// With repeated eigenvalues, k may be less than n, including zero.
int dhpeig(int n, double *A, int LDA, double *X, int LDX, double *Lambda, int debug);

// hyperplane constrained method for a pair
int dhpeig_1pair(int n, double *A, int LDA, double *z, double *x, double *Lambda, double *E, int *Step, int debug);

// JM=A-lambda*I-x*w'/C
void dhpeig_jacobi_mat(int n, double *JM, int LDJM, double *A, int LDA, double *X, double *W, double lambda, double C);

#endif
