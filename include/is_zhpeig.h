/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_ZHPEIG_H
#define IS_ZHPEIG_H

// ニュートン型反復の最大反復回数
#define ZHPEIG_STEP_MAX 35

enum { ZHPEIG_NONE=0, ZHPEIG_CONVERGENT, ZHPEIG_DIVERGENT, ZHPEIG_SINGULAR, ZHPEIG_NUM };

// hyperplane constrained method
int libis_zhpeig(int n, dcomplex *X, int LDX, dcomplex *Lambda, dcomplex *A, int LDA, int debug);

// hyperplane constrained method for a pair
int libis_zhpeig_1pair(int n, dcomplex *x, dcomplex *lambda, double *E, int *Step, dcomplex *A, int LDA, dcomplex *z, int debug);

// JM=A-lambda*I-x*w'/C
void libis_zhpeig_jacobi_mat(int n, dcomplex *JM, int LDJM, dcomplex *A, int LDA, dcomplex *X, dcomplex *W, dcomplex lambda, dcomplex C);

#endif
