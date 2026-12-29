/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_CHPEIG_H
#define IS_CHPEIG_H

#include<is_cmulti.h>

// ニュートン型反復の最大反復回数
#define CHPEIG_STEP_MAX 100

// info type
enum { CHPEIG_NONE=0, CHPEIG_CONVERGENT, CHPEIG_DIVERGENT, CHPEIG_SINGULAR, CHPEIG_RECOMPUTE, CHPEIG_NUM };

int libis_get_next_prec(int prec);

// hyperplane constrained method
int libis_chpeig(int n, cmulti **X, int LDX, cmulti **Lambda, cmulti **A, int LDA, int debug);
int libis_chpeig_verify(int n, cmulti **X, int LDX, cmulti **Lambda, cmulti **XE, int LDXE, cmulti **LE, cmulti **A, int LDA, int prec_verify, int *prec, int *kprec, int debug);

// hyperplane constrained method for a pair
int libis_chpeig_1pair(int n, cmulti **x, cmulti *lambda, rmulti *E, int *Step, cmulti **A, int LDA, cmulti **z, int debug);

// JM=A-lambda*I-x*w'/C
void libis_chpeig_jacobi_mat(int n, cmulti **JM, int LDJM, cmulti **A, int LDA, cmulti **x, cmulti **w, cmulti *lambda, cmulti *C);

#endif
