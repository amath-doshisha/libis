/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_CTESTMAT_H
#define IS_CTESTMAT_H

#include<is_cmulti.h>

void libis_cmat_toeplitz(int m, int n, cmulti **A, int LDA, int k, double *a, int offset);
void libis_cmat_hilbert(int m, int n, cmulti **A, int LDA);

#endif
