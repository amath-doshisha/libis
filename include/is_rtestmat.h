/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_RTESTMAT_H
#define IS_RTESTMAT_H

#include<is_rmulti.h>

// Toeplitz matrix
void libis_rmat_toeplitz(int m, int n, rmulti **A, int LDA, int k, double *a, int offset);

// Cauchy matrix
void libis_rmat_hilbert(int m, int n, rmulti **A, int LDA);

#endif
