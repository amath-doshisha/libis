/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_DTESTMAT_H
#define IS_DTESTMAT_H

void libis_dmat_toeplitz(int m, int n, double *A, int LDA, int k, double *a, int offset);
void libis_dmat_frank(int m, int n, double *A, int LDA, int param);
double libis_dfact(double x);
void libis_dmat_ipjfact(int m, int n, double *A, int LDA, int param);

#endif
