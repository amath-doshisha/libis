/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_DEIG_DQDS_H
#define IS_DEIG_DQDS_H

void libis_deig_sym2x2(double *lambda1, double *lambda2, double x1, double x2, double x3);
double libis_deig_johnson_shift(int m0, int k, int m, double *q, double *e, double *W);
void libis_deig_dqds(int m, double *lambda, double *b, double *a, int debug);

#endif
