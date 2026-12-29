/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef REIG_DQDS_H
#define REIG_DQDS_H

#include<is_rmulti.h>

void reig_sym2x2(rmulti *lambda1, rmulti *lambda2, rmulti *x1, rmulti *x2, rmulti *x3);
void reig_Johnson_shift(rmulti *dmu, int m0, int k, int m, rmulti **q, rmulti **e, rmulti **W);
void reig_dqds(int m, rmulti **lambda, rmulti **b, rmulti **a, int debug);

#endif

