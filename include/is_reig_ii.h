/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef ISYS_REIG_II_H
#define ISYS_REIG_II_H

#include<is_rmulti.h>

void libis_reig_ii(int n, rmulti **X, int LDX, rmulti **A, int LDA, rmulti **lambda, int debug);
void libis_reig_ii_1pair(int n, rmulti **x, rmulti **A, int LDA, rmulti *lambda, int debug);

#endif
