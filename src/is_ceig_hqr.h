/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_CEIG_HQR_H
#define IS_CEIG_HQR_H

#include<is_rmulti.h>
#include<is_cmulti.h>

// QR method for computing eigenvalues of the Hessenberg-type matrix
void libis_ceig_hqr(int n, cmulti **lambda, cmulti **A, int LDA, int debug);
void libis_ceig_hqr_mt(int m, int n, cmulti **B, int LDB, cmulti **lambda, cmulti **A, int LDA, int debug);
#endif
