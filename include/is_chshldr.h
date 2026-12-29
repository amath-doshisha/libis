/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_CHSHLDR_H
#define IS_CHSHLDR_H

#include<is_rmulti.h>
#include<is_cmulti.h>

/**
 @file  is_chshldr.h
*/

// size(x)=n
// h[0]=0; ...; h[k-1]=0; h[k]=-s*xi; h[k+1]=x[k+1]; ...; h[n-1]=x[n-1];
void libis_chouseholder_vec(int n, int k, cmulti **h, rmulti *alpha, cmulti **x);
// B=A*H, H=I-alpha*h*h'
void libis_chouseholder_right(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, int k, cmulti **h, rmulti *alpha);
// B=H*A, H=I-alpha*h*h'
void libis_chouseholder_left(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, int k, cmulti **h, rmulti *alpha);

void libis_chouseholder(int n, int k0, int nH, int k, cmulti **h, rmulti *alpha, cmulti **H, int LDH, rmulti **Alpha, cmulti **x);


void libis_chouseholder_qr(int n, cmulti **R, int LDR, cmulti **H, rmulti **alpha, cmulti **A, int LDA);
void libis_chouseholder_qr_nstep(int n, cmulti **A, int LDA, cmulti **H, rmulti **alpha, int step);
#endif
