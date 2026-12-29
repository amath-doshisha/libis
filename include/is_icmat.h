/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef ISYS_ICMAT_H
#define ISYS_ICMAT_H

#include<is_cmulti.h>


/**
 @file  is_icmat.h
 @brief 多倍長精度複素数型 cmultiの機械区間演算の行列に関する関数の宣言.
*/

/*
 * setting
 */
// [B0,B1]=[A0,A1]
void libis_icmat_copy_icmat(int m, int n, cmulti **B0, int LDB0, cmulti **B1, int LDB1, cmulti **A0, int LDA0, cmulti **A1, int LDA1);
// [B0,B1]=[A0,A1]
void libis_icmat_copy_irmat(int m, int n, cmulti **B0, int LDB0, cmulti **B1, int LDB1, rmulti **A0, int LDA0, rmulti **A1, int LDA1);
// [B0,B1]=[A0,A1]
void libis_icmat_copy_rmat(int m, int n, cmulti **B0, int LDB0, cmulti **B1, int LDB1, rmulti **A0, int LDA0);

/*
 * I/O
 */
void libis_icmat_print(int m, int n, cmulti **A0, int LDA0, cmulti **A1, int LDA1, char *name, char format, int digits);

/*
 * casting
 */
void libis_icmat_get_s(int m, int n, char **B, int LDB, cmulti **A0, int LDA0, cmulti **A1, int LDA1, char format, int digits);

/*
 * operations
 */
// [B0,B1]=[A0,A1]'
void libis_icmat_transpose_icmat(int m, int n, cmulti **B0, int LDB0, cmulti **B1, int LDB1, cmulti **A0, int LDA0, cmulti **A1, int LDA1);
void libis_icmat_transpose_irmat(int m, int n, cmulti **B0, int LDB0, cmulti **B1, int LDB1, rmulti **A0, int LDA0, rmulti **A1, int LDA1);
// [B0,B1]=[A0,A1]'
void libis_icmat_ctranspose_icmat(int m, int n, cmulti **B0, int LDB0, cmulti **B1, int LDB1, cmulti **A0, int LDA0, cmulti **A1, int LDA1);
// [m+r,m-r]=[A0,A1]
void libis_cmat_mid_icmat(int m, int n, cmulti **mid, int LDmid, cmulti **A0, int LDA0, cmulti **A1, int LDA1);
// [m+r,m-r]=[A0,A1]
void libis_cmat_rad_icmat(int m, int n, cmulti **rad, int LDrad, cmulti **A0, int LDA0, cmulti **A1, int LDA1);
// [m+r,m-r]=[A0,A1]
void libis_icmat_mr(int m, int n, cmulti **mid, int LDmid, cmulti **rad, int LDrad, cmulti **A0, int LDA0, cmulti **A1, int LDA1);
// Ac=(A1+A0)/2, Ar=A1-A0
void libis_icmat_center_radius(int m, int n, cmulti **Ac, int LDAc, cmulti **Ar, int LDAr, cmulti **A0, int LDA0, cmulti **A1, int LDA1);
// [A0,A1]=ones(m,n)*a
void libis_icmat_set_all_d(int m, int n, cmulti **A0, int LDA0, cmulti **A1, int LDA1, double a);
void libis_icmat_set_nan(int m, int n, cmulti **A0, int LDA0, cmulti **A1, int LDA1);
// [A0,A1]=[zeros(m,n),zeros(m,n)]
void libis_icmat_set_zeros(int m, int n, cmulti **A0, int LDA0, cmulti **A1, int LDA1);
//[A0,A1]=eye(A0,A1)
void libis_icmat_set_eye(int m, int n, cmulti **A0, cmulti **A1, int LDA);
// [C0,C1]=[A0,A1]*[B0,B1]
void libis_icmat_mmul_icmat_icmat(int l, int m, int n, cmulti **C0, int LDC0, cmulti **C1, int LDC1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **B0, int LDB0, cmulti **B1, int LDB1);
// [C0,C1]=[A0,A1]*[B0,B1]
void libis_icmat_mmul_irmat_icmat(int l, int m, int n, cmulti **C0, int LDC0, cmulti **C1, int LDC1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, cmulti **B0, int LDB0, cmulti **B1, int LDB1);
// [C0,C1]=[A0,A1]*[B0,B1]
void libis_icmat_mmul_icmat_irmat(int l, int m, int n, cmulti **C0, int LDC0, cmulti **C1, int LDC1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, rmulti **B0, int LDB0, rmulti **B1, int LDB1);
// [C0,C1]+=[A0,A1]*[B0,B1]
void libis_icmat_add_mmul_icmat_icmat(int l, int m, int n, cmulti **C0, int LDC0, cmulti **C1, int LDC1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **B0, int LDB0, cmulti **B1, int LDB1);
// [C0,C1]-=[A0,A1]*[B0,B1]
void libis_icmat_sub_mmul_icmat_icmat(int l, int m, int n, cmulti **C0, int LDC0, cmulti **C1, int LDC1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **B0, int LDB0, cmulti **B1, int LDB1);
// [B0,B1]=sum([A0,A1])
void libis_icvec_sum_icmat(int m, int n, cmulti **B0, cmulti **B1, cmulti **A0, cmulti **A1, int LDA);
//[B0,B1]=inv(A0,A1);
void libis_icmat_inv_icmat(int n, cmulti **B0, cmulti **B1, int LDB, cmulti **A0, cmulti **A1, int LDA);
// [B0,B1]=[max(A0),max(A1)]
void libis_icvec_max_icmat(int m, int n, cmulti **B0, cmulti **B1, cmulti **A0, cmulti **A1, int LDA);
// [B0,B1]=[A0,max(A1)]
void libis_icvec_umax_icmat(int m, int n, cmulti **B0, cmulti **B1, cmulti **A0, cmulti **A1, int LDA);
// [B0,B1]=[min(A0),min(A1)]
void libis_icvec_min_icmat(int m, int n, cmulti **B0, cmulti **B1, cmulti **A0, cmulti **A1, int LDA);

#endif
