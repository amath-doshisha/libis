/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef ISYS_IRMAT_H
#define ISYS_IRMAT_H

#include<is_rmulti.h>
#include<is_rvec.h>
#include<is_func.h>


/**
 @file  is_irmat.h
 @brief 多倍長精度実数型rmultiの機械区間演算の行列に関する関数の宣言.
*/

/*
 * setting
 */
// [B0,B1]=A
void libis_irmat_set_dmat(int m, int n, rmulti **B0, rmulti **B1, int LDB, const double *A, int LDA);
// [B0,B1]=[A0,A1]
void libis_irmat_copy_irmat(int m, int n, rmulti **B0, int LDB0, rmulti **B1, int LDB1, rmulti **A0, int LDA0, rmulti **A1, int LDA1);

/*
 * I/O
 */
void libis_irmat_print(int m, int n, rmulti **A0, int LDA0, rmulti **A1, int LDA1, char *name, char format, int digits);

/*
 * casting
 */
void libis_irmat_get_s(int m, int n, char **B, int LDB, rmulti **A0, int LDA0, rmulti **A1, int LDA1, char format, int digits);

/*
 * operations
 */
// [B0,B1]=[A0,A1]'
void libis_irmat_transpose_irmat(int m, int n, rmulti **B0, int LDB0, rmulti **B1, int LDB1, rmulti **A0, int LDA0, rmulti **A1, int LDA1);
// Ac=(A1+A0)/2, Ar=A1-A0
void libis_rmat_mid_irmat(int m, int n, rmulti **mid, int LDmid, rmulti **A0, int LDA0, rmulti **A1, int LDA1);
void libis_rmat_rad_irmat(int m, int n, rmulti **rad, int LDrad, rmulti **A0, int LDA0, rmulti **A1, int LDA1);
void libis_irmat_mr(int m, int n, rmulti **mid, int LDmid, rmulti **rad, int LDrad, rmulti **A0, int LDA0, rmulti **A1, int LDA1);
void libis_irmat_center_radius(int m, int n, rmulti **Ac, int LDAc, rmulti **Ar, int LDAr, rmulti **A0, int LDA0, rmulti **A1, int LDA1);
//  [A0,A1]=[NaN(m,n),NaN(m,n)]
void libis_irmat_set_nan(int m, int n, rmulti **A0, int LDA0, rmulti **A1, int LDA1);
// [A0,A1]=ones(m,n)*a
void libis_irmat_set_all_d(int m, int n, rmulti **A0, int LDA0, rmulti **A1, int LDA1, double a);
// [A0,A1]=[zeros(m,n),zeros(m,n)]
void libis_irmat_set_zeros(int m, int n, rmulti **A0, int LDA0, rmulti **A1, int LDA1);
// A=eye(m,n)
void libis_irmat_set_eye(int m, int n, rmulti **A0, rmulti **A1, int LDA);
// [C0,C1]=[A0,A1]*[B0,B1]
void libis_irmat_mmul_irmat_irmat(int l, int m, int n, rmulti **C0, int LDC0, rmulti **C1, int LDC1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **B0, int LDB0, rmulti **B1, int LDB1);
// [C0,C1]=[C0,C1]+[A0,A1]*[B0,B1]
void libis_irmat_add_mmul_irmat_irmat(int l, int m, int n, rmulti **C0, int LDC0, rmulti **C1, int LDC1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **B0, int LDB0, rmulti **B1, int LDB1);
// [C0,C1]=[C0,C1]-[A0,A1]*[B0,B1]
void libis_irmat_sub_mmul_irmat_irmat(int l, int m, int n, rmulti **C0, int LDC0, rmulti **C1, int LDC1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **B0, int LDB0, rmulti **B1, int LDB1);
// [B0,B1]=inv(A0,A1)
void libis_irmat_inv_irmat(int n, rmulti **B0, rmulti **B1, int LDB, rmulti **A0, rmulti **A1, int LDA);
// [B0,B1]=sum(A0,A1)
void libis_irvec_sum_irmat(int m, int n, rmulti **B0, rmulti **B1, rmulti **A0, rmulti **A1, int LDA);
void libis_irvec_max_irmat(int m, int n, rmulti **B0, rmulti **B1, rmulti **A0, rmulti **A1, int LDA);
// [B0,B1]=[A0,max(A1)]
void libis_irvec_umax_irmat(int m, int n, rmulti **B0, rmulti **B1, rmulti **A0, rmulti **A1, int LDA);
void libis_irvec_min_irmat(int m, int n, rmulti **B0, rmulti **B1, rmulti **A0, rmulti **A1, int LDA);
// [A0,A1]=F([x0,x1])
void libis_irmat_func_list2(int m, int n, rmulti **A0, rmulti **A1, int LDA, func_t *f, int l, rmulti **x0, rmulti **x1);

#endif

