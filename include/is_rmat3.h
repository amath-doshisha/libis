/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_RMAT3_H
#define IS_RMAT3_H

#include<is_rmulti.h>
#include<is_func.h>

/**
 @file  is_rmat.h
 @brief 多倍長精度実数型rmultiの行列に関する関数の宣言
 */

/*
 * constructions and destruction
 */
rmulti **rmat3_allocate(int LDA1, int LDA2, int l);
rmulti **rmat3_allocate_prec(int LDA1, int LDA2, int l, int prec);
rmulti **rmat3_allocate_clone(int LDB1, int LDB2, int l, rmulti **B);
rmulti **rmat3_allocate_clone_index(int LDA1, int LDA2, int l, rmulti **B, int LDB1, int LDB2, int *I, int *J, int *K);
rmulti **rmat3_free(int LDA1, int LDA2, int l, rmulti **A);
void rmat3_round(int m, int n, int l, rmulti **A, int LDA1, int LDA2, int prec);
void rmat3_clone(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2);
void rmat3_clone_index(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2, int *I, int *J, int *K);
void rmat3_swap(int m, int n, int l, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);

/*
 * member variables
 */
void rmat3_get_prec(int m, int n, int l, int *P, int LDP1, int LDP2, rmulti **A, int LDA1, int LDA2);
int rmat3_get_prec_max(int m, int n, int l, rmulti **A, int LDA1, int LDA2);
void rmat3_get_exp(int m, int n, int l, int *P, int LDP1, int LDP2, rmulti **A, int LDA1, int LDA2);
void rmat3_get_sgn(int m, int n, int l, int *P, int LDP1, int LDP2, rmulti **A, int LDA1, int LDA2);

/*
 * I/O
 */
void rmat3_print(int m, int n, int l, rmulti **A, int LDA1, int LDA2, const char *name, const char *f, int digits);

/*
 * setting
 */
// B=rmulti(A)
void rmat3_set_d(int m, int n, int l, rmulti **B, int LDB1, int LDB2, double *A, int LDA1, int LDA2);
void rmat3_set_s(int m, int n, int l, rmulti **B, int LDB1, int LDB2, char **A, int LDA1, int LDA2);
// A=a*ones(m,n,l)
void rmat3_set_all_d(int m, int n, int l, rmulti **A, int LDA1, int LDA2, double a);
// A=zeros(m,n,l)
void rmat3_set_zeros(int m, int n, int l, rmulti **A, int LDA1, int LDA2);
// A=ones(m,n,l)
void rmat3_set_ones(int m, int n, int l, rmulti **A, int LDA1, int LDA2);
// A=nan(m,n,l)
void rmat3_set_nan(int m, int n, int l, rmulti **A, int LDA1, int LDA2);
// A=inf(m,n,l)
void rmat3_set_inf(int m, int n, int l, rmulti **A, int LDA1, int LDA2);
// A=a*rnad(m,n,l)+b
void rmat3_set_rand(int m, int n, int l, rmulti **A, int LDA1, int LDA2, double a, double b);

/*
 * casting
 */
// B=double(A)
void rmat3_get_d(int m, int n, int l, double *B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2);

/*
 * rearange elements
 */

/*
 * oparations
 */
// B=A
void rmat3_copy(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2);
// B=A(I,J,K)
void rmat3_copy_index(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2, int *I, int *J, int *K);
// B(I,J,K)=A
void rmat3_index_copy(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2, int *I, int *J, int *K);
// B=-A
void rmat3_neg(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2);
// C=A+B
void rmat3_add(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);
// C=A+b
void rmat3_add_r(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b);
// C=A-B
void rmat3_sub(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);
// C=a-B
void rmat3_sub_r1(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti *a, rmulti **B, int LDB1, int LDB2);
// C=A-b
void rmat3_sub_r2(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b);
// C=A-b
void rmat3_sub_d2(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, double b);
// C=A.*B
void rmat3_mul(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);
// C=A.*b
void rmat3_mul_r(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b);
// C=floor(A)
void rmat3_floor(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2);
// C=abs(A)
void rmat3_abs(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2);
// C=log10(A)
void rmat3_log10(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2);
//C=sqrt(A)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rmat3_sqrt(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2);
#endif
// C=sum(A)
void rmat3_sum(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2);
// B=max(A)
void rmat3_max(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2);
// C=max(A,B)
void rmat3_max2(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);
// B=min(A)
void rmat3_min(int m, int n, int l, rmulti **B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2);
// C=A./B
void rmat3_div(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);
// C=a./B
void rmat3_div_r1(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti *a, rmulti **B, int LDB1, int LDB2);
// C=A./b
void rmat3_div_r2(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b);
// C=A.^B
void rmat3_pow(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);
// C=a.^B
void rmat3_pow_r1(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti *a, rmulti **B, int LDB1, int LDB2);
// C=A.^b
void rmat3_pow_r2(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b);
// C=10^(floor(log10(abs(A))-b))
void rmat3_exp10_floor_log10_abs_sub(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, double b);
// C=2^(floor(log2(abs(A))-b))
void rmat3_exp2_floor_log2_abs_sub(int m, int n, int l, rmulti **C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, double b);

/*
 * compare
 */
// B=isnan(A)
void isnan_rmat3(int m, int n, int l, int *B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2);
// B=isinf(A)
void isinf_rmat3(int m, int n, int l, int *B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2);
// B=isnumber(A)
void isnumber_rmat3(int m, int n, int l, int *B, int LDB1, int LDB2, rmulti **A, int LDA1, int LDA2);
// C=(A==B)
void eq_rmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);
// C=(A==b)
void eq_rmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b);
// C=(A!=B)
void ne_rmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);
// C=(A!=b)
void ne_rmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b);
// C=(A>=B)
void ge_rmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);
// C=(A>=b)
void ge_rmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b);
// C=(A>B)
void gt_rmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);
// C=(A>b)
void gt_rmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b);
// C=(A<=B)
void le_rmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);
// C=(A<=b)
void le_rmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b);
// C=(A<B)
void lt_rmat3_rmat3(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti **B, int LDB1, int LDB2);
// C=(A<b)
void lt_rmat3_rscalar(int m, int n, int l, int *C, int LDC1, int LDC2, rmulti **A, int LDA1, int LDA2, rmulti *b);

/*
 * mapping
 */

#endif
