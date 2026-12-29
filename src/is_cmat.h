/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_CMAT_H
#define IS_CMAT_H

#include<is_cmulti.h>
#include<is_func.h>

/**
 @file  is_cmat.h
 @brief 多倍長精度複素数型 cmultiの行列に関する関数の宣言
 */

/*
 * constructions and destruction
 */
cmulti **libis_cmat_allocate(int LDA, int n);
cmulti **libis_cmat_allocate_prec(int LDA, int n, int prec);
cmulti **libis_cmat_allocate_clone(int LDB, int n, cmulti **B);
cmulti **libis_cmat_allocate_clone_rmat(int LDB, int n, rmulti **B);
cmulti **libis_cmat_free(int LDA, int n, cmulti **A);
void libis_cmat_round(int m, int n, cmulti **A, int LDA, int prec);
void libis_cmat_clone(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA);
void libis_cmat_clone_rmat(int m, int n, cmulti **B, int LDB, rmulti **A, int LDA);
void libis_cmat_clone_t(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA);
void libis_cmat_swap(int m, int n, cmulti **A, int LDA, cmulti **B, int LDB);

/*
 * casting
 */
void libis_cmat_get_s(int m, int n, char **B, int LDB, cmulti **A, int LDA, char format, int digits);

/*
 * member variables
 */
void libis_cmat_get_prec(int m, int n, int *P, int LDP, cmulti **A, int LDA);
int libis_cmat_get_prec_max(int m, int n, cmulti **A, int LDA);
void libis_cmat_get_exp(int m, int n, int *P, int LDP, cmulti **A, int LDA);
int libis_cmat_get_exp_max(int m, int n, cmulti **A, int LDA);
int libis_cmat_is_number(int m, int n, cmulti **A, int LDA);
int libis_cmat_has_nan(int m, int n, cmulti **A, int LDA);
int libis_cmat_is_real(int m, int n, cmulti **A, int LDA);

/*
 * I/O
 */
void libis_cmat_print(int m, int n, cmulti **A, int LDA, char *name, char format, int digits);
void libis_cmat_load(int m, int n, cmulti **A, int LDA, char* fmt, ...);
void libis_cmat_save(int m, int n, cmulti **A, int LDA, int digits, char* fmt, ...);
void libis_cmat_bin_save(int m, int n, cmulti **A, int LDA, char* fmt, ...);
cmulti **libis_cmat_bin_load(int *m, int *n, char* fmt, ...);

/*
 * setting
 */
void libis_cmat_set_nan(int m, int n, cmulti **A, int LDA);
void libis_cmat_set_z(int m, int n, cmulti **B, int LDB, const dcomplex *A, int LDA);
void libis_cmat_set_d(int m, int n, cmulti **B, int LDB, const double *A, int LDA);
void libis_cmat_set_dd(int m, int n, cmulti **B, int LDB, const double *Ar, int LDAr, const double *Ai, int LDAi);
void libis_cmat_set_all_z(int m, int n, cmulti **A, int LDA, dcomplex a);
void libis_cmat_set_all_dd(int m, int n, cmulti **A, int LDA, double a_r, double a_i);
void libis_cmat_set_all_d(int m, int n, cmulti **A, int LDA, double a);
void libis_cmat_set_zeros(int m, int n, cmulti **A, int LDA);
void libis_cmat_set_ones(int m, int n, cmulti **A, int LDA);
void libis_cmat_set_eye(int m, int n, cmulti **A, int LDA);
void libis_cmat_set_rand(int m, int n, cmulti **A, int LDA, double a, double b);
void libis_cmat_set_diag_c(int m, int n, cmulti **A, int LDA, cmulti *a, int offset);
void libis_cmat_set_diag_d(int m, int n, cmulti **A, int LDA, double a, int offset);

/*
 * casting
 */
void libis_cmat_get_z(int m, int n, dcomplex *B, int LDB, cmulti **A, int LDA);
void libis_cmat_get_d(int m, int n, double *B, int LDB, cmulti **A, int LDA);

/*
 * rearange elements
 */
void libis_cmat_swap_columns(int m, int n, cmulti **A, int LDA, int k, int l);
void libis_cmat_swap_index(int m, int n, cmulti **A, int LDA, const int *I);
void libis_cmat_swap_rows(int m, int n, cmulti **A, int LDA, int k, int l);
void libis_cmat_cols_rotate_right(int m, int n, cmulti **A, int LDA); // rotate columns
void libis_cmat_cols_rotate_left(int m, int n, cmulti **A, int LDA);  // rotate columns

/*
 * oparations
 */
void libis_cmat_copy_cmat      (int m, int n, cmulti **B, int LDB, cmulti **A, int LDA);                 // B=A
void libis_cmat_copy_rmat      (int m, int n, cmulti **B, int LDB, rmulti **A, int LDA);                 // B=A
void libis_cmat_copy_col_index (int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, const int *I);   // B=A(I)
void libis_cmat_copy_index     (int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, int *I, int *J); // B=A(I,J)
void libis_cmat_index_copy     (int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, int *I, int *J); // B(I,J)=A
void libis_cmat_index_copy_rmat(int m, int n, cmulti **B, int LDB, rmulti **A, int LDA, int *I, int *J); // B(I,J)=A
void libis_cmat_transpose_cmat (int m, int n, cmulti **B, int LDB, cmulti **A, int LDA);                     // B=A^T
void libis_cmat_transpose_rmat (int m, int n, cmulti **B, int LDB, rmulti **A, int LDA);                     // B=A'
void libis_cmat_ctranspose_cmat(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA);                     // B=A'
void libis_rmat_real_cmat      (int m, int n, rmulti **B, int LDB, cmulti **A, int LDA);                     // B=real(A)
void libis_rmat_real_cmat_clone(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA);                     // B=real(A)
void libis_rmat_imag_cmat      (int m, int n, rmulti **B, int LDB, cmulti **A, int LDA);                     // B=imag(A)
void libis_rmat_imag_cmat_clone(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA);                     // B=imag(A)
void libis_cmat_conj_cmat      (int m, int n, cmulti **B, int LDB, cmulti **A, int LDA);                     // B=conj(A)
void libis_cmat_neg_cmat       (int m, int n, cmulti **B, int LDB, cmulti **A, int LDA);                     // B=-A
void libis_rmat_abs2_cmat      (int m, int n, rmulti **B, int LDB, cmulti **A, int LDA);                     // B=abs(A).^2
void libis_cmat_add_cmat_cmat   (int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB);  // C=A+B
void libis_cmat_add_cmat_rmat   (int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, rmulti **B, int LDB);  // C=A+B
void libis_cmat_add_cmat_cscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti  *b);           // C=A+b
void libis_cmat_sub_cmat_cmat   (int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB);  // C=A-B
void libis_cmat_sub_rmat_cmat   (int m, int n, cmulti **C, int LDC, rmulti **A, int LDA, cmulti **B, int LDB);  // C=A-B
void libis_cmat_sub_cmat_rmat   (int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, rmulti **B, int LDB);  // C=A-B
void libis_cmat_sub_cscalar_cmat(int m, int n, cmulti **C, int LDC, cmulti  *a,          cmulti **B, int LDB);  // C=a-B
void libis_cmat_sub_cmat_cscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti  *b);           // C=A-b
void libis_cmat_mul_cmat_cmat   (int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB);  // C=A.*B
void libis_cmat_mul_cmat_cscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti  *b);           // C=A*b
void libis_cmat_mul_cmat_rscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, rmulti  *b);           // C=A*b
void libis_cmat_mul_cmat_zscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, dcomplex b);           // C=A*b
void libis_cmat_mul_cmat_dscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, double   b);           // C=A*b
void libis_cmat_div_cmat_cmat   (int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB);  // C=A./*B
void libis_cmat_div_cscalar_cmat(int m, int n, cmulti **C, int LDC, cmulti  *a,          cmulti **B, int LDB);  // C=a./*B
void libis_cmat_div_cmat_cscalar(int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti  *b);           // C=A./*b
void libis_cmat_mmul_cmat_cmat    (int l, int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB); // C=A*B
void libis_cmat_mmul_rmat_cmat    (int l, int m, int n, cmulti **C, int LDC, rmulti **A, int LDA, cmulti **B, int LDB); // C=A*B
void libis_cmat_mmul_cmat_rmat    (int l, int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, rmulti **B, int LDB); // C=A*B
void libis_cmat_add_mmul_cmat_cmat(int l, int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB); // C+=A*B
void libis_cmat_sub_mmul_cmat_cmat(int l, int m, int n, cmulti **C, int LDC, cmulti **A, int LDA, cmulti **B, int LDB); // C-=A*B
void libis_cmat_rank1op(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti *a, cmulti **x, cmulti **y); // B=A+a*x*y'
void libis_cmat_diag_copy_cvec(int m, int n, cmulti **A, int LDA, cmulti **a);                       // A=diag(a)
void libis_cmat_diag_copy_rvec(int m, int n, cmulti **A, int LDA, rmulti **a);                       // A=diag(a)
void libis_cmat_diag_copy_c(int m, int n, cmulti **A, int LDA, cmulti *a);                           // A=diag(a)
void libis_cmat_diag_copy_r(int m, int n, cmulti **A, int LDA, rmulti *a);                           // A=diag(a)
void libis_cmat_diag_add_cvec(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti **a);   // B=A+diag(a).
void libis_cmat_diag_add_rvec(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, rmulti **a);   // B=A+diag(a).
void libis_cmat_diag_add_c(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti *a);       // B=A+diag(a).
void libis_cmat_diag_add_r(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, rmulti *a);       // B=A+diag(a).
void libis_cmat_diag_sub_cvec(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti **a);   // B=A-diag(a).
void libis_cmat_diag_sub_rvec(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, rmulti **a);   // B=A-diag(a).
void libis_cmat_diag_sub_c(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, cmulti *a);       // B=A-diag(a).
void libis_cmat_diag_sub_r(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, rmulti *a);       // B=A-diag(a).
void libis_cmat_inv_cmat(int n, cmulti **B, int LDB, cmulti **A, int LDA);                             // B=inv(A)
void libis_cmat_mpow_cmat_iscalar(int n, cmulti **B, int LDB, cmulti **A, int LDA, int p);                    // B=A^p
void libis_rmat_abs_cmat(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA);                      // B=abs(A)
void libis_rmat_arg_cmat(int m, int n, rmulti **B, int LDB, cmulti **A, int LDA);                      // B=arg(A)
void libis_cvec_sum_cmat(int m, int n, cmulti **B, cmulti **A, int LDA);                          // B=sum(A)
void libis_cvec_max_cmat(int m, int n, cmulti **B, cmulti **A, int LDA);                          // B=max(A)
void libis_cvec_min_cmat(int m, int n, cmulti **B, cmulti **A, int LDA);                          // B=min(A)
void libis_cmat_max_abs(rmulti *value, int m, int n, cmulti **A, int LDA);
void libis_cmat_max_absc(rmulti *value, int m, int n, cmulti **A, int LDA);                       // value=max(abs(x))
void libis_cmat_min_abs(rmulti *value, int m, int n, cmulti **A, int LDA);                        // value=min(abs(x))
void libis_cmat_cols_normalize(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA);
void libis_cmat_cols_normalize_sgn(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA);
void libis_cmat_cols_max_abs_sub(rmulti **x, int m, int n, cmulti **A, int LDA, cmulti **B, int LDB); // x(j)=max(abs(A(:,j)-B(:,j))) for j=1,2,..,n
void libis_cmat_cols_max_abs_sub_cvec(rmulti **y, int m, int n, cmulti **A, int LDA, cmulti **x);     // y(j)=max(abs(A(:,j)-x)) for j=1,2,..,n

/*
 * compare
 */
int libis_cmat_cmp(int m, int n, cmulti **A, int LDA, int k, int l, cmulti **B, int LDB);

/*
 * mapping
 */
void libis_cmat_func_list2(int m, int n, cmulti **A, int LDA, func_t *f, int l, cmulti **x);

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

void libis_rvec_cols_angle_deg_cmat(rmulti **angle, int m, int n, cmulti **A, int LDA);

#endif
