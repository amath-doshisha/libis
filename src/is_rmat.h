/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_RMAT_H
#define IS_RMAT_H

#include<is_rmulti.h>
#include<is_func.h>

/**
 @file  is_rmat.h
 @brief 多倍長精度実数型rmultiの行列に関する関数の宣言
 */


/*
 * constructions and destruction
 */
rmulti **libis_rmat_allocate(int LDA, int n);
rmulti **libis_rmat_allocate_prec(int LDA, int n, int prec);
rmulti **libis_rmat_allocate_clone(int LDB, int n, rmulti **B);
rmulti **libis_rmat_free(int LDA, int n, rmulti **A);
void libis_rmat_round(int m, int n, rmulti **A, int LDA, int prec);
void libis_rmat_clone(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA);   // B=A
void libis_rmat_clone_t(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA); // B=A'
void libis_rmat_clone_col_index(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, const int *I);
void libis_rmat_swap(int m, int n, rmulti **A, int LDA, rmulti **B, int LDB);   // A<->B


/*
 * casting
 */
void libis_rmat_get_s(int m, int n, char **B, int LDB, rmulti **A, int LDA, char format, int digits);

/*
 * member variables
 */
void libis_rmat_get_prec(int m, int n, int *P, int LDP, rmulti **A, int LDA);
int libis_rmat_get_prec_max(int m, int n, rmulti **A, int LDA);
void libis_rmat_get_exp(int m, int n, int *P, int LDP, rmulti **A, int LDA);
int libis_rmat_get_exp_max(int m, int n, rmulti **A, int LDA);
int libis_rmat_is_number(int m, int n, rmulti **A, int LDA);
int libis_rmat_has_nan(int m, int n, rmulti **A, int LDA);

/*
 * I/O
 */
void libis_rmat_print(int m, int n, rmulti **A, int LDA, char *name, char format, int digits);
void libis_rmat_save(int m, int n, rmulti **A, int LDA, int digits, char* fmt, ...);
void libis_rmat_load(int m, int n, rmulti **A, int LDA, char* fmt, ...);
void libis_rmat_bin_save(int m, int n, rmulti **A, int LDA, char* fmt, ...);
rmulti **libis_rmat_bin_load(int *m, int *n, char* fmt, ...);

/*
 * setting
 */
void libis_rmat_set_nan(int m, int n, rmulti **A, int LDA);
void libis_rmat_set_s(int m, int n, rmulti **B, int LDB, char **A, int LDA);
void libis_rmat_set_d(int m, int n, rmulti **B, int LDB, const double *A, int LDA);
void libis_rmat_set_z(int m, int n, rmulti **B, int LDB, const dcomplex *A, int LDA);
void libis_rmat_set_all_d(int m, int n, rmulti **A, int LDA, double a);
void libis_rmat_set_zeros(int m, int n, rmulti **A, int LDA);
void libis_rmat_set_ones(int m, int n, rmulti **A, int LDA);
void libis_rmat_set_eye(int m, int n, rmulti **A, int LDA);
void libis_rmat_set_rand(int m, int n, rmulti **A, int LDA, double a, double b);
void libis_rmat_set_diag_r(int m, int n, rmulti **A, int LDA, rmulti *a, int offset);
void libis_rmat_set_diag_d(int m, int n, rmulti **A, int LDA, double a, int offset);

/*
 * casting
 */
void libis_rmat_get_d(int m, int n, double *B, int LDB, rmulti **A, int LDA);
void libis_rmat_get_z(int m, int n, dcomplex *B, int LDB, rmulti **A, int LDA);


/*
 * rearange elements
 */
void libis_rmat_swap_columns(int m, int n, rmulti **A, int LDA, int k, int l);
void libis_rmat_swap_index(int m, int n, rmulti **A, int LDA, const int *I);
void libis_rmat_swap_rows(int m, int n, rmulti **A, int LDA, int k, int l);

/*
 * oparations
 */
void libis_rmat_copy_rmat         (int m, int n, rmulti **B, int LDB, rmulti **A, int LDA);                             // B=A
void libis_rmat_transpose_rmat    (int m, int n, rmulti **B, int LDB, rmulti **A, int LDA);                             // B=A'
void libis_rmat_copy_col_index    (int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, const int *I);               // B(:,j)=A(:,I(j))
void libis_rmat_copy_index        (int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, int *I, int *J);             // B=A(I,J)
void libis_rmat_index_copy        (int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, int *I, int *J);             // B(I,J)=A
void libis_rmat_neg_rmat          (int m, int n, rmulti **B, int LDB, rmulti **A, int LDA);                             // B=-A
void libis_rmat_abs_rmat          (int m, int n, rmulti **B, int LDB, rmulti **A, int LDA);                             // B=abs(A)
void libis_rmat_add_rmat_rmat     (int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB);        // C=A+B
void libis_rmat_add_rmat_rscalar  (int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti  *b);                 // C=A+b
void libis_rmat_sub_rmat_rmat     (int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB);        // C=A-B
void libis_rmat_sub_rscalar_rmat  (int m, int n, rmulti **C, int LDC, rmulti  *a,          rmulti **B, int LDB);        // C=a-B
void libis_rmat_sub_rmat_rscalar  (int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti *b);                  // C=A-b
void libis_rmat_mul_rmat_rmat     (int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB);        // C=A.*B
void libis_rmat_mul_rmat_rscalar  (int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti *b);                  // C=A*b
void libis_rmat_mul_rmat_dscalar  (int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, double  b);                  // C=A*b
void libis_rmat_div_rmat_rmat     (int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB);        // C=A./B
void libis_rmat_div_rscalar_rmat  (int m, int n, rmulti **C, int LDC, rmulti  *a,          rmulti **B, int LDB);        // C=a./B
void libis_rmat_div_rmat_rscalar  (int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti *b);                  // C=A./b
void libis_rmat_div_rmat_dscalar  (int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, double  b);                  // C=A./b
void libis_rmat_mmul_rmat_rmat    (int l, int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB); // C=A*B
void libis_rmat_add_mmul_rmat_rmat(int l, int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB); // C+=A*B
void libis_rmat_sub_mmul_rmat_rmat(int l, int m, int n, rmulti **C, int LDC, rmulti **A, int LDA, rmulti **B, int LDB); // C-=A*B
void libis_rmat_rank1op(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti *a, rmulti **x, rmulti **y); // B=A+a*x*y'
void libis_rmat_diag_copy_rvec(int m, int n, rmulti **A, int LDA, rmulti **a);                                // A=diag(a)
void libis_rmat_diag_copy_r(int m, int n, rmulti **A, int LDA, rmulti *a);                                    // A=diag(a)
void libis_rmat_diag_copy_d(int m, int n, rmulti **A, int LDA, double a);                                     // A=diag(a)
void libis_rmat_diag_add_rvec(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti **a);            // B=A+diag(a)
void libis_rmat_diag_add_r(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti *a);                // B=A+diag(a)
void libis_rmat_diag_sub_rvec(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti **a);            // B=A-diag(a)
void libis_rmat_diag_sub_r(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, rmulti *a);                // B=A-diag(a)
void libis_rvec_sum_rmat(int m, int n, rmulti **B, rmulti **A, int LDA);                                      // B=sum(A)
void libis_rvec_max_rmat(int m, int n, rmulti **B, rmulti **A, int LDA);                                      // B=max(A)
void libis_rvec_min_rmat(int m, int n, rmulti **B, rmulti **A, int LDA);                                      // B=min(A)
void libis_rmat_max_abs(rmulti *value, int m, int n, rmulti **A, int LDA);                                    // value=max(abs(x))
void libis_rmat_min_abs(rmulti *value, int m, int n, rmulti **A, int LDA);                                    // value=min(abs(x))
void libis_rmat_cols_max_abs_sub(rmulti **x, int m, int n, rmulti **A, int LDA, rmulti **B, int LDB); // x(j)=max(abs(A(:,j)-B(:,j)))
void libis_rmat_cols_max_abs_sub_rvec(rmulti **y, int m, int n, rmulti **A, int LDA, rmulti **x); // y(j)=max(abs(A(:,j)-x))
void libis_rmat_inv_rmat(int n, rmulti **B, int LDB, rmulti **A, int LDA);                             // B=inv(A)
void libis_rmat_mpow_rmat_iscalar(int n, rmulti **B, int LDB, rmulti **A, int LDA, int p);                    // B=A^p
void libis_rmat_cols_normalize(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA);
void libis_rmat_cols_normalize_sgn(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA);

/*
 * compare
 */
int libis_rmat_cmp(int m, int n, rmulti **A, int LDA, int k, int l, rmulti **B, int LDB);

/*
 * mapping
 */
void libis_rmat_func_list2(int m, int n, rmulti **A, int LDA, func_t *f, int l, rmulti **x); // A=F(x)

#endif
