/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_DMAT_H
#define IS_DMAT_H

/*
 * allocation
 */
double* libis_dmat_allocate(int m, int n);
double* libis_dmat_free(double *A);


/*
 * initialization
 */
// A=zeros(m,n)
void libis_dmat_set_zeros(int m, int n, double *A, int LDA);
// A=ones(m,n)
void libis_dmat_set_ones(int m, int n, double *A, int LDA);
// A=ones(m,n)*a
void libis_dmat_set_all_d(int m, int n, double *A, int LDA, double a);
// A=eye(m,n); % identiy matrix
void libis_dmat_set_eye(int m, int n, double *A, int LDA);
// A=rand(m,n)*a+b
void libis_dmat_set_rand(int m, int n, double *A, int LDA, double a, double b);


/*
 * casting
 */
// y=char(x)
void libis_dmat_get_s(int m, int n, char **B, int LDB, double *A, int LDA, char format, int digits);

/*
 * y=f(x)
 */

/*
 * z=f(x,y)
 */
// y=A*x
void libis_dvec_mul_dmat_dvec(int m, int n, double *y, double *A, int LDA, double *x);
// y=A'*x
void libis_dvec_mul_dmat_t_dvec(int m, int n, double *y, double *A, int LDA, double *x);

/*
 * y=y+f(x)
 */

/*
 * z=z+f(x,y)
 */
// y=y+A*x
void libis_dvec_add_mul_dmat_dvec(int m, int n, double *y, double *A, int LDA, double *x);
// y=y+A'*x
void libis_dvec_add_mul_dmat_t_dvec(int m, int n, double *y, double *A, int LDA, double *x);
// y=y-A*x
void libis_dvec_sub_mul_dmat_dvec(int m, int n, double *y, double *A, int LDA, double *x);
// y=y-A'*x
void libis_dvec_sub_mul_dmat_t_dvec(int m, int n, double *y, double *A, int LDA, double *x);

/*
 * convert its elements
 */
// A(:,k) <-> A(:,l)
void libis_dmat_swap_columns(int m, int n, double *A, int LDA, int k, int l);
// A(k,:) <-> A(l,:)
void libis_dmat_swap_rows(int m, int n, double *A, int LDA, int k, int l);

/*
 * convert itself to itself
 */
// B=A
void libis_dmat_copy(int m, int n, double *B, int LDB, double *A, int LDA);
// B=A'
void libis_dmat_copy_t(int m, int n, double *B, int LDB, double *A, int LDA);
// B(:,j)=A(:,I(j)) for 0<=j<n
void libis_dmat_copy_col_index(int m, int n, double *B, int LDB, double *A, int LDA, int *I);
// A(:,j) <-> A(:,I[j]) for 0<=j<n
void libis_dmat_swap_index(int m, int n, double *A, int LDA, int *I);
// A(k,k+offset)=a for k=0,1,..
void libis_dmat_set_diag_d(int m, int n, double *A, int LDA, double a, int offset);
// A(k,k)+=a for k=0,1,..,n-1
void libis_dmat_diag_add_scalar(int n, double *A, int LDA, double a);
// A(k,k)-=a for k=0,1,..,n-1
void libis_dmat_diag_sub_scalar(int n, double *A, int LDA, double a);
// B=B+A
void libis_dmat_add(int m, int n, double *B, int LDB, double *A, int LDA);
// B=B-A
void libis_dmat_sub(int m, int n, double *B, int LDB, double *A, int LDA);
// C=A*B
void libis_dmat_mmul_dmat_dmat(int l, int m, int n, double *C, int LDC, double *A, int LDA, double *B, int LDB);
// C=C+A*B
void libis_dmat_add_mmul_dmat_dmat(int l, int m, int n, double *C, int LDC, double *A, int LDA, double *B, int LDB);
// C=C-A*B
void libis_dmat_sub_mmul_dmat_dmat(int l, int m, int n, double *C, int LDC, double *A, int LDA, double *B, int LDB);
// A=A+a*x*y'
void libis_dmat_rank1op(int m, int n, double *A, int LDA, double a, double *x, double *y);
// normalize all columns
void libis_dmat_cols_normalize(int m, int n, double *A, int LDA);
void libis_dmat_cols_normalize_sgn(int m, int n, double *A, int LDA);


/*
 * convert two matrices to vector
 */
// x(j)=max(abs(A(:,j)-B(:,j))) for j=1,2,..,n
void libis_dmat_cols_max_abs_sub(double *x, int m, int n, double *A, int LDA, double *B, int LDB);

/*
 * convert itself with vector to another vector
 */
// y(j)=max(abs(A(:,j)-x)) for j=1,2,..,n
void libis_dmat_cols_max_abs_sub_dvec(double *y, int m, int n, double *A, int LDA, double *x);

/*
 * output and input
 */
void libis_dmat_print(int m, int n, double *A, int LDA, char *name, char format, int digits);
void libis_dmat_save(int m, int n, double *A, int LDA, char* fmt, ...);
void libis_dmat_bin_save(int m, int n, double *A, int LDA, char* fmt, ...);
double *libis_dmat_bin_load(int *m, int *n, char* fmt, ...);

#endif
