/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_IMAT_H
#define IS_IMAT_H

/*
 * allocation
 */
int* libis_imat_allocate(int m, int n);
int* libis_imat_free(int *A);

/*
 * initialization
 */
// A=zeros(m,n)
void libis_imat_set_zeros(int m, int n, int *A, int LDA);
// A=ones(m,n)
void libis_imat_set_ones(int m, int n, int *A, int LDA);
// A=ones(m,n)*a
void libis_imat_set_all_i(int m, int n, int *A, int LDA, int a);
// A=eye(m,n); % identiy matrix
void libis_imat_set_eye(int m, int n, int *A, int LDA);
// A=rand(m,n)*a+b
void libis_imat_set_rand(int m, int n, int *A, int LDA, int a, int b);

/*
 * casting
 */
// y=char(x)
void libis_imat_get_s(int m, int n, char **B, int LDB, int *A, int LDA);

/*
 * operators
 */
// B+=A
void libis_imat_add(int m, int n, int *B, int LDB, int *A, int LDA);
// B-=A
void libis_imat_sub(int m, int n, int *B, int LDB, int *A, int LDA);
// B+=a
void libis_imat_add_scalar(int m, int n, int *B, int LDB, int a);
// B*=a
void libis_imat_scale(int m, int n, int *B, int LDB, int a);


/*
 * convert its elements
 */
// A(:,k) <-> A(:,l)
void libis_imat_swap_columns(int m, int n, int *A, int LDA, int k, int l);
// A(k,:) <-> A(l,:)
void libis_imat_swap_rows(int m, int n, int *A, int LDA, int k, int l);


/*
 * convert itself to itself
 */
// B=A
void libis_imat_copy(int m, int n, int *B, int LDB, int *A, int LDA);
// B(:,j)=A(:,I(j)) for 0<=j<n
void libis_imat_copy_col_index(int m, int n, int *B, int LDB, int *A, int LDA, int *I);
// A(:,j) <-> A(:,I[j]) for 0<=j<n
void libis_imat_swap_index(int m, int n, int *A, int LDA, int *I);

/*
 * get informations
 */
int libis_imat_row_count_if(int m, int n, int *A, int LDA, int i, int value);
int libis_imat_column_count_if(int m, int n, int *A, int LDA, int j, int value);

/*
 * output and input
 */
void libis_imat_print(int m, int n, int *A, int LDA, char *name);
void libis_imat_save(int m, int n, int *A, int LDA, char* fmt, ...);
int* libis_imat_load_allocate(int *pm, int *pn, char* fmt, ...);


#endif
