/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_IVEC_H
#define IS_IVEC_H

/*
 * allocation
 */
int* libis_ivec_allocate(int n);
int* libis_ivec_allocate_clone(int n, int *y);
int* libis_ivec_free(int *x);

/*
 * initialization
 */
// X=zeros(n,1)
void libis_ivec_set_zeros(int n, int *X);
// X=ones(n,1)
void libis_ivec_set_ones(int n, int *X);
// X=ones(n,1)*a
void libis_ivec_set_all(int n, int *X, int a);
// X[0]=0; X[1]=1; X[2]=2; ...; X[n-1]=n-1
void libis_ivec_set_grid(int n, int *X);
// x=rand(n,1) under [a0,a1]
void libis_ivec_set_rand(int n, int *x, int a0, int a1);
// y=x
void libis_ivec_set_svec(int n, int *y, char **x);

/*
 * casting
 */
// y=char(x)
void libis_ivec_get_svec(int n, char **y, int *x);

/*
 * convert itself to another vector
 */
// Y=X
void libis_ivec_copy(int n, int *Y, int *X);
// Y[i]=X[I[i]], 0<=i<n
void libis_ivec_copy_index(int n, int *Y, int *X, int *I);

/*
 * convert two vectors to themselves
 */
// x <=> y
void libis_ivec_swap(int n, int *x, int *y);


/*
 * convert itself
 */
// y+=x
void libis_ivec_add(int n, int *y, int *x);
void libis_ivec_add_scalar(int n, int *y, int x);
// y-=x
void libis_ivec_sub(int n, int *y, int *x);
// x*=a
void libis_ivec_scale(int n, int *x, int a);

/*
 * convert its elements
 */
// X[0]=X[n-1]; X[1]=X[n-2]; X[2]=X[n-3]; ...
void libis_ivec_reverse(int n, int *x);
// X[I[i]] => X[i]
// X[i] <=> X[j]
void libis_ivec_swap_at(int *X, int i, int j);
// x[i] <=> x[I[i]]
void libis_ivec_swap_index(int n, int *x, int *I);
// sort X as X[0] <= X[1] <= X[2] <= ... <= X[n-1]
// if I==NULL, then I is not ussed.
// if I!=NULL, then I is stored with sorted indexes
void libis_ivec_sort(int n, int *X, int *I);
// Don't call this function directly!
void libis_ivec_quick_sort(int n, int *X, int *I, int left, int right);
// store the list of indexes, x is not destroyed
void libis_ivec_sort_index(int *I, int n, int *X);


/*
 * convert to itself to scalar
 */
// max(X)
int libis_ivec_max(int n, int *X);
// max(X)
int libis_ivec_min(int n, int *X);
// sum(x)
int libis_ivec_sum(int n, int *x);
// sum(x)
double libis_daverage_ivec(int n, int *x);

/*
 * convert to boolean
 */
// X==Y
int libis_ivec_eq(int n, int *X, int *Y);
// X!=Y
int libis_ivec_ne(int n, int *X, int *Y);
// X<=>Y
int libis_ivec_cmp(int n, int *X, int m, int *Y);
// x[i]>y for all i
int libis_ivec_all_gt(int n, int *x, int y);
// x[i]>=y for all i
int libis_ivec_all_ge(int n, int *x, int y);
// x[i]<y for all i
int libis_ivec_all_lt(int n, int *x, int y);
// x[i]<=y for all i
int libis_ivec_all_le(int n, int *x, int y);


/*
 * index operations
 */
void libis_ivec_copy_index(int n, int *Y, int *X, int *I);
int libis_ivec_count_if(int n, int *X, int value);
int libis_ivec_count_if_not(int n, int *X, int value);
int* libis_ivec_allocate_index_if(int n, int *X, int value, int *pm);
int* libis_ivec_allocate_index_if_not(int n, int *X, int value, int *pm);
int libis_ivec_first_index_if(int n, int *X, int value);
int libis_ivec_first_index_if_not(int n, int *X, int value);


/*
 * input and output
 */
void libis_ivec_put(int n, int *x, char *sep);
void libis_ivec_print(int n, int *x, char *name);
void libis_ivec_save(int n, int *x, int offset, char *fmt, ...);

#endif
