/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_ARRAY_H
#define IS_ARRAY_H

#include<is_rmulti.h>
#include<is_cmulti.h>

/**
 @file  is_array.h
 @brief 配列型arrayの宣言と関数．
 */

/*
 * struct
 */
typedef struct {
  int type;   /**< 型：type='i','d','z','r','c','R','C' */
  int size;   /**< サイズ */
  int ndim;   /**< 次元数 */
  int *dim;   /**< 次元配列 */
  int *LD;    /**< LD */
  void *p0;   /**< 配列１ */
  void *p1;   /**< 配列２ */
} array_struct;
typedef array_struct array;

/*
 * macros
 */
#define ARRAY_TYPE(A)   (A)->type
#define ARRAY_NDIM(A)   (A)->ndim
#define ARRAY_DIM_P(A)  (A)->dim
#define ARRAY_DIM(A,I)  ((I)<0?0:(((I)>=(A)->ndim)?1:(A)->dim[I]))
#define ARRAY_M(A)      (((A)->ndim<1)?0:(A)->dim[0])
#define ARRAY_N(A)      (((A)->ndim<2)?1:(A)->dim[1])
#define ARRAY_L(A)      (((A)->ndim<3)?1:(A)->dim[2])
#define ARRAY_LD_P(A)   (A)->LD
#define ARRAY_LD(A,I)   ((I)<0?0:(((I)<(A)->ndim)?(A)->LD[I]:(A)->LD[((A)->ndim)-1]))
#define ARRAY_LD0(A)    (A)->LD[0]
#define ARRAY_LD1(A)    (A)->LD[1]
#define ARRAY_LD2(A)    (A)->LD[2]
#define ARRAY_LD3(A)    (A)->LD[3]
#define ARRAY_LD_END(A) (A)->LD[((A)->ndim)-1]
#define ARRAY_SIZE(A)   (A)->size
#define ARRAY_P0(A)     (A)->p0
#define ARRAY_P0_A(A)   ((array**)((A)->p0))
#define ARRAY_P0_S(A)   ((char**)((A)->p0))
#define ARRAY_P0_I(A)   ((int*)((A)->p0))
#define ARRAY_P0_D(A)   ((double*)((A)->p0))
#define ARRAY_P0_Z(A)   ((dcomplex*)((A)->p0))
#define ARRAY_P0_R(A)   ((rmulti**)((A)->p0))
#define ARRAY_P0_C(A)   ((cmulti**)((A)->p0))
#define ARRAY_P1(A)     (A)->p1
#define ARRAY_P1_I(A)   ((int*)((A)->p1))
#define ARRAY_P1_D(A)   ((double*)((A)->p1))
#define ARRAY_P1_Z(A)   ((dcomplex*)((A)->p1))
#define ARRAY_P1_R(A)   ((rmulti**)((A)->p1))
#define ARRAY_P1_C(A)   ((cmulti**)((A)->p1))
#define ARRAY_AVEC(A,I) ((array**)((A)->p0))[I]
#define ARRAY_SVEC(A,I) ((char**)((A)->p0))[I]
#define ARRAY_IVEC(A,I) ((int*)((A)->p0))[I]
#define ARRAY_DVEC(A,I) ((double*)((A)->p0))[I]
#define ARRAY_ZVEC(A,I) ((dcomplex*)((A)->p0))[I]
#define ARRAY_RVEC(A,I) ((rmulti**)((A)->p0))[I]
#define ARRAY_CVEC(A,I) ((cmulti**)((A)->p0))[I]
#define ARRAY_IVEC0(A,I) ((int*)((A)->p0))[I]
#define ARRAY_DVEC0(A,I) ((double*)((A)->p0))[I]
#define ARRAY_ZVEC0(A,I) ((dcomplex*)((A)->p0))[I]
#define ARRAY_RVEC0(A,I) ((rmulti**)((A)->p0))[I]
#define ARRAY_CVEC0(A,I) ((cmulti**)((A)->p0))[I]
#define ARRAY_RVEC1(A,I) ((rmulti**)((A)->p1))[I]
#define ARRAY_CVEC1(A,I) ((cmulti**)((A)->p1))[I]
#define ARRAY_SMAT(A,I,J) ((char**)((A)->p0))[I+J*((A)->LD[0])]
#define ARRAY_IMAT(A,I,J) ((int*)((A)->p0))[I+J*((A)->LD[0])]
#define ARRAY_DMAT(A,I,J) ((double*)((A)->p0))[I+J*((A)->LD[0])]
#define ARRAY_ZMAT(A,I,J) ((dcomplex*)((A)->p0))[I+J*((A)->LD[0])]
#define ARRAY_RMAT(A,I,J) ((rmulti**)((A)->p0))[I+J*((A)->LD[0])]
#define ARRAY_CMAT(A,I,J) ((cmulti**)((A)->p0))[I+J*((A)->LD[0])]
#define ARRAY_RMAT0(A,I,J) ((rmulti**)((A)->p0))[I+J*((A)->LD[0])]
#define ARRAY_CMAT0(A,I,J) ((cmulti**)((A)->p0))[I+J*((A)->LD[0])]
#define ARRAY_RMAT1(A,I,J) ((rmulti**)((A)->p1))[I+J*((A)->LD[0])]
#define ARRAY_CMAT1(A,I,J) ((cmulti**)((A)->p1))[I+J*((A)->LD[0])]

/*
 * constructions and destruction
 */
array *libis_array_allocate(int type, int ndim, int *dim);
array *libis_array_allocate_scalar(int type);
array *libis_array_free(array *x);
array *libis_array_copy(array *x);  // y=x
array *libis_array_clone(array *x); // y=x
array **libis_avec_allocate(int n);
array **libis_avec_free(int n, array **x);

/*
 * member variables
 */
void libis_array_get_index(int *index, array *x, int t);
int libis_array_get_position(int *index, array *x);

/*
 * query
 */
int libis_array_type_check(int type);
int libis_array_is_empty(array *x);
int libis_array_same_dim_check(array *x, array *y);
int libis_array_get_ndim(array *x);
int libis_array_get_subdim(array *x, array *y);
int libis_array_compatible_dim_check(array * x, array *y);
int *libis_array_get_inclusion_dim(array * x, array *y);
char libis_array_get_inclusion_type(char x, char y);
int libis_array_is_scalar(array *x);
int libis_array_is_vector(array *x);
int libis_array_is_matrix(array *x);

/*
 * I/O
 */
void libis_array_put(array *x);
void libis_array_print(array *x, char *name, char format, int digits);

/*
 * setting
 */
void libis_array_set_zeros(array *x);
void libis_array_set_ones(array *x);
void libis_array_set_nan(array *x);
void libis_array_set_inf(array *x);
void libis_array_set_all_d(array *x, double y);
void libis_array_set_rand(array *x, double a0, double a1);
void libis_array_set_grid(array *x);
void libis_array_set_eye(array *x);

/*
 * casting
 */
array *libis_array_get(int type, array *x); // y=cast(x)
array *libis_array_get_char(array *x, char format, int digits); // y=char(x)
array *libis_array_get_int(array *x);     // y=int(x)
array *libis_array_get_real(array *x);    // y=real(x)
array *libis_array_get_complex(array *x); // y=complex(x)
array *libis_array_get_double(array *x);  // y=double(x)
array *libis_array_get_multi(array *x);   // y=multi(x)
array *libis_array_get_imulti(array *x);  // y=imulti(x)
array *libis_array_interval_from_bounds(array *x0, array *x1); // y=imulti2(x0,x1)
array *libis_array_complex_from_parts(array *xr, array *xi); // y=complex2(xr,xi)

/*
 * Elementwise operations, reductions and linear algebra
 */
array *libis_array_get_prec(array *x); // y=get_prec(x)
array *libis_array_get_sign(array *x); // y=get_sign(x)
array *libis_array_get_exp(array *x);  // y=get_exp(x)
array *libis_array_isnan(array *x);    // y=isnan(x)
array *libis_array_isinf(array *x);    // y=isinf(x)
array *libis_array_isfinite(array *x); // y=isfinite(x)
array *libis_array_imulti_lower(array *x);  // y=x0 for x=[x0,x1]
array *libis_array_imulti_upper(array *x);  // y=x1 for x=[x0,x1]
array *libis_array_imulti_rad(array *x); // y=rad([x0,x1])
array *libis_array_imulti_mid(array *x); // y=mid([x0,x1])
array *libis_array_imulti_mag(array *x); // y=mag([x0,x1])
array *libis_array_imulti_mig(array *x); // y=mig([x0,x1])
array *libis_array_floor(array *x);   // y=floor(x)
array *libis_array_ceil(array *x);    // y=ceil(x)
array *libis_array_round(array *x);   // y=round(x)
array *libis_array_trunc(array *x);   // y=trunc(x)
array *libis_array_trunc2(array *x, array *y);  // z=trunc2(x,y)
array *libis_array_trunc10(array *x, array *y); // z=trunc10(x,y)
array *libis_array_neg(array *x);   // y=-x
array *libis_array_real(array *x);  // y=real(x)
array *libis_array_imag(array *x);  // y=imag(x)
array *libis_array_conj(array *x);  // y=conj(x)
array *libis_array_abs(array *x);   // y=abs(x)
array *libis_array_sqrt(array *x);  // y=sqrt(x)
array *libis_array_exp(array *x);   // y=exp(x)
array *libis_array_log(array *x);   // y=log(x)
array *libis_array_log2(array *x);  // y=log2(x)
array *libis_array_log10(array *x); // y=log10(x)
array *libis_array_max(array *x);   // y=max(x)
array *libis_array_min(array *x);   // y=min(x)
array *libis_array_sum(array *x);   // y=sum(x)
array *libis_array_inv(array *x);   // y=inv(x)
array *libis_array_eig(array *A);   // y=eig(A)
array *libis_array_lsolve (array *A, array *B); // solve A*x=B
array *libis_array_rsolve(array *A, array *B); // solve x*A=B

/*
 * Binary arithmetic and extrema
 */
array *libis_array_add(array *x, array *y); // z=x+y
array *libis_array_sub(array *x, array *y); // z=x-y
array *libis_array_mul(array *x, array *y); // z=x.*y
array *libis_array_div(array *x, array *y); // z=x./y
array *libis_array_pow(array *x, array *y); // z=x.^y
array *libis_array_mmul(array *x, array *y); // z=x*y
array *libis_array_mrdivide(array *x, array *y); // z=x/y
array *libis_array_mldivide(array *x, array *y); // z=x\y
array *libis_array_max2(array *x, array *y); // z=max2(x,y)
array *libis_array_min2(array *x, array *y); // z=min2(x,y)

/*
 * Comparisons
 */
array *libis_array_eq(array *x, array *y); // z=(x==y)
array *libis_array_ne(array *x, array *y); // z=(x!=y)
array *libis_array_gt(array *x, array *y); // z=(x>y)
array *libis_array_ge(array *x, array *y); // z=(x>=y)
array *libis_array_lt(array *x, array *y); // z=(x<y)
array *libis_array_le(array *x, array *y); // z=(x<=y)

#endif
