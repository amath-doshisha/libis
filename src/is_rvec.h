/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_RVEC_H
#define IS_RVEC_H

#include<is_dcomplex.h>
#include<is_rmulti.h>

/**
 @file  is_rvec.h
 @brief 多倍長精度実数型rmultiのベクトルに関する関数の宣言
 */

/*
 * allocation
 */
rmulti **libis_rvec_allocate(int n);
rmulti **libis_rvec_allocate_prec(int n, int prec);
rmulti **libis_rvec_allocate_clone_rvec(int n, rmulti **y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
rmulti **rvec_allocate_clone_zvec(int n, dcomplex *y);
rmulti **rvec_allocate_clone_dvec(int n, double *y);
#endif
rmulti **libis_rvec_free(int n, rmulti **x);

/*
 * I/O
 */
void libis_rvec_print(int n, rmulti **x, char *name, char format, int digits);
void libis_rvec_print_bin(int n, rmulti **x, const char *name, int digits);
void libis_rvec_print_prec(int n, rmulti **x, const char *name, const char *f, int digits);
void libis_rvec_print_exp(int n, rmulti **x, const char *name);
void libis_rvec_save(int n, rmulti **x, int offset, int digits, char* fmt, ...);
void libis_rvec_save_log2_abs(int n, rmulti **x,int offset, int digits, char* fmt, ...);
void libis_rvec_save_itrmap(int n, rmulti **x, int digits, char* fmt, ...);
void libis_rvec_load(int n, rmulti **x, char* fmt, ...);
void libis_rvec_bin_save(int n, rmulti **x, char* fmt, ...);
rmulti **libis_rvec_bin_load(int *n, char* fmt, ...);

/*
 * setting
 */
void libis_rvec_set_nan(int n, rmulti **x);                      // x=nan(n,1)
void libis_rvec_set_inf(int n, rmulti **x, int sgn);             // x=sgn*inf(n,1)
void libis_rvec_set_zeros(int n, rmulti **x);                    // x=zeros(n,1)
void libis_rvec_set_ones(int n, rmulti **x);                     // x=ones(n,1)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rvec_set_all_r(int n, rmulti **x, rmulti *a);         // x=ones(n,1)*a
void rvec_set_all_z(int n, rmulti **x, dcomplex a);        // x=ones(n,1)*a
#endif
void libis_rvec_set_all_d(int n, rmulti **x, double a);          // x=ones(n,1)*a
void libis_rvec_set_unit(int n, rmulti **x, int k);              // x=zeros(n,1); x[k]=1
void libis_rvec_set_grid(int n, rmulti **x);                     // x=0:(n-1)
void libis_rvec_set_rand(int n, rmulti **x, double a, double b); // x=rand(n,1)*a+b

/*
 * casting
 */
void libis_rvec_set_rvec(int n, rmulti **y, rmulti **x);  // rmulti <- rmulti
void libis_rvec_set_zvec(int n, rmulti **y, dcomplex *x); // rmulti <- dcomplex
void libis_rvec_get_zvec(int n, dcomplex *y, rmulti **x); // rmulti -> dcomplex
void libis_zvec_set_rvec(int n, dcomplex *y, rmulti **x); // rmulti -> dcomplex
void libis_rvec_set_dvec(int n, rmulti **y, double *x);   // rmulti <- double
void libis_rvec_get_dvec(int n, double *y, rmulti **x);   // rmulti -> double
void libis_dvec_set_rvec(int n, double *y, rmulti **x);   // rmulti -> double
void libis_rvec_set_ivec(int n, rmulti **y, int *x);      // rmulti <- int
void libis_rvec_get_ivec(int n, int *y, rmulti **x);      // rmulti -> int
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ivec_set_rvec(int n, int *y, rmulti **x);      // rmulti -> int
#endif
void libis_rvec_set_svec(int n, rmulti **x, char **str);                        // rmulti <- char
void libis_rvec_get_svec(int n, char **y, rmulti **x, char format, int digits); // rmulti -> char

/*
 * convert itself
 */
void libis_rvec_swap(int n, rmulti **x, rmulti **y); // x <=> y
void libis_rvec_reverse(int n, rmulti **x);
void libis_rvec_swap_at(rmulti **x, int i, int j);
void libis_rvec_swap_index(int n, rmulti **x, const int *I);
void libis_rvec_sort(int n, rmulti **x, int *I);
void libis_rvec_quick_sort(int n, rmulti **x, int *I, int left, int right);
void libis_rvec_sort_index(int *I, int n, rmulti **X);

/*
 * member variables
 */
void libis_rvec_get_prec(int n, int *p, rmulti **x);
int  libis_rvec_get_prec_max(int n, rmulti **x);
void libis_rvec_get_exp(int n, int *p, rmulti **x);
int  libis_rvec_get_exp_max(int n, rmulti **x);
void libis_rvec_get_sgn(int n, int *p, rmulti **x);
int  libis_rvec_is_number(int n, rmulti **x);
int  libis_rvec_is_finite(int n, rmulti **x);
int  libis_rvec_has_nonfinite(int n, rmulti **x);
int  libis_rvec_has_nan(int n, rmulti **x);
int  libis_rvec_has_inf(int n, rmulti **x);
int  libis_rvec_has_negative(int n, rmulti **x);
int  libis_rvec_has_nan_finite(int n, rmulti **x, rmulti **y);
int  libis_rvec_has_nan_finite_finite(int n, rmulti **x, rmulti **y, rmulti **z);

/*
 * query
 */
void libis_isnan_rvec(int n, int *y, rmulti **x);
void libis_isinf_rvec(int n, int *y, rmulti **x);
void libis_isfinite_rvec(int n, int *y, rmulti **x);
void libis_isnumber_rvec(int n, int *y, rmulti **x);
void libis_iszero_rvec(int n, int *y, rmulti **x);
void libis_ispositive_rvec(int n, int *y, rmulti **x);
void libis_isnegative_rvec(int n, int *y, rmulti **x);
void libis_isinteger_rvec(int n, int *y, rmulti **x);

/*
 * y=f(x)
 */
void libis_rvec_round_rvec(int n, rmulti **x, int prec);                 // x=round(x)
void libis_rvec_clone_rvec(int n, rmulti **y, rmulti **x);               // y=x
void libis_rvec_clone_rvec_index(int n, rmulti **y, rmulti **x, int *I); // y=x(I)
void libis_rvec_index_clone_rvec(int n, rmulti **y, int *I, rmulti **x); // y(I)=x
void libis_rvec_copy_rvec(int n, rmulti **y, rmulti **x);                // y=x
void libis_rvec_copy_rvec_index(int n, rmulti **y, rmulti **x, int *I);  // y=x(I)
void libis_rvec_index_copy_rvec(int n, rmulti **y, int *I, rmulti **x);  // y(I)=x
void libis_rvec_abs_rvec(int n, rmulti **y, rmulti **x);                 // y=abs(x)
void libis_rvec_intfloor_rvec(int n, rmulti **y, rmulti **x);            // y=floor(x)
void libis_rvec_intceil_rvec (int n, rmulti **y, rmulti **x);            // y=ceil(x)
void libis_rvec_intround_rvec(int n, rmulti **y, rmulti **x);            // y=round(x)
void libis_rvec_inttrunc_rvec(int n, rmulti **y, rmulti **x);            // y=trunc(x)
void libis_rvec_trunc10_rvec(int n, rmulti **y, rmulti **x, int digits); // y=trunc10(x,digits)
void libis_rvec_trunc2_rvec(int n, rmulti **y, rmulti **x, int digits);  // y=trunc2(x,digits)
void libis_rvec_trunc10_rvec_dvec(int n, rmulti **y, rmulti **x, double *digits); // y=trunc10(x,digits)
void libis_rvec_trunc2_rvec_dvec (int n, rmulti **y, rmulti **x, double *digits);  // y=trunc2(x,digits)
void libis_rvec_neg_rvec(int n, rmulti **y, rmulti **x);                 // y=-x
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rvec_pow2_rvec(int n, rmulti **y, rmulti **x);                // y=x^2
#endif
void libis_rvec_log2_abs_rvec(int n, rmulti **y, rmulti **x);            // y=log2(abs(x))
void libis_rvec_normalize_rvec(int n, rmulti **y, rmulti **x);           // y=x/sqrt(x'*x)
void libis_rvec_normalize_sgn_rvec(int n, rmulti **y, rmulti **x);       // y=x/sqrt(x'*x)
void libis_rsum_rvec(rmulti *value, int n, rmulti **x);                      // y=sum(x)
void libis_raverage_rvec(rmulti *value, int n, rmulti **x);                  // y=sum(x)/n
void libis_rsum_abs_rvec(rmulti *value, int n, rmulti **x);                  // y=sum(abs(x))
void libis_rsum_pow2_abs_rvec(rmulti *value, int n, rmulti **x);             // y=sum(abs(x)^2)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rnorm1_rvec(rmulti *y, int n, rmulti **x);                    // y=sum(abs(x))
#endif
void libis_rnorm2_rvec(rmulti *value, int n, rmulti **x);                    // y=sqrt(sum(abs(x)^2))
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rnorm_max_rvec(rmulti *y, int n, rmulti **x);                 // y=max(abs(x))
#endif
void libis_rmax_rvec(rmulti *value, int n, rmulti **x);                      // y=max(x)
void libis_rmin_rvec(rmulti *value, int n, rmulti **x);                      // y=min(x)
void libis_rmax_abs_rvec(rmulti *value, int n, rmulti **x);                  // y=max(abs(x))
void libis_rmin_abs_rvec(rmulti *value, int n, rmulti **x);                  // y=min(abs(x))
void libis_rmax_abs_rvec_index(rmulti *value, int n, rmulti **x, int *I);    // y=max(abs(x))
void libis_rmin_abs_rvec_index(rmulti *value, int n, rmulti **x, int *I);    // y=min(abs(x))
void libis_rvec_mul_2exp_rvec(int n, rmulti **y, rmulti **x, int p);     // y=x*2^p
void libis_rvec_div_2exp_rvec(int n, rmulti **y, rmulti **x, int p);     // y=x/2^p
void libis_rvec_sqrt_rvec(int n, rmulti **y, rmulti **x);                // y=sqrt(x)
void libis_rvec_exp_rvec(int n, rmulti **y, rmulti **x);                 // y=exp(x)
void libis_rvec_log_rvec(int n, rmulti **y, rmulti **x);                 // y=log(x)
void libis_rvec_log2_rvec(int n, rmulti **y, rmulti **x);                // y=log2(x)
void libis_rvec_log10_rvec(int n, rmulti **y, rmulti **x);               // y=log10(x)

/*
 * z=f(x,y)
 */
// z=x+y
void libis_rvec_add_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y);
void libis_rvec_add_rvec_dvec(int n, rmulti **z, rmulti **x, double *y);
void libis_rvec_add_dvec_rvec(int n, rmulti **z, double *x, rmulti **y);
void libis_rvec_add_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y);
void libis_rvec_add_rvec_dscalar(int n, rmulti **z, rmulti **x, double y);
void libis_rvec_add_dvec_rscalar(int n, rmulti **z, double *x, rmulti *y);
void libis_rvec_add_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y);
void libis_rvec_add_rscalar_dvec(int n, rmulti **z, rmulti *x, double *y);
void libis_rvec_add_dscalar_rvec(int n, rmulti **z, double x, rmulti **y);
// z=x-y
void libis_rvec_sub_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y);
void libis_rvec_sub_rvec_dvec(int n, rmulti **z, rmulti **x, double *y);
void libis_rvec_sub_dvec_rvec(int n, rmulti **z, double *x, rmulti **y);
void libis_rvec_sub_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y);
void libis_rvec_sub_rvec_dscalar(int n, rmulti **z, rmulti **x, double y);
void libis_rvec_sub_dvec_rscalar(int n, rmulti **z, double *x, rmulti *y);
void libis_rvec_sub_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y);
void libis_rvec_sub_rscalar_dvec(int n, rmulti **z, rmulti *x, double *y);
void libis_rvec_sub_dscalar_rvec(int n, rmulti **z, double x, rmulti **y);
// z=x*y
void libis_rvec_mul_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y);
void libis_rvec_mul_rvec_dvec(int n, rmulti **z, rmulti **x, double *y);
void libis_rvec_mul_dvec_rvec(int n, rmulti **z, double *x, rmulti **y);
void libis_rvec_mul_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y);
void libis_rvec_mul_rvec_dscalar(int n, rmulti **z, rmulti **x, double y);
void libis_rvec_mul_dvec_rscalar(int n, rmulti **z, double *x, rmulti *y);
void libis_rvec_mul_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y);
void libis_rvec_mul_rscalar_dvec(int n, rmulti **z, rmulti *x, double *y);
void libis_rvec_mul_dscalar_rvec(int n, rmulti **z, double x, rmulti **y);
// z=x/y
void libis_rvec_div_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y);
void libis_rvec_div_rvec_dvec(int n, rmulti **z, rmulti **x, double *y);
void libis_rvec_div_dvec_rvec(int n, rmulti **z, double *x, rmulti **y);
void libis_rvec_div_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y);
void libis_rvec_div_rvec_dscalar(int n, rmulti **z, rmulti **x, double y);
void libis_rvec_div_dvec_rscalar(int n, rmulti **z, double *x, rmulti *y);
void libis_rvec_div_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y);
void libis_rvec_div_rscalar_dvec(int n, rmulti **z, rmulti *x, double *y);
void libis_rvec_div_dscalar_rvec(int n, rmulti **z, double x, rmulti **y);
// z=x^y
void libis_rvec_pow_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y);
void libis_rvec_pow_rvec_dvec(int n, rmulti **z, rmulti **x, double  *y);
void libis_rvec_pow_dvec_rvec(int n, rmulti **z, double  *x, rmulti **y);
void libis_rvec_pow_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y);
void libis_rvec_pow_rvec_dscalar(int n, rmulti **z, rmulti **x, double  y);
void libis_rvec_pow_dvec_rscalar(int n, rmulti **z, double  *x, rmulti *y);
void libis_rvec_pow_rvec_iscalar(int n, rmulti **z, rmulti **x, int     y);
void libis_rvec_pow_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y);
void libis_rvec_pow_rscalar_dvec(int n, rmulti **z, rmulti *x, double  *y);
void libis_rvec_pow_dscalar_rvec(int n, rmulti **z, double  x, rmulti **y);
// z=abs(x-y)
void libis_rvec_abs_sub_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y);
void libis_rvec_abs_sub_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y);
// z=sum(abs(x-y))
void libis_rsum_abs_sub_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y);
// z=max(abs(x-y))
void libis_rmax_abs_sub_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y);
// z=max(abs(x-y)^2)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rmax_pow2_abs_sub_rvec_rvec(rmulti *z, int n, rmulti **x, rmulti **y);
#endif
// z=x'*y
void libis_rinnprod_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y);
// z=(x'*y)/sqrt(x'*x)/sqrt(y'*y)
void libis_rdcos_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y);
// z=abs(x'*y)/sqrt(x'*x)/sqrt(y'*y)
void libis_rdcos_abs_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y);
// z=acos(abs(x'*y)/sqrt(x'*x)/sqrt(y'*y))
void libis_rangle_rvec_rvec(rmulti *theta, int n, rmulti **x, rmulti **y);
// z=(180/PI)*acos(abs(x'*y)/sqrt(x'*x)/sqrt(y'*y))
void libis_rdeg_angle_rvec_rvec(rmulti *theta, int n, rmulti **x, rmulti **y);
// z=max(abs(x)/abs(y))
void libis_rmax_div_abs_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y);
// z=max2(x,y)
void libis_rvec_max2_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y);
void libis_rvec_max2_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y);
// z=min2(x,y)
void libis_rvec_min2_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y);
void libis_rvec_min2_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y);

/*
 * y=y+f(x)
 */
// y=y-(x'*y)*x where x'*x=1
void libis_rvec_orthogonalize(int n, rmulti **y, rmulti **x);

/*
 * z=z+f(x,y)
 */
// z=z+x*y
void libis_rvec_add_mul_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y);
void libis_rvec_add_mul_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y);
void libis_rvec_add_mul_rvec_dscalar(int n, rmulti **z, rmulti **x, double y);
// z=z-x*y
void libis_rvec_sub_mul_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y);
void libis_rvec_sub_mul_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y);
void libis_rvec_sub_mul_rvec_dscalar(int n, rmulti **z, rmulti **x, double y);

/*
 * compare
 */
// X<=>Y
int libis_rvec_cmp(int n, rmulti **x, int m, rmulti **y); // X<=>Y
int libis_rvec_eq(int n, rmulti **x, rmulti **y);         // X==Y
int libis_rvec_gt(int n, rmulti **x, rmulti **y);         // X>Y
int libis_rvec_ge(int n, rmulti **x, rmulti **y);         // X>=Y
int libis_rvec_lt(int n, rmulti **x, rmulti **y);         // X<Y
int libis_rvec_le(int n, rmulti **x, rmulti **y);         // X<=Y
int libis_rvec_eq_d2(int n, rmulti **x, double y);         // x[i]==y
int libis_rvec_gt_d2(int n, rmulti **x, double y);        // x[i]>y
int libis_rvec_ge_d2(int n, rmulti **x, double y);        // x[i]>=y
int libis_rvec_lt_d2(int n, rmulti **x, double y);        // x[i]<y
int libis_rvec_le_d2(int n, rmulti **x, double y);        // x[i]<=y
// z=cmp(x,y)
void libis_eq_rvec_rvec(int n, int *z, rmulti **x, rmulti **y);  // z=(x==y)
void libis_eq_rvec_dvec(int n, int *z, rmulti **x, double *y);   // z=(x==y)
void libis_eq_dvec_rvec(int n, int *z, double *x, rmulti **y);   // z=(x==y)
void libis_eq_rvec_zvec(int n, int *z, rmulti **x, dcomplex *y); // z=(x==y)
void libis_eq_zvec_rvec(int n, int *z, dcomplex *x, rmulti **y); // z=(x==y)
void libis_ne_rvec_rvec(int n, int *z, rmulti **x, rmulti **y);  // z=(x!=y)
void libis_ne_rvec_dvec(int n, int *z, rmulti **x, double *y);   // z=(x!=y)
void libis_ne_dvec_rvec(int n, int *z, double *x, rmulti **y);   // z=(x!=y)
void libis_ne_rvec_zvec(int n, int *z, rmulti **x, dcomplex *y); // z=(x!=y)
void libis_ne_zvec_rvec(int n, int *z, dcomplex *x, rmulti **y); // z=(x!=y)
void libis_gt_rvec_rvec(int n, int *z, rmulti **x, rmulti **y);  // z=(x> y)
void libis_gt_rvec_dvec(int n, int *z, rmulti **x, double *y);   // z=(x> y)
void libis_gt_dvec_rvec(int n, int *z, double *x, rmulti **y);   // z=(x> y)
void libis_gt_rvec_zvec(int n, int *z, rmulti **x, dcomplex *y); // z=(x> y)
void libis_gt_zvec_rvec(int n, int *z, dcomplex *x, rmulti **y); // z=(x> y)
void libis_ge_rvec_rvec(int n, int *z, rmulti **x, rmulti **y);  // z=(x>=y)
void libis_ge_rvec_dvec(int n, int *z, rmulti **x, double *y);   // z=(x>=y)
void libis_ge_dvec_rvec(int n, int *z, double *x, rmulti **y);   // z=(x>=y)
void libis_ge_rvec_zvec(int n, int *z, rmulti **x, dcomplex *y); // z=(x>=y)
void libis_ge_zvec_rvec(int n, int *z, dcomplex *x, rmulti **y); // z=(x>=y)
void libis_lt_rvec_rvec(int n, int *z, rmulti **x, rmulti **y);  // z=(x< y)
void libis_lt_rvec_dvec(int n, int *z, rmulti **x, double *y);   // z=(x< y)
void libis_lt_dvec_rvec(int n, int *z, double *x, rmulti **y);   // z=(x< y)
void libis_lt_rvec_zvec(int n, int *z, rmulti **x, dcomplex *y); // z=(x< y)
void libis_lt_zvec_rvec(int n, int *z, dcomplex *x, rmulti **y); // z=(x< y)
void libis_le_rvec_rvec(int n, int *z, rmulti **x, rmulti **y);  // z=(x<=y)
void libis_le_rvec_dvec(int n, int *z, rmulti **x, double *y);   // z=(x<=y)
void libis_le_dvec_rvec(int n, int *z, double *x, rmulti **y);   // z=(x<=y)
void libis_le_rvec_zvec(int n, int *z, rmulti **x, dcomplex *y); // z=(x<=y)
void libis_le_zvec_rvec(int n, int *z, dcomplex *x, rmulti **y); // z=(x<=y)
void libis_eq_rvec_rscalar(int n, int *z, rmulti **x, rmulti *y);  // z=(x==y)
void libis_eq_rvec_dscalar(int n, int *z, rmulti **x, double y);   // z=(x==y)
void libis_eq_dvec_rscalar(int n, int *z, double *x, rmulti *y);   // z=(x==y)
void libis_eq_rvec_zscalar(int n, int *z, rmulti **x, dcomplex y); // z=(x==y)
void libis_eq_zvec_rscalar(int n, int *z, dcomplex *x, rmulti *y); // z=(x==y)
void libis_ne_rvec_rscalar(int n, int *z, rmulti **x, rmulti *y);  // z=(x!=y)
void libis_ne_rvec_dscalar(int n, int *z, rmulti **x, double y);   // z=(x!=y)
void libis_ne_dvec_rscalar(int n, int *z, double *x, rmulti *y);   // z=(x!=y)
void libis_ne_rvec_zscalar(int n, int *z, rmulti **x, dcomplex y); // z=(x!=y)
void libis_ne_zvec_rscalar(int n, int *z, dcomplex *x, rmulti *y); // z=(x!=y)
void libis_gt_rvec_rscalar(int n, int *z, rmulti **x, rmulti *y);  // z=(x> y)
void libis_gt_rvec_dscalar(int n, int *z, rmulti **x, double y);   // z=(x> y)
void libis_gt_dvec_rscalar(int n, int *z, double *x, rmulti *y);   // z=(x> y)
void libis_gt_rvec_zscalar(int n, int *z, rmulti **x, dcomplex y); // z=(x> y)
void libis_gt_zvec_rscalar(int n, int *z, dcomplex *x, rmulti *y); // z=(x> y)
void libis_ge_rvec_rscalar(int n, int *z, rmulti **x, rmulti *y);  // z=(x>=y)
void libis_ge_rvec_dscalar(int n, int *z, rmulti **x, double y);   // z=(x>=y)
void libis_ge_dvec_rscalar(int n, int *z, double *x, rmulti *y);   // z=(x>=y)
void libis_ge_rvec_zscalar(int n, int *z, rmulti **x, dcomplex y); // z=(x>=y)
void libis_ge_zvec_rscalar(int n, int *z, dcomplex *x, rmulti *y); // z=(x>=y)
void libis_lt_rvec_rscalar(int n, int *z, rmulti **x, rmulti *y);  // z=(x< y)
void libis_lt_rvec_dscalar(int n, int *z, rmulti **x, double y);   // z=(x< y)
void libis_lt_dvec_rscalar(int n, int *z, double *x, rmulti *y);   // z=(x< y)
void libis_lt_rvec_zscalar(int n, int *z, rmulti **x, dcomplex y); // z=(x< y)
void libis_lt_zvec_rscalar(int n, int *z, dcomplex *x, rmulti *y); // z=(x< y)
void libis_le_rvec_rscalar(int n, int *z, rmulti **x, rmulti *y);  // z=(x<=y)
void libis_le_rvec_dscalar(int n, int *z, rmulti **x, double y);   // z=(x<=y)
void libis_le_dvec_rscalar(int n, int *z, double *x, rmulti *y);   // z=(x<=y)
void libis_le_rvec_zscalar(int n, int *z, rmulti **x, dcomplex y); // z=(x<=y)
void libis_le_zvec_rscalar(int n, int *z, dcomplex *x, rmulti *y); // z=(x<=y)

/*
 * 作業中： rmat.cに移動する．
 */
// y=A*x
void libis_rvec_mul_rmat_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x);
void libis_rvec_add_mul_rmat_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x);   // y+=A*x
void libis_rvec_sub_mul_rmat_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x);   // y-=A*x
void libis_rvec_mul_rmat_t_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x);     // y=A'*x
void libis_rvec_add_mul_rmat_t_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x); // y+=A'*x
void libis_rvec_sub_mul_rmat_t_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x); // y-=A'*x


#endif
