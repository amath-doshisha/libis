/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_CVEC_H
#define IS_CVEC_H

#include<is_dcomplex.h>
#include<is_cmulti.h>

/**
 @file  is_cvec.h
 @brief 多倍長精度複素数型cmultiのベクトルに関する関数の宣言.
*/

/*
 * allocation
 */
cmulti **libis_cvec_allocate(int n);
cmulti **libis_cvec_allocate_prec(int n, int prec);
cmulti **libis_cvec_allocate_clone_cvec(int n, cmulti **y);
cmulti **libis_cvec_allocate_clone_rvec(int n, rmulti **y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
cmulti **cvec_allocate_clone_zvec(int n, dcomplex *y);
cmulti **cvec_allocate_clone_dvec(int n, double *y);
#endif
cmulti **libis_cvec_free(int n, cmulti **x);

/*
 * I/O
 */
void libis_cvec_print(int n, cmulti **x, char *name, char format, int digits);
void libis_cvec_print_prec(int n, cmulti **x, char *name, char *f, int digits);
void libis_cvec_print_exp(int n, cmulti **x, char *name);
void libis_cvec_save(int n, cmulti **x, int offset, int digits, char* fmt, ...);
void libis_cvec_save_cplane(int n, cmulti **x, int digits, char* fmt, ...);
void libis_cvec_load(int n, cmulti **x, char* fmt, ...);
void libis_cvec_bin_save(int n, cmulti **x, char* fmt, ...);
cmulti **libis_cvec_bin_load(int *n, char* fmt, ...);

/*
 * setting
 */
void libis_cvec_set_nan(int n, cmulti **x);                                    // x=nan(n,1)
void libis_cvec_set_inf(int n, cmulti **x, int rsgn, int isgn);                // x=sgn*inf(n,1)
void libis_cvec_set_zeros(int n, cmulti **x);                                  // x=zeros(n,1)
void libis_cvec_set_ones(int n, cmulti **x);                                   // x=ones(n,1)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cvec_set_all_c(int n, cmulti **x, cmulti *a);                       // x=ones(n,1)*a
void cvec_set_all_r(int n, cmulti **x, rmulti *a);                       // x=ones(n,1)*a
void cvec_set_all_rr(int n, cmulti **x, rmulti *ar, rmulti *ai);         // x=ones(n,1)*a
#endif
void libis_cvec_set_all_z(int n, cmulti **x, dcomplex a);                      // x=ones(n,1)*a
void libis_cvec_set_all_dd(int n, cmulti **x, double a_r, double a_i);           // x=ones(n,1)*a
void libis_cvec_set_all_d(int n, cmulti **x, double a);                        // x=ones(n,1)*a
void libis_cvec_set_unit(int n, cmulti **x, int k);                            // x=zeros(n,1); x[k]=1
void libis_cvec_set_grid(int n, cmulti **x);                                   // x=0:(n-1)
void libis_cvec_set_rand(int n, cmulti **x, double a, double b);               // x=rand(n,1)*a+b

/*
 * casting
 */
void libis_cvec_set_cvec(int n, cmulti **y, cmulti **x);                        // cmulti <- cmulti
void libis_cvec_set_rvec_rvec(int n, cmulti **y, rmulti **x_r, rmulti **x_i);     // cmulti <- (rmulti,rmulti)
void libis_cvec_set_rvec(int n, cmulti **y, rmulti **x);                        // cmulti <- rmulti
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cvec_get_rvec(int n, rmulti **y, cmulti **x);                        // cmulti -> rmulti
#endif
void libis_rvec_set_cvec(int n, rmulti **y, cmulti **x);                        // cmulti -> rmulti
void libis_cvec_set_zvec(int n, cmulti **y, dcomplex *x);                       // cmulti <- dcomplex
void libis_cvec_get_zvec(int n, dcomplex *y, cmulti **x);                       // cmulti -> dcomplex
void libis_zvec_set_cvec(int n, dcomplex *y, cmulti **x);                       // cmulti -> dcomplex
void libis_cvec_set_dvec_dvec(int n, cmulti **y, double *x_r, double *x_i);       // cmulti <- (double,double)
void libis_cvec_set_dvec(int n, cmulti **y, double *x);                         // cmulti <- double
void libis_cvec_get_dvec(int n, double *y, cmulti **x);                         // cmulti -> double
void libis_dvec_set_cvec(int n, double *y, cmulti **x);                         // cmulti -> double
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cvec_set_ivec(int n, cmulti **y, int *x);                            // cmulti <- int
#endif
void libis_cvec_get_ivec(int n, int *y, cmulti **x);                            // cmulti -> int
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ivec_set_cvec(int n, int *y, cmulti **x);                            // cmulti -> int
#endif
void libis_cvec_set_svec(int n, cmulti **x, char **str);                        // cmulti <- char
void libis_cvec_get_svec(int n, char **y, cmulti **x, char format, int digits); // cmulti -> char

/*
 * convert itself
 */
void libis_cvec_swap(int n, cmulti **x, cmulti **y);
void libis_cvec_reverse(int n, cmulti **x);
void libis_cvec_swap_at(cmulti **x, int i, int j);
void libis_cvec_swap_index(int n, cmulti **x, const int *I);
void libis_cvec_sort(int n, cmulti **x, int *I);
void libis_cvec_quick_sort(int n, cmulti **x, int *I, int left, int right);
void libis_cvec_sort_index(int *I, int n, cmulti **X);

/*
 * member variables
 */
int  libis_cvec_get_prec_max(int n, cmulti **x);
void libis_cvec_get_prec(int n, int *p, cmulti **x);
void libis_cvec_get_real_sgn(int n, int *p, cmulti **x);
int  libis_cvec_get_exp_max(int n, cmulti **x);
void libis_cvec_get_exp(int n, int *p, cmulti **x);
int  libis_cvec_is_number(int n, cmulti **x);
int  libis_cvec_has_nan(int n, cmulti **x);
int  libis_cvec_has_nan_finite(int n, cmulti **x, cmulti **y);
int  libis_cvec_has_nan_finite_finite(int n, cmulti **x, cmulti **y, cmulti **z);
int  libis_cvec_is_real(int n, cmulti **x);

/*
 * query
 */
void libis_isnan_cvec(int n, int *y, cmulti **x);
void libis_isinf_cvec(int n, int *y, cmulti **x);
void libis_isfinite_cvec(int n, int *y, cmulti **x);
void libis_isnumber_cvec(int n, int *y, cmulti **x);
void libis_iszero_cvec(int n, int *y, cmulti **x);
void libis_isreal_cvec(int n, int *y, cmulti **x);
void libis_ispureimaginary_cvec(int n, int *y, cmulti **x);
void libis_isimaginary_cvec(int n, int *y, cmulti **x);

/*
 * y=f(x)
 */
void libis_cvec_round_cvec(int n, cmulti **x, int prec);                      // y=round(x,prec)
void libis_cvec_clone_cvec(int n, cmulti **y, cmulti **x);                    // y=x
void libis_cvec_clone_rvec(int n, cmulti **y, rmulti **x);                    // y=x
void libis_cvec_clone_rvec_rvec(int n, cmulti **y, rmulti **x_r, rmulti **x_i); // y=x
void libis_cvec_clone_cvec_index(int n, cmulti **y, cmulti **x, int *I);      // y=x(I)
void libis_cvec_index_clone_cvec(int n, cmulti **y, int *I, cmulti **x);      // y(I)=x
void libis_cvec_copy_cvec(int n, cmulti **y, cmulti **x);                     // y=x
void libis_cvec_copy_cvec_index(int n, cmulti **y, cmulti **x, int *I);       // y=x(I)
void libis_cvec_index_copy_cvec(int n, cmulti **y, int *I, cmulti **x);       // y(I)=x
void libis_cvec_index_copy_rvec(int n, cmulti **y, int *I, rmulti **x);       // y(I)=x
void libis_rvec_real_cvec(int n, rmulti **y, cmulti **x);                     // y=real(x)
void libis_rvec_real_cvec_clone(int n, rmulti **y, cmulti **x);               // y=real(x)
void libis_rvec_imag_cvec(int n, rmulti **y, cmulti **x);                     // y=imag(x)
void libis_rvec_imag_cvec_clone(int n, rmulti **y, cmulti **x);               // y=imag(x)
void libis_rvec_abs_cvec(int n, rmulti **y, cmulti **x);                      // y=abs(x)
void libis_rvec_arg_cvec(int n, rmulti **y, cmulti **x);                      // y=arg(x)
void libis_cvec_conj_cvec(int n, cmulti **y, cmulti **x);                     // y=conj(x)
void libis_cvec_absc_cvec(int n, cmulti **y, cmulti **x);                     // y=abs(real(x))+i*abs(imag(x))
void libis_cvec_intfloor_cvec(int n, cmulti **y, cmulti **x);                 // y=floor(x)
void libis_cvec_intceil_cvec (int n, cmulti **y, cmulti **x);                 // y=ceil(x)
void libis_cvec_intround_cvec(int n, cmulti **y, cmulti **x);                 // y=round(x)
void libis_cvec_inttrunc_cvec(int n, cmulti **y, cmulti **x);                 // y=trunc(x)
void libis_cvec_trunc10_cvec(int n, cmulti **y, cmulti **x, int digits);      // y=trunc10(x,digits)
void libis_cvec_trunc2_cvec(int n, cmulti **y, cmulti **x, int digits);       // y=trunc2(x,digits)
void libis_cvec_trunc10_cvec_dvec(int n, cmulti **y, cmulti **x, double *digits); // y=trunc10(x,digits)
void libis_cvec_trunc2_cvec_dvec (int n, cmulti **y, cmulti **x, double *digits); // y=trunc2(x,digits)
void libis_cvec_neg_cvec(int n, cmulti **y, cmulti **x);                      // y=-x
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cvec_pow2_cvec(int n, cmulti **y, cmulti **x);                     // y=x^2
#endif
void libis_rvec_log2_abs_cvec(int n, rmulti **y, cmulti **x);                 // y=log2(abs(x))
void libis_cvec_normalize_cvec(int n, cmulti **y, cmulti **x);                // y=x/sqrt(x'*x)
void libis_cvec_normalize_sgn_cvec(int n, cmulti **y, cmulti **x);            // y=x/sqrt(x'*x)
void libis_csum_cvec(cmulti *value, int n, cmulti **x);                           // y=sum(x)
void libis_caverage_cvec(cmulti *value, int n, cmulti **x);                       // y=sum(x)/n
void libis_rsum_abs_cvec(rmulti *value, int n, cmulti **x);                       // y=sum(abs(x))
void libis_rsum_pow2_abs_cvec(rmulti *value, int n, cmulti **x);                  // y=sum(abs(x)^2)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rnorm1_cvec(rmulti *y, int n, cmulti **x);                         // y=sum(abs(x))
#endif
void libis_rnorm2_cvec(rmulti *value, int n, cmulti **x);                         // y=sqrt(sum(abs(x)^2))
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rnorm_max_cvec(rmulti *y, int n, cmulti **x);                      // y=max(abs(x))
#endif
void libis_cmax_cvec(cmulti *value, int n, cmulti **x);                           // y=max(x)
void libis_cmin_cvec(cmulti *value, int n, cmulti **x);                           // y=min(x)
void libis_rmax_abs_cvec(rmulti *value, int n, cmulti **x);                       // y=max(abs(x))
void libis_rmin_abs_cvec(rmulti *value, int n, cmulti **x);                       // y=min(abs(x))
void libis_rmax_abs_cvec_index(rmulti *value, int n, cmulti **x, int *I);         // y=max(abs(x))
void libis_rmin_abs_cvec_index(rmulti *value, int n, cmulti **x, int *I);         // y=min(abs(x))
void libis_rmax_absc_cvec(rmulti *value, int n, cmulti **x);                  // y=max(real(absc(x)),imag(absc(x)))
void libis_cvec_mul_2exp_cvec(int n, cmulti **y, cmulti **x, int pr, int pi); // y=x*2^p
void libis_cvec_div_2exp_cvec(int n, cmulti **y, cmulti **x, int pr, int pi); // y=x/2^p
void libis_cvec_sqrt_cvec(int n, cmulti **y, cmulti **x);                     // y=sqrt(x)
void libis_cvec_sqrt_rvec(int n, cmulti **y, rmulti **x);                     // y=sqrt(x)
void libis_cvec_exp_cvec(int n, cmulti **y, cmulti **x);                      // y=exp(x)
void libis_cvec_exp_rvec(int n, cmulti **y, rmulti **x);                      // y=exp(x)
void libis_cvec_log_cvec(int n, cmulti **y, cmulti **x);                      // y=log(x)
void libis_cvec_log_rvec(int n, cmulti **y, rmulti **x);                      // y=log(x)
void libis_cvec_log10_cvec(int n, cmulti **y, cmulti **x);                    // y=log10(x)
void libis_cvec_log10_rvec(int n, cmulti **y, rmulti **x);                    // y=log10(x)
void libis_cvec_log2_cvec(int n, cmulti **y, cmulti **x);                     // y=log2(x)
void libis_cvec_log2_rvec(int n, cmulti **y, rmulti **x);                     // y=log2(x)

/*
 * z=f(x,y)
 */
// z=x+y
void libis_cvec_add_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y);
void libis_cvec_add_cvec_rvec(int n, cmulti **z, cmulti **x, rmulti **y);
void libis_cvec_add_rvec_cvec(int n, cmulti **z, rmulti **x, cmulti **y);
void libis_cvec_add_cvec_zvec(int n, cmulti **z, cmulti **x, dcomplex *y);
void libis_cvec_add_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti **y);
void libis_cvec_add_cvec_dvec(int n, cmulti **z, cmulti **x, double *y);
void libis_cvec_add_dvec_cvec(int n, cmulti **z, double *x, cmulti **y);
void libis_cvec_add_rvec_zvec(int n, cmulti **z, rmulti **x, dcomplex *y);
void libis_cvec_add_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti **y);
void libis_cvec_add_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y);
void libis_cvec_add_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y);
void libis_cvec_add_rvec_cscalar(int n, cmulti **z, rmulti **x, cmulti *y);
void libis_cvec_add_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y);
void libis_cvec_add_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti *y);
void libis_cvec_add_cvec_dscalar(int n, cmulti **z, cmulti **x, double y);
void libis_cvec_add_dvec_cscalar(int n, cmulti **z, double *x, cmulti *y);
void libis_cvec_add_rvec_zscalar(int n, cmulti **z, rmulti **x, dcomplex y);
void libis_cvec_add_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti *y);
void libis_cvec_add_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y);
void libis_cvec_add_cscalar_rvec(int n, cmulti **z, cmulti *x, rmulti **y);
void libis_cvec_add_rscalar_cvec(int n, cmulti **z, rmulti *x, cmulti **y);
void libis_cvec_add_cscalar_zvec(int n, cmulti **z, cmulti *x, dcomplex *y);
void libis_cvec_add_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y);
void libis_cvec_add_cscalar_dvec(int n, cmulti **z, cmulti *x, double *y);
void libis_cvec_add_dscalar_cvec(int n, cmulti **z, double x, cmulti **y);
void libis_cvec_add_rscalar_zvec(int n, cmulti **z, rmulti *x, dcomplex *y);
void libis_cvec_add_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti **y);
// z=x-y
void libis_cvec_sub_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y);
void libis_cvec_sub_cvec_rvec(int n, cmulti **z, cmulti **x, rmulti **y);
void libis_cvec_sub_rvec_cvec(int n, cmulti **z, rmulti **x, cmulti **y);
void libis_cvec_sub_cvec_zvec(int n, cmulti **z, cmulti **x, dcomplex *y);
void libis_cvec_sub_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti **y);
void libis_cvec_sub_cvec_dvec(int n, cmulti **z, cmulti **x, double *y);
void libis_cvec_sub_dvec_cvec(int n, cmulti **z, double *x, cmulti **y);
void libis_cvec_sub_rvec_zvec(int n, cmulti **z, rmulti **x, dcomplex *y);
void libis_cvec_sub_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti **y);
void libis_cvec_sub_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y);
void libis_cvec_sub_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y);
void libis_cvec_sub_rvec_cscalar(int n, cmulti **z, rmulti **x, cmulti *y);
void libis_cvec_sub_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y);
void libis_cvec_sub_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti *y);
void libis_cvec_sub_cvec_dscalar(int n, cmulti **z, cmulti **x, double y);
void libis_cvec_sub_dvec_cscalar(int n, cmulti **z, double *x, cmulti *y);
void libis_cvec_sub_rvec_zscalar(int n, cmulti **z, rmulti **x, dcomplex y);
void libis_cvec_sub_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti *y);
void libis_cvec_sub_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y);
void libis_cvec_sub_cscalar_rvec(int n, cmulti **z, cmulti *x, rmulti **y);
void libis_cvec_sub_rscalar_cvec(int n, cmulti **z, rmulti *x, cmulti **y);
void libis_cvec_sub_cscalar_zvec(int n, cmulti **z, cmulti *x, dcomplex *y);
void libis_cvec_sub_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y);
void libis_cvec_sub_cscalar_dvec(int n, cmulti **z, cmulti *x, double *y);
void libis_cvec_sub_dscalar_cvec(int n, cmulti **z, double x, cmulti **y);
void libis_cvec_sub_rscalar_zvec(int n, cmulti **z, rmulti *x, dcomplex *y);
void libis_cvec_sub_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti **y);
// z=x*y
void libis_cvec_mul_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y);
void libis_cvec_mul_cvec_rvec(int n, cmulti **z, cmulti **x, rmulti **y);
void libis_cvec_mul_rvec_cvec(int n, cmulti **z, rmulti **x, cmulti **y);
void libis_cvec_mul_cvec_zvec(int n, cmulti **z, cmulti **x, dcomplex *y);
void libis_cvec_mul_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti **y);
void libis_cvec_mul_cvec_dvec(int n, cmulti **z, cmulti **x, double *y);
void libis_cvec_mul_dvec_cvec(int n, cmulti **z, double *x, cmulti **y);
void libis_cvec_mul_rvec_zvec(int n, cmulti **z, rmulti **x, dcomplex *y);
void libis_cvec_mul_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti **y);
void libis_cvec_mul_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y);
void libis_cvec_mul_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y);
void libis_cvec_mul_rvec_cscalar(int n, cmulti **z, rmulti **x, cmulti *y);
void libis_cvec_mul_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y);
void libis_cvec_mul_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti *y);
void libis_cvec_mul_cvec_dscalar(int n, cmulti **z, cmulti **x, double y);
void libis_cvec_mul_dvec_cscalar(int n, cmulti **z, double *x, cmulti *y);
void libis_cvec_mul_rvec_zscalar(int n, cmulti **z, rmulti **x, dcomplex y);
void libis_cvec_mul_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti *y);
void libis_cvec_mul_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y);
void libis_cvec_mul_cscalar_rvec(int n, cmulti **z, cmulti *x, rmulti **y);
void libis_cvec_mul_rscalar_cvec(int n, cmulti **z, rmulti *x, cmulti **y);
void libis_cvec_mul_cscalar_zvec(int n, cmulti **z, cmulti *x, dcomplex *y);
void libis_cvec_mul_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y);
void libis_cvec_mul_cscalar_dvec(int n, cmulti **z, cmulti *x, double *y);
void libis_cvec_mul_dscalar_cvec(int n, cmulti **z, double x, cmulti **y);
void libis_cvec_mul_rscalar_zvec(int n, cmulti **z, rmulti *x, dcomplex *y);
void libis_cvec_mul_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti **y);
// z=x/y
void libis_cvec_div_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y);
void libis_cvec_div_cvec_rvec(int n, cmulti **z, cmulti **x, rmulti **y);
void libis_cvec_div_rvec_cvec(int n, cmulti **z, rmulti **x, cmulti **y);
void libis_cvec_div_cvec_zvec(int n, cmulti **z, cmulti **x, dcomplex *y);
void libis_cvec_div_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti **y);
void libis_cvec_div_cvec_dvec(int n, cmulti **z, cmulti **x, double *y);
void libis_cvec_div_dvec_cvec(int n, cmulti **z, double *x, cmulti **y);
void libis_cvec_div_rvec_zvec(int n, cmulti **z, rmulti **x, dcomplex *y);
void libis_cvec_div_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti **y);
void libis_cvec_div_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y);
void libis_cvec_div_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y);
void libis_cvec_div_rvec_cscalar(int n, cmulti **z, rmulti **x, cmulti *y);
void libis_cvec_div_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y);
void libis_cvec_div_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti *y);
void libis_cvec_div_cvec_dscalar(int n, cmulti **z, cmulti **x, double y);
void libis_cvec_div_dvec_cscalar(int n, cmulti **z, double *x, cmulti *y);
void libis_cvec_div_rvec_zscalar(int n, cmulti **z, rmulti **x, dcomplex y);
void libis_cvec_div_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti *y);
void libis_cvec_div_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y);
void libis_cvec_div_cscalar_rvec(int n, cmulti **z, cmulti *x, rmulti **y);
void libis_cvec_div_rscalar_cvec(int n, cmulti **z, rmulti *x, cmulti **y);
void libis_cvec_div_cscalar_zvec(int n, cmulti **z, cmulti *x, dcomplex *y);
void libis_cvec_div_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y);
void libis_cvec_div_cscalar_dvec(int n, cmulti **z, cmulti *x, double *y);
void libis_cvec_div_dscalar_cvec(int n, cmulti **z, double x, cmulti **y);
void libis_cvec_div_rscalar_zvec(int n, cmulti **z, rmulti *x, dcomplex *y);
void libis_cvec_div_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti **y);
// z=x^y
void libis_cvec_pow_cvec_cvec(int n, cmulti **z, cmulti  **x, cmulti  **y);
void libis_cvec_pow_cvec_rvec(int n, cmulti **z, cmulti  **x, rmulti  **y);
void libis_cvec_pow_rvec_cvec(int n, cmulti **z, rmulti  **x, cmulti  **y);
void libis_cvec_pow_rvec_rvec(int n, cmulti **z, rmulti  **x, rmulti  **y);
void libis_cvec_pow_cvec_zvec(int n, cmulti **z, cmulti  **x, dcomplex *y);
void libis_cvec_pow_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti  **y);
void libis_cvec_pow_cvec_dvec(int n, cmulti **z, cmulti  **x, double   *y);
void libis_cvec_pow_dvec_cvec(int n, cmulti **z, double   *x, cmulti  **y);
void libis_cvec_pow_rvec_zvec(int n, cmulti **z, rmulti  **x, dcomplex *y);
void libis_cvec_pow_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti  **y);
void libis_cvec_pow_cvec_iscalar(int n, cmulti **z, cmulti  **x, int      y);
void libis_cvec_pow_cvec_cscalar(int n, cmulti **z, cmulti  **x, cmulti  *y);
void libis_cvec_pow_cvec_rscalar(int n, cmulti **z, cmulti  **x, rmulti  *y);
void libis_cvec_pow_rvec_cscalar(int n, cmulti **z, rmulti  **x, cmulti  *y);
void libis_cvec_pow_rvec_rscalar(int n, cmulti **z, rmulti  **x, rmulti  *y);
void libis_cvec_pow_cvec_zscalar(int n, cmulti **z, cmulti  **x, dcomplex y);
void libis_cvec_pow_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti  *y);
void libis_cvec_pow_cvec_dscalar(int n, cmulti **z, cmulti  **x, double   y);
void libis_cvec_pow_dvec_cscalar(int n, cmulti **z, double   *x, cmulti  *y);
void libis_cvec_pow_rvec_zscalar(int n, cmulti **z, rmulti  **x, dcomplex y);
void libis_cvec_pow_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti  *y);
void libis_cvec_pow_cscalar_cvec(int n, cmulti **z, cmulti  *x, cmulti  **y);
void libis_cvec_pow_cscalar_rvec(int n, cmulti **z, cmulti  *x, rmulti  **y);
void libis_cvec_pow_rscalar_cvec(int n, cmulti **z, rmulti  *x, cmulti  **y);
void libis_cvec_pow_rscalar_rvec(int n, cmulti **z, rmulti  *x, rmulti  **y);
void libis_cvec_pow_cscalar_zvec(int n, cmulti **z, cmulti  *x, dcomplex *y);
void libis_cvec_pow_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti  **y);
void libis_cvec_pow_cscalar_dvec(int n, cmulti **z, cmulti  *x, double   *y);
void libis_cvec_pow_dscalar_cvec(int n, cmulti **z, double   x, cmulti  **y);
void libis_cvec_pow_rscalar_zvec(int n, cmulti **z, rmulti  *x, dcomplex *y);
void libis_cvec_pow_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti  **y);
// z=abs(x-y)
void libis_rvec_abs_sub_cvec_cvec(int n, rmulti **z, cmulti **x, cmulti **y);
void libis_rvec_abs_sub_cvec_cscalar(int n, rmulti **z, cmulti **x, cmulti *y);
void libis_rvec_abs_sub_cvec_rscalar(int n, rmulti **z, cmulti **x, rmulti *y);
// z=sum(abs(x-y))
void libis_rsum_abs_sub_cvec_cvec(rmulti *value, int n, cmulti **x, cmulti **y);
// z=max(abs(x-y))
void libis_rmax_abs_sub_cvec_cvec(rmulti *value, int n, cmulti **x, cmulti **y);
// z=max(abs(x-y)^2)
void libis_rmax_pow2_abs_sub_cvec_cvec(rmulti *value, int n, cmulti **x, cmulti **y);
// z=x'*y
void libis_cinnprod_cvec_cvec(cmulti *value, int n, cmulti **x, cmulti **y);
// z=x'*y/\sqrt(x'*x)/sqrt(y'*y)
void libis_cdcos_cvec_cvec(cmulti *value, int n, cmulti **x, cmulti **y);
// z=abs(x'*y)/\sqrt(x'*x)/sqrt(y'*y)
void libis_rdcos_abs_cvec_cvec(rmulti *value, int n, cmulti **x, cmulti **y);
// theta=acos(abs(x'*y)/\sqrt(x'*x)/sqrt(y'*y))
void libis_rangle_cvec_cvec(rmulti *theta, int n, cmulti **x, cmulti **y);
// theta=(180/PI)*acos(abs(x'*y)/\sqrt(x'*x)/sqrt(y'*y))
void libis_rdeg_angle_cvec_cvec(rmulti *theta, int n, cmulti **x, cmulti **y);
// z=max(abs(x)/abs(y))
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rmax_div_abs_cvec_cvec(rmulti *z, int n, cmulti **x, cmulti **y);
#endif
// z=max2(x,y)
void libis_cvec_max2_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y);
void libis_cvec_max2_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y);
// z=min2(x,y)
void libis_cvec_min2_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y);
void libis_cvec_min2_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y);


/*
 * y=y+f(x)
 */
void libis_cvec_orthogonalize(int n, cmulti **y, cmulti **x); // y=y-(x'*y)*x where x'*x=1

/*
 * z=z+f(x,y)
 */
// z=z+x*y
void libis_cvec_add_mul_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y);
void libis_cvec_add_mul_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y);
void libis_cvec_add_mul_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y);
void libis_cvec_add_mul_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y);
void libis_cvec_add_mul_cvec_dscalar(int n, cmulti **z, cmulti **x, double y);
// z=z-x.*y
void libis_cvec_sub_mul_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y);
void libis_cvec_sub_mul_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y);
void libis_cvec_sub_mul_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y);
void libis_cvec_sub_mul_cvec_dscalar(int n, cmulti **z, cmulti **x, double y);
// z=z+conj(x)*y
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cvec_add_dot_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y);
#endif
void libis_cvec_add_dot_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y);
void libis_cvec_add_dot_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y);
void libis_cvec_add_dot_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y);
void libis_cvec_add_dot_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y);
// z=z-conj(x)*y
void libis_cvec_sub_dot_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y);
void libis_cvec_sub_dot_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y);
void libis_cvec_sub_dot_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y);
void libis_cvec_sub_dot_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y);
void libis_cvec_sub_dot_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y);

/*
 * compare
 */
int libis_cvec_cmp(int n, cmulti **x, int m, cmulti **y); // X<=>Y
int libis_cvec_eq(int n, cmulti **x, cmulti **y);         // X==Y
int libis_cvec_gt(int n, cmulti **x, cmulti **y);         // X>Y
int libis_cvec_ge(int n, cmulti **x, cmulti **y);         // X>=Y
int libis_cvec_lt(int n, cmulti **x, cmulti **y);         // X<Y
int libis_cvec_le(int n, cmulti **x, cmulti **y);         // X<=Y
int libis_cvec_eqc(int n, cmulti **x, cmulti **y);        // X==Y
int libis_cvec_gtc(int n, cmulti **x, cmulti **y);        // X>Y
int libis_cvec_gec(int n, cmulti **x, cmulti **y);        // X>=Y
int libis_cvec_ltc(int n, cmulti **x, cmulti **y);        // X<Y
int libis_cvec_lec(int n, cmulti **x, cmulti **y);        // X<=Y
// z=cmp(x,y)
void libis_eq_cvec_cvec(int n, int *z, cmulti **x, cmulti **y);  // z=(x==y)
void libis_eq_cvec_rvec(int n, int *z, cmulti **x, rmulti **y);  // z=(x==y)
void libis_eq_rvec_cvec(int n, int *z, rmulti **x, cmulti **y);  // z=(x==y)
void libis_eq_cvec_zvec(int n, int *z, cmulti **x, dcomplex *y); // z=(x==y
void libis_eq_zvec_cvec(int n, int *z, dcomplex *x, cmulti **y); // z=(x==y)
void libis_eq_cvec_dvec(int n, int *z, cmulti **x, double *y);   // z=(x==y)
void libis_eq_dvec_cvec(int n, int *z, double *x, cmulti **y);   // z=(x==y)
void libis_ne_cvec_cvec(int n, int *z, cmulti **x, cmulti **y);  // z=(x!=y)
void libis_ne_cvec_rvec(int n, int *z, cmulti **x, rmulti **y);  // z=(x!=y)
void libis_ne_rvec_cvec(int n, int *z, rmulti **x, cmulti **y);  // z=(x!=y)
void libis_ne_cvec_zvec(int n, int *z, cmulti **x, dcomplex *y); // z=(x!=y)
void libis_ne_zvec_cvec(int n, int *z, dcomplex *x, cmulti **y); // z=(x!=y)
void libis_ne_cvec_dvec(int n, int *z, cmulti **x, double *y);   // z=(x!=y)
void libis_ne_dvec_cvec(int n, int *z, double *x, cmulti **y);   // z=(x!=y)
void libis_gt_cvec_cvec(int n, int *z, cmulti **x, cmulti **y);  // z=(x> y)
void libis_gt_cvec_rvec(int n, int *z, cmulti **x, rmulti **y);  // z=(x> y)
void libis_gt_rvec_cvec(int n, int *z, rmulti **x, cmulti **y);  // z=(x> y)
void libis_gt_cvec_zvec(int n, int *z, cmulti **x, dcomplex *y); // z=(x> y)
void libis_gt_zvec_cvec(int n, int *z, dcomplex *x, cmulti **y); // z=(x> y)
void libis_gt_cvec_dvec(int n, int *z, cmulti **x, double *y);   // z=(x> y)
void libis_gt_dvec_cvec(int n, int *z, double *x, cmulti **y);   // z=(x> y)
void libis_ge_cvec_cvec(int n, int *z, cmulti **x, cmulti **y);  // z=(x>=y)
void libis_ge_cvec_rvec(int n, int *z, cmulti **x, rmulti **y);  // z=(x>=y)
void libis_ge_rvec_cvec(int n, int *z, rmulti **x, cmulti **y);  // z=(x>=y)
void libis_ge_cvec_zvec(int n, int *z, cmulti **x, dcomplex *y); // z=(x>=y)
void libis_ge_zvec_cvec(int n, int *z, dcomplex *x, cmulti **y); // z=(x>=y)
void libis_ge_cvec_dvec(int n, int *z, cmulti **x, double *y);   // z=(x>=y)
void libis_ge_dvec_cvec(int n, int *z, double *x, cmulti **y);   // z=(x>=y)
void libis_lt_cvec_cvec(int n, int *z, cmulti **x, cmulti **y);  // z=(x< y)
void libis_lt_cvec_rvec(int n, int *z, cmulti **x, rmulti **y);  // z=(x< y)
void libis_lt_rvec_cvec(int n, int *z, rmulti **x, cmulti **y);  // z=(x< y)
void libis_lt_cvec_zvec(int n, int *z, cmulti **x, dcomplex *y); // z=(x< y)
void libis_lt_zvec_cvec(int n, int *z, dcomplex *x, cmulti **y); // z=(x< y)
void libis_lt_cvec_dvec(int n, int *z, cmulti **x, double *y);   // z=(x< y)
void libis_lt_dvec_cvec(int n, int *z, double *x, cmulti **y);   // z=(x< y)
void libis_le_cvec_cvec(int n, int *z, cmulti **x, cmulti **y);  // z=(x<=y)
void libis_le_cvec_rvec(int n, int *z, cmulti **x, rmulti **y);  // z=(x<=y)
void libis_le_rvec_cvec(int n, int *z, rmulti **x, cmulti **y);  // z=(x<=y)
void libis_le_cvec_zvec(int n, int *z, cmulti **x, dcomplex *y); // z=(x<=y)
void libis_le_zvec_cvec(int n, int *z, dcomplex *x, cmulti **y); // z=(x<=y)
void libis_le_cvec_dvec(int n, int *z, cmulti **x, double *y);   // z=(x<=y)
void libis_le_dvec_cvec(int n, int *z, double *x, cmulti **y);   // z=(x<=y)
void libis_eq_cvec_cscalar(int n, int *z, cmulti **x, cmulti *y);  // z=(x==y)
void libis_eq_cvec_rscalar(int n, int *z, cmulti **x, rmulti *y);  // z=(x==y)
void libis_eq_rvec_cscalar(int n, int *z, rmulti **x, cmulti *y);  // z=(x==y)
void libis_eq_cvec_zscalar(int n, int *z, cmulti **x, dcomplex y); // z=(x==y
void libis_eq_zvec_cscalar(int n, int *z, dcomplex *x, cmulti *y); // z=(x==y)
void libis_eq_cvec_dscalar(int n, int *z, cmulti **x, double y);   // z=(x==y)
void libis_eq_dvec_cscalar(int n, int *z, double *x, cmulti *y);   // z=(x==y)
void libis_ne_cvec_cscalar(int n, int *z, cmulti **x, cmulti *y);  // z=(x!=y)
void libis_ne_cvec_rscalar(int n, int *z, cmulti **x, rmulti *y);  // z=(x!=y)
void libis_ne_rvec_cscalar(int n, int *z, rmulti **x, cmulti *y);  // z=(x!=y)
void libis_ne_cvec_zscalar(int n, int *z, cmulti **x, dcomplex y); // z=(x!=y)
void libis_ne_zvec_cscalar(int n, int *z, dcomplex *x, cmulti *y); // z=(x!=y)
void libis_ne_cvec_dscalar(int n, int *z, cmulti **x, double y);   // z=(x!=y)
void libis_ne_dvec_cscalar(int n, int *z, double *x, cmulti *y);   // z=(x!=y)
void libis_gt_cvec_cscalar(int n, int *z, cmulti **x, cmulti *y);  // z=(x> y)
void libis_gt_cvec_rscalar(int n, int *z, cmulti **x, rmulti *y);  // z=(x> y)
void libis_gt_rvec_cscalar(int n, int *z, rmulti **x, cmulti *y);  // z=(x> y)
void libis_gt_cvec_zscalar(int n, int *z, cmulti **x, dcomplex y); // z=(x> y)
void libis_gt_zvec_cscalar(int n, int *z, dcomplex *x, cmulti *y); // z=(x> y)
void libis_gt_cvec_dscalar(int n, int *z, cmulti **x, double y);   // z=(x> y)
void libis_gt_dvec_cscalar(int n, int *z, double *x, cmulti *y);   // z=(x> y)
void libis_ge_cvec_cscalar(int n, int *z, cmulti **x, cmulti *y);  // z=(x>=y)
void libis_ge_cvec_rscalar(int n, int *z, cmulti **x, rmulti *y);  // z=(x>=y)
void libis_ge_rvec_cscalar(int n, int *z, rmulti **x, cmulti *y);  // z=(x>=y)
void libis_ge_cvec_zscalar(int n, int *z, cmulti **x, dcomplex y); // z=(x>=y)
void libis_ge_zvec_cscalar(int n, int *z, dcomplex *x, cmulti *y); // z=(x>=y)
void libis_ge_cvec_dscalar(int n, int *z, cmulti **x, double y);   // z=(x>=y)
void libis_ge_dvec_cscalar(int n, int *z, double *x, cmulti *y);   // z=(x>=y)
void libis_lt_cvec_cscalar(int n, int *z, cmulti **x, cmulti *y);  // z=(x< y)
void libis_lt_cvec_rscalar(int n, int *z, cmulti **x, rmulti *y);  // z=(x< y)
void libis_lt_rvec_cscalar(int n, int *z, rmulti **x, cmulti *y);  // z=(x< y)
void libis_lt_cvec_zscalar(int n, int *z, cmulti **x, dcomplex y); // z=(x< y)
void libis_lt_zvec_cscalar(int n, int *z, dcomplex *x, cmulti *y); // z=(x< y)
void libis_lt_cvec_dscalar(int n, int *z, cmulti **x, double y);   // z=(x< y)
void libis_lt_dvec_cscalar(int n, int *z, double *x, cmulti *y);   // z=(x< y)
void libis_le_cvec_cscalar(int n, int *z, cmulti **x, cmulti *y);  // z=(x<=y)
void libis_le_cvec_rscalar(int n, int *z, cmulti **x, rmulti *y);  // z=(x<=y)
void libis_le_rvec_cscalar(int n, int *z, rmulti **x, cmulti *y);  // z=(x<=y)
void libis_le_cvec_zscalar(int n, int *z, cmulti **x, dcomplex y); // z=(x<=y)
void libis_le_zvec_cscalar(int n, int *z, dcomplex *x, cmulti *y); // z=(x<=y)
void libis_le_cvec_dscalar(int n, int *z, cmulti **x, double y);   // z=(x<=y)
void libis_le_dvec_cscalar(int n, int *z, double *x, cmulti *y);   // z=(x<=y)

/*
 * 作業中：cmat.cに移動する
 */
// y=A*x
void libis_cvec_mul_cmat_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x);
// y=y+A*x
void libis_cvec_add_mul_cmat_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x);
// y=y-A*x
void libis_cvec_sub_mul_cmat_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x);
// y=A^T*x
void libis_cvec_mul_cmat_t_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x);
// y=y+A^T*x
void libis_cvec_add_mul_cmat_t_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x);
// y=y-A^T*x
void libis_cvec_sub_mul_cmat_t_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x);
// y=A'*x
void libis_cvec_mul_cmat_ct_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x);
// y=y+A'*x
void libis_cvec_add_mul_cmat_ct_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x);
// y=y-A'*x
void libis_cvec_sub_mul_cmat_ct_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x);


void libis_cvec_sub_mul_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y);
#endif
