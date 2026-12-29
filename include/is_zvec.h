/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_ZVEC_H
#define IS_ZVEC_H

#include<is_dcomplex.h>

/**
 @file  is_zvec.h
 @brief 倍精度複素数型dcomplexのベクトルに関する関数の宣言
 */

/*
 * allocation
 */
dcomplex *libis_zvec_allocate(int n);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex *zvec_allocate_clone_zvec(int n, dcomplex *y);
dcomplex *zvec_allocate_clone_dvec(int n, double *y);
#endif
dcomplex* libis_zvec_free(dcomplex *x);

/*
 * I/O
 */
void libis_zvec_print(int n, dcomplex *x, char *name, char format, int digits);
void libis_zvec_save(int n, dcomplex *x, int offset, char* fmt, ...);
void libis_zvec_save_cplane(int n, dcomplex *x, char* fmt, ...);
void libis_zvec_save_cplane_label(int n, dcomplex *x, int offset, int *label, char* fmt, ...);
void libis_zvec_bin_save(int n, dcomplex *x, char* fmt, ...);
dcomplex *libis_zvec_bin_load(int *n, char* fmt, ...);

/*
 * setting
 */
void libis_zvec_set_nan(int n, dcomplex *x);                            // x=nan(n,1)
void libis_zvec_set_inf(int n, dcomplex *x, int rsgn, int isgn);        // x=sgn*inf(n,1)
void libis_zvec_set_zeros(int n, dcomplex *x);                          // x=zeros(n,1)
void libis_zvec_set_ones(int n, dcomplex *x);                           // x=ones(n,1)
void libis_zvec_set_all_z(int n, dcomplex *x, dcomplex a);              // x=ones(n,1)*a
void libis_zvec_set_all_dd(int n, dcomplex *x, double real, double imag); // x=ones(n,1)*a
void libis_zvec_set_all_d(int n, dcomplex *x, double a);                // x=ones(n,1)*a
void libis_zvec_set_unit(int n, dcomplex *x, int k);                    // x=zeros(n,1); x[k]=1
void libis_zvec_set_grid(int n, dcomplex *x);                           // x=0:(n-1)
void libis_zvec_set_rand(int n, dcomplex *x, double a, double b);       // x=rand(n,1)*a+b

/*
 * casting
 */
void libis_zvec_set_zvec(int n, dcomplex *y, dcomplex *x);                       // dcomplex <- dcomplex
void libis_zvec_set_dvec_dvec(int n, dcomplex *y, double *x_r, double *x_i);       // dcomplex <- (double,double)
void libis_zvec_set_dvec(int n, dcomplex *y, double *x);                         // dcomplex <- double
void libis_zvec_get_dvec(int n, double *y, dcomplex *x);                         // dcomplex -> double
void libis_dvec_set_zvec(int n, double *y, dcomplex *x);                         // dcomplex -> double
void libis_zvec_set_ivec(int n, dcomplex *y, int *x);                            // dcomplex <- int
void libis_zvec_get_ivec(int n, int *y, dcomplex *x);                            // dcomplex -> int
void libis_ivec_set_zvec(int n, int *y, dcomplex *x);                            // dcomplex -> int
void libis_zvec_get_svec(int n, char **y, dcomplex *x, char format, int digits); // dcomplex -> char
void libis_zvec_set_svec(int n, dcomplex *y, char **x);                          // dcomplex <- char

/*
 * convert itself
 */
void libis_zvec_swap(int n, dcomplex *x, dcomplex *y);  // x <=> y
void libis_zvec_reverse(int n, dcomplex *x);            // x[0]=x[n-1]; x[1]=x[n-2]; x[2]=x[n-3]; ...
void libis_zvec_swap_at(dcomplex *x, int i, int j);     // x[i] <=> x[j]
void libis_zvec_swap_index(int n, dcomplex *x, int *I); // x[i] <=> x[I[i]]
void libis_zvec_sort(int n, dcomplex *x, int *I);       // sort x as x[0] <= x[1] <= x[2] <= ... <= x[n-1]. If I==NULL, then I is not ussed. If I!=NULL, then I is stored with sorted indexes.
void libis_zvec_quick_sort(int n, dcomplex *x, int *I, int left, int right); // Don't call this function directly!
void libis_zvec_sort_index(int *I, int n, dcomplex *X); // store the list of indexes, x is not destroyed

/*
 * member variables
 */
int libis_zvec_is_finite(int n, dcomplex *x);
int libis_zvec_has_nonfinite(int n, dcomplex *x);
int libis_zvec_has_nan(int n, dcomplex *x);
int libis_zvec_has_inf(int n, dcomplex *x);
int libis_zvec_has_negative_real(int n, dcomplex *x);
int libis_zvec_has_nan_finite(int n, dcomplex *x, dcomplex *y);
int libis_zvec_has_nan_finite_finite(int n, dcomplex *x, dcomplex *y, dcomplex *z);


/*
 * query
 */
void libis_isnan_zvec(int n, int *y, dcomplex *x);
void libis_isinf_zvec(int n, int *y, dcomplex *x);
void libis_isfinite_zvec(int n, int *y, dcomplex *x);
void libis_isnumber_zvec(int n, int *y, dcomplex *x);
void libis_iszero_zvec(int n, int *y, dcomplex *x);
void libis_isreal_zvec(int n, int *y, dcomplex *x);
void libis_ispureimaginary_zvec(int n, int *y, dcomplex *x);
void libis_isimaginary_zvec(int n, int *y, dcomplex *x);

/*
 * y=f(x)
 */
void libis_zvec_get_exp(int n, int *y, dcomplex *x);                       // y=get_exp(x)
void libis_zvec_copy_zvec(int n, dcomplex *y, dcomplex *x);                // y=x
void libis_zvec_copy_zvec_index(int n, dcomplex *Y, dcomplex *X, int *I);  // y=x(I)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void zvec_index_copy_zvec(int n, dcomplex *y, int *I, dcomplex *x);  // y(I)=x
#endif
void libis_dvec_real_zvec(int n, double *y, dcomplex *x);                  // y=real(x)
void libis_dvec_imag_zvec(int n, double *y, dcomplex *x);                  // y=imag(x)
void libis_zvec_conj_zvec(int n, dcomplex *y, dcomplex *x);                // y=conj(x)
void libis_dvec_abs_zvec(int n, double *y, dcomplex *x);                   // y=abs(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void zvec_absc_zvec(int n, dcomplex *y, dcomplex *x);                // y=abs(real(x))+i*abs(imag(x))
void dvec_arg_zvec(int n, double *y, dcomplex *x);                   // y=arg(x)
#endif
void libis_zvec_intfloor_zvec(int n, dcomplex *y, dcomplex *x);            // y=floor(x)
void libis_zvec_intceil_zvec (int n, dcomplex *y, dcomplex *x);            // y=ceil(x)
void libis_zvec_intround_zvec(int n, dcomplex *y, dcomplex *x);            // y=round(x)
void libis_zvec_inttrunc_zvec(int n, dcomplex *y, dcomplex *x);            // y=trunc(x)
void libis_zvec_trunc10_zvec(int n, dcomplex *y, dcomplex *x, int digits); // y=trunc10(x,digits)
void libis_zvec_trunc2_zvec(int n, dcomplex *y, dcomplex *x, int digits);  // y=trunc2(x,digits)
void libis_zvec_neg_zvec(int n, dcomplex *y, dcomplex *x);                 // y=-x
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void zvec_pow2_zvec(int n, dcomplex *y, dcomplex *x);                // y=x^2
void dvec_log2_abs_zvec(int n, double *y, dcomplex *x);              // y=log2(abs(x))
#endif
void libis_zvec_normalize_zvec(int n, dcomplex *y, dcomplex *x);           // y=x/sqrt(x'*x)
void libis_zvec_normalize_sgn_zvec(int n, dcomplex *y, dcomplex *x);       // y=x/sqrt(x'*x) where x[i]/|x[i]|=1, abs(x[i]) is max
dcomplex libis_zsum_zvec(int n, dcomplex *x);                              // y=sum(x)
dcomplex libis_zvec_average(int n, dcomplex *x);
dcomplex libis_zaverage_zvec(int n, dcomplex *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double dsum_abs_zvec(int n, dcomplex *x);                            // y=sum(abs(x))
#endif
double libis_dsum_pow2_abs_zvec(int n, dcomplex *x);                       // y=sum(abs(x)^2)
double libis_dnorm1_zvec(int n, dcomplex *x);                              // y=sum(abs(x))
double libis_dnorm2_zvec(int n, dcomplex *x);                              // y=sqrt(sum(abs(x)^2))
double libis_dnorm_max_zvec(int n, dcomplex *x);                           // y=max(abs(x))
dcomplex libis_zmax_zvec(int n, dcomplex *x);                              // y=max(x)
dcomplex libis_zmin_zvec(int n, dcomplex *x);                              // y=min(x)
double libis_dmax_abs_zvec(int n, dcomplex *x);                            // y=max(abs(x))
double libis_dmin_abs_zvec(int n, dcomplex *x);                            // y=min(abs(x))
double libis_dmax_abs_zvec_index(int n, dcomplex *x, int *I);              // y=max(abs(x)), (*I)=k where k=max{ k | abs(x[k]) } unless I==NULL
double libis_dmin_abs_zvec_index(int n, dcomplex *x, int *I);              // y=min(abs(x)), (*I)=k where k=min{ k | abs(x[k]) } unless I==NULL
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double dmax_max_absc_zvec(int n, dcomplex *x);                       // y=max(real(absc(x)),imag(absc(x)))
#endif
void libis_zvec_sqrt_zvec(int n, dcomplex *y, dcomplex *x);                // y=sqrt(x)
void libis_zvec_sqrt_dvec(int n, dcomplex *y, double *x);                  // y=sqrt(x)
void libis_zvec_exp_zvec(int n, dcomplex *y, dcomplex *x);                 // y=exp(x)
void libis_zvec_exp_dvec(int n, dcomplex *y, double *x);                   // y=exp(x)
void libis_zvec_log_zvec(int n, dcomplex *y, dcomplex *x);                 // y=log(x)
void libis_zvec_log_dvec(int n, dcomplex *y, double *x);                   // y=log(x)
void libis_zvec_log10_zvec(int n, dcomplex *y, dcomplex *x);               // y=log10(x)
void libis_zvec_log10_dvec(int n, dcomplex *y, double *x);                 // y=log10(x)
void libis_zvec_log2_zvec(int n, dcomplex *y, dcomplex *x);                // y=log2(x)
void libis_zvec_log2_dvec(int n, dcomplex *y, double *x);                  // y=log2(x)

/*
 * z=f(x,y)
 */
// z=x+y
void libis_zvec_add_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y);
void libis_zvec_add_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y);
void libis_zvec_add_dvec_zvec(int n, dcomplex *z, double *x, dcomplex *y);
void libis_zvec_add_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y);
void libis_zvec_add_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y);
void libis_zvec_add_dvec_zscalar(int n, dcomplex *z, double *x, dcomplex y);
void libis_zvec_add_zscalar_zvec(int n, dcomplex *z, dcomplex x, dcomplex *y);
void libis_zvec_add_zscalar_dvec(int n, dcomplex *z, dcomplex x, double *y);
void libis_zvec_add_dscalar_zvec(int n, dcomplex *z, double x, dcomplex *y);
// z=x-y
void libis_zvec_sub_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y);
void libis_zvec_sub_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y);
void libis_zvec_sub_dvec_zvec(int n, dcomplex *z, double *x, dcomplex *y);
void libis_zvec_sub_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y);
void libis_zvec_sub_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y);
void libis_zvec_sub_dvec_zscalar(int n, dcomplex *z, double *x, dcomplex y);
void libis_zvec_sub_zscalar_zvec(int n, dcomplex *z, dcomplex x, dcomplex *y);
void libis_zvec_sub_zscalar_dvec(int n, dcomplex *z, dcomplex x, double *y);
void libis_zvec_sub_dscalar_zvec(int n, dcomplex *z, double x, dcomplex *y);
// z=x*y
void libis_zvec_mul_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y);
void libis_zvec_mul_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y);
void libis_zvec_mul_dvec_zvec(int n, dcomplex *z, double *x, dcomplex *y);
void libis_zvec_mul_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y);
void libis_zvec_mul_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y);
void libis_zvec_mul_dvec_zscalar(int n, dcomplex *z, double *x, dcomplex y);
void libis_zvec_mul_zscalar_zvec(int n, dcomplex *z, dcomplex x, dcomplex *y);
void libis_zvec_mul_zscalar_dvec(int n, dcomplex *z, dcomplex x, double *y);
void libis_zvec_mul_dscalar_zvec(int n, dcomplex *z, double x, dcomplex *y);
// z=x/y
void libis_zvec_div_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y);
void libis_zvec_div_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y);
void libis_zvec_div_dvec_zvec(int n, dcomplex *z, double *x, dcomplex *y);
void libis_zvec_div_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y);
void libis_zvec_div_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y);
void libis_zvec_div_dvec_zscalar(int n, dcomplex *z, double *x, dcomplex y);
void libis_zvec_div_zscalar_zvec(int n, dcomplex *z, dcomplex x, dcomplex *y);
void libis_zvec_div_zscalar_dvec(int n, dcomplex *z, dcomplex x, double *y);
void libis_zvec_div_dscalar_zvec(int n, dcomplex *z, double x, dcomplex *y);
// z=x^y
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void zvec_pow_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y);
void zvec_pow_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y);
void zvec_pow_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y);
void zvec_pow_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y);
void zvec_pow_zvec_iscalar(int n, dcomplex *z, dcomplex *x, int y);
#endif
// z=abs(x-y)
void libis_dvec_abs_sub_zvec_zvec(int n, double *z, dcomplex *x, dcomplex *y);
void libis_dvec_abs_sub_zvec_zscalar(int n, double *z, dcomplex *x, dcomplex y);
// z=sum(abs(x-y))
double libis_dsum_abs_sub_zvec_zvec(int n, dcomplex *x, dcomplex *y);
// z=max(|x-y|)
double libis_dmax_abs_sub_zvec_zvec(int n, dcomplex *x, dcomplex *y);
// z=max(|x-y|^2)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double dmax_pow2_abs_sub_zvec_zvec(int n, dcomplex *x, dcomplex *y);
#endif
// z=x'*y
dcomplex libis_zinnprod_zvec_zvec(int n, dcomplex *x, dcomplex *y);
// z=(x'*y)/\sqrt(x'*x)/sqrt(y'*y)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zdcos_zvec_zvec(int n, dcomplex *x, dcomplex *y);
#endif
// z=abs(x'*y)/\sqrt(x'*x)/sqrt(y'*y)
double libis_ddcos_abs_zvec_zvec(int n, dcomplex *x, dcomplex *y);
// z=acos(abs(x'*y)/\sqrt(x'*x)/sqrt(y'*y))
double libis_dangle_zvec_zvec(int n, dcomplex *x, dcomplex *y);
// z=(180/PI)*acos(abs(x'*y)/\sqrt(x'*x)/sqrt(y'*y))
double libis_ddeg_angle_zvec_zvec(int n, dcomplex *x, dcomplex *y);
// z=max(abs(x)/abs(y))
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double dmax_div_abs_zvec_zvec(int n, dcomplex *x, dcomplex *y);
#endif
// z=max2(x,y)
void libis_zvec_max2_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y);
// z=min2(x,y)
void libis_zvec_min2_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y);

/*
 * y=y+f(x)
 */
void libis_zvec_add_mul_zscalar_zvec(int n, dcomplex *y, dcomplex a, dcomplex *x);                    // y=y+a*x
void libis_zvec_sub_mul_zscalar_zvec(int n, dcomplex *y, dcomplex a, dcomplex *x);                    // y=y-a*x
void libis_zvec_orthogonalize(int n, dcomplex *y, dcomplex *x);                             // y=y-(x'*y)*x where x'*x=1

/*
 * compare z=cmp(x,y)
 */
void libis_eq_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y); // x==y
void libis_eq_zvec_dvec(int n, int *z, dcomplex *x, double *y);   // x==y
void libis_eq_dvec_zvec(int n, int *z, double *x, dcomplex *y);   // x==y
void libis_ne_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y); // x!=y
void libis_ne_zvec_dvec(int n, int *z, dcomplex *x, double *y);   // x!=y
void libis_ne_dvec_zvec(int n, int *z, double *x, dcomplex *y);   // x!=y
void libis_gt_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y); // x> y
void libis_gt_zvec_dvec(int n, int *z, dcomplex *x, double *y);   // x> y
void libis_gt_dvec_zvec(int n, int *z, double *x, dcomplex *y);   // x> y
void libis_ge_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y); // x>=y
void libis_ge_zvec_dvec(int n, int *z, dcomplex *x, double *y);   // x>=y
void libis_ge_dvec_zvec(int n, int *z, double *x, dcomplex *y);   // x>=y
void libis_lt_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y); // x< y
void libis_lt_zvec_dvec(int n, int *z, dcomplex *x, double *y);   // x< y
void libis_lt_dvec_zvec(int n, int *z, double *x, dcomplex *y);   // x< y
void libis_le_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y); // x<=y
void libis_le_zvec_dvec(int n, int *z, dcomplex *x, double *y);   // x<=y
void libis_le_dvec_zvec(int n, int *z, double *x, dcomplex *y);   // x<=y
void libis_eq_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y); // x==y
void libis_eq_zvec_dscalar(int n, int *z, dcomplex *x, double y);   // x==y
void libis_eq_dvec_zscalar(int n, int *z, double *x, dcomplex y);   // x==y
void libis_ne_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y); // x!=y
void libis_ne_zvec_dscalar(int n, int *z, dcomplex *x, double y);   // x!=y
void libis_ne_dvec_zscalar(int n, int *z, double *x, dcomplex y);   // x!=y
void libis_gt_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y); // x> y
void libis_gt_zvec_dscalar(int n, int *z, dcomplex *x, double y);   // x> y
void libis_gt_dvec_zscalar(int n, int *z, double *x, dcomplex y);   // x> y
void libis_ge_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y); // x>=y
void libis_ge_zvec_dscalar(int n, int *z, dcomplex *x, double y);   // x>=y
void libis_ge_dvec_zscalar(int n, int *z, double *x, dcomplex y);   // x>=y
void libis_lt_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y); // x< y
void libis_lt_zvec_dscalar(int n, int *z, dcomplex *x, double y);   // x< y
void libis_lt_dvec_zscalar(int n, int *z, double *x, dcomplex y);   // x< y
void libis_le_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y); // x<=y
void libis_le_zvec_dscalar(int n, int *z, dcomplex *x, double y);   // x<=y
void libis_le_dvec_zscalar(int n, int *z, double *x, dcomplex y);   // x<=y


/*
 * 作業中：dmat.cに移動する
 */
void libis_zvec_mul_zmat_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x);        // y=A*x
void libis_zvec_mul_zmat_t_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x);      // y=A^T*x
void libis_zvec_mul_zmat_ct_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x);     // y=A'*x


void libis_zvec_add_mul_zmat_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x);    // y=y+A*x
void libis_zvec_add_mul_zmat_t_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x);  // y=y+A^T*x
void libis_zvec_add_mul_zmat_ct_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x); // y=y+A'*x

void libis_zvec_sub_mul_zmat_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x);    // y=y-A*x
void libis_zvec_sub_mul_zmat_t_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x);  // y=y-A^T*x
void libis_zvec_sub_mul_zmat_ct_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x); // y=y-A'*x


dcomplex libis_zpow_zi(dcomplex x, int n);
#endif
