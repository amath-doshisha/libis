/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef ISYS_IRVEC_H
#define ISYS_IRVEC_H

#include<is_dcomplex.h>
#include<is_rmulti.h>

/**
 @file  is_irvec.h
 @brief 多倍長精度実数型rmultiの機械区間演算のベクトルに関する関数の宣言.
*/

/*
 * I/O
 */
void libis_irvec_print(int n, rmulti **x0, rmulti **x1, char *name, char format, int digits);

/*
 * casting
 */
void libis_irvec_set_zeros(int n, rmulti **y0, rmulti **y1);                                   // [y0,y1]=[0,0]
void libis_irvec_set_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);          // [rmulti,rmulti] <- [rmulti,rmulti]
void libis_irvec_set_idvec(int n, rmulti **y0, rmulti **y1, double *x0, double *x1);            // [rmulti,rmulti] <- [double,double]
void libis_irvec_set_ivec_ivec(int n, rmulti **y0, rmulti **y1, int *x0, int *x1);                  // [rmulti,rmulti] <- [int,int]
void libis_irvec_set_izvec(int n, rmulti **y0, rmulti **y1, dcomplex *x0, dcomplex *x1);        // [rmulti,rmulti] <- [dcomplex,dcomplex]
void libis_rvec_set_irvec(int n, rmulti **y, rmulti **x0, rmulti **x1);                        // [rmulti,rmulti] -> rmulti
void libis_dvec_set_irvec(int n, double *y, rmulti **x0, rmulti **x1);                         // [rmulti,rmulti] -> double
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ivec_set_irvec(int n, int *y, rmulti **x0, rmulti **x);                             // [rmulti,rmulti] -> int
#endif
void libis_zvec_set_irvec(int n, dcomplex *y, rmulti **x0, rmulti **x1);                       // [rmulti,rmulti] -> dcomplex
void libis_irvec_get_rvec(int n, rmulti **y, rmulti **x0, rmulti **x1);                        // [rmulti,rmulti] -> rmulti
void libis_irvec_get_dvec(int n, double *y, rmulti **x0, rmulti **x1);                         // [rmulti,rmulti] -> double
void libis_irvec_get_ivec(int n, int *y, rmulti **x0, rmulti **x1);                             // [rmulti,rmulti] -> int
void libis_irvec_set_svec(int n, rmulti **y0, rmulti **y1, char **x);                          // [rmulti,rmulti] <- char
void libis_irvec_get_svec(int n, char **y, rmulti **x0, rmulti **x1, char format, int digits); // [rmulti,rmulti] -> char


/*
 * query
 */
int libis_irvec_has_nan_finite(int n, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
int libis_irvec_has_nan_finite_finite(int n, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1, rmulti **z0, rmulti **z1);
// y=isnan([x0,x1])
void libis_isnan_irvec(int n, int *y, rmulti **x0, rmulti **x1);
// y=isinf([x0,x1])
void libis_isinf_irvec(int n, int *y, rmulti **x0, rmulti **x1);
// y=isfinite([x0,x1])
void libis_isfinite_irvec(int n, int *y, rmulti **x0, rmulti **x1);

/*
 * y=f(x)
 */
void libis_irvec_get_prec(int n, int *p, rmulti **x0, rmulti **x1);                          // y=get_prec(x)
void libis_irvec_get_mid_sgn(int n, int *p, rmulti **x0, rmulti **x1);                           // y=get_sgn(x)
void libis_irvec_get_mid_exp(int n, int *p, rmulti **x0, rmulti **x1);                           // y=get_exp(x)
void libis_irvec_copy_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);      // y=x
void libis_irvec_abs_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);       // y=abs(x)
void libis_irvec_intfloor_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);  // y=floor(x)
void libis_irvec_intceil_irvec (int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);  // y=ceil(x)
void libis_irvec_intround_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);  // y=round(x)
void libis_irvec_inttrunc_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);  // y=trunc(x)
void libis_irvec_trunc10_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, int digits); // y=trunc10(x,digits)
void libis_irvec_trunc2_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, int digits);  // y=trunc2(x,digits)
void libis_irvec_trunc10_irvec_dvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, double *digits); // y=trunc10(x,digits)
void libis_irvec_trunc2_irvec_dvec (int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, double *digits); // y=trunc2(x,digits)
void libis_irvec_neg_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);       // y=-x
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irvec_pow2_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);      // y=x^2
#endif
void libis_irsum_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);             // y=sum(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void iraverage_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);         // y=sum(x)/n
void irsum_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);         // y=sum(abs(x))
#endif
void libis_irsum_pow2_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);    // y=sum(abs(x)^2)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irnorm1_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);           // y=sum(abs(x))
void irnorm2_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);           // y=sqrt(sum(abs(x)^2))
void irnorm_max_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);        // y=max(abs(x))
#endif
void libis_irmax_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);             // [y0,y1]=max([x0,x1])
void libis_irmin_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);             // [y0,y1]=min([x0,x1])
void libis_irmax_up_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);          // [y0,y1]=[x0,max(x1)]
void libis_irmin_up_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);          // [y0,y1]=[x0,min(x1)]
void libis_irmax_down_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);        // [y0,y1]=[max(x0),x1]
void libis_irmin_down_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);        // [y0,y1]=[min(x0),x1]
void libis_irmax_up_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);      // y=max(abs(x))
void libis_irmin_down_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);    // y=min(abs(x))
void libis_irvec_pm_rvec(int n, rmulti **y0, rmulti **y1, rmulti **x);                      // [y0,y1]=[-abs(x),abs(x)]
void libis_irvec_mid_rad_irvec(int n, rmulti **xc, rmulti **xr, rmulti **x0, rmulti **x1); // mid=(x1+x0)/2, rad=x1-x0
void libis_irvec_mr_irvec(int n, rmulti **mid, rmulti **rad, rmulti **x0, rmulti **x1);      // [m-r,m+r]=[x0,x1]
void libis_rvec_rad_irvec(int n, rmulti **rad, rmulti **x0, rmulti **x1);                    // y=rad([x0,x1])=(x1-x0)/2
void libis_rvec_mid_irvec(int n, rmulti **mid, rmulti **x0, rmulti **x1);                    // y=mid([x0,x1])=(x1+x0)/2
void libis_rvec_mag_irvec(int n, rmulti **mag, rmulti **x0, rmulti **x1);                    // y=mag([x0,x1])=max(abs([x0,x1])
void libis_rvec_mig_irvec(int n, rmulti **mig, rmulti **x0, rmulti **x1);                    // y=mig([x0,x1])=min(abs([x0,x1])
void libis_irvec_sqrt_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);      // [y0,y1]=sqrt([x0,x1])

/*
 * z=f(x,y)
 */
// z=x+y
void libis_irvec_add_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
void libis_irvec_add_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1);
void libis_irvec_add_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1);
void libis_irvec_add_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);
void libis_irvec_add_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1);
void libis_irvec_add_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1);
void libis_irvec_add_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1);
void libis_irvec_add_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1);
void libis_irvec_add_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1);
// z=x-y
void libis_irvec_sub_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
void libis_irvec_sub_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1);
void libis_irvec_sub_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1);
void libis_irvec_sub_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);
void libis_irvec_sub_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1);
void libis_irvec_sub_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1);
void libis_irvec_sub_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1);
void libis_irvec_sub_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1);
void libis_irvec_sub_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1);
// z=x*y
void libis_irvec_mul_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
void libis_irvec_mul_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1);
void libis_irvec_mul_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1);
void libis_irvec_mul_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);
void libis_irvec_mul_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1);
void libis_irvec_mul_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1);
void libis_irvec_mul_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1);
void libis_irvec_mul_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1);
void libis_irvec_mul_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1);
// z=x/y
void libis_irvec_div_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
void libis_irvec_div_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1);
void libis_irvec_div_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1);
void libis_irvec_div_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);
void libis_irvec_div_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1);
void libis_irvec_div_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1);
void libis_irvec_div_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1);
void libis_irvec_div_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1);
void libis_irvec_div_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1);
// [z0,z1]=[x0,z1]+[-abs(y),abs(y)]
void libis_irvec_add_pm_rvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y);
// z=abs(x-y)
void libis_irvec_abs_sub_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irvec_abs_sub_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);
void irvec_abs_sub_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1);
#endif
// z=max2(x,y)
void libis_irvec_max2_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
void libis_irvec_max2_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);
// z=min2(x,y)
void libis_irvec_min2_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
void libis_irvec_min2_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);

/*
 * operations
 */
// y=A*x
void libis_irvec_mul_irmat_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1);
// y=y+A*x
void libis_irvec_add_mul_irmat_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1);
// y=y-A*x
void libis_irvec_sub_mul_irmat_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1);
// y=A'*x
void libis_irvec_mul_irmat_t_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1);
// y=y+A'*x
void libis_irvec_add_mul_irmat_t_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1);
// y=y-A'*x
void libis_irvec_sub_mul_irmat_t_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1);


/*
 * compare z=cmp(x,y)
 */
void libis_eq_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x==y)
void libis_eq_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1); // z=(x==y)
void libis_eq_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1); // z=(x==y)
void libis_eq_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x==y)
void libis_eq_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1); // z=(x==y)
void libis_ne_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x!=y)
void libis_ne_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1); // z=(x!=y)
void libis_ne_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1); // z=(x!=y)
void libis_ne_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x!=y)
void libis_ne_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1); // z=(x!=y)
void libis_gt_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x> y)
void libis_gt_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1); // z=(x> y)
void libis_gt_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1); // z=(x> y)
void libis_gt_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x> y)
void libis_gt_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1); // z=(x> y)
void libis_ge_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x>=y)
void libis_ge_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1); // z=(x>=y)
void libis_ge_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1); // z=(x>=y)
void libis_ge_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x>=y)
void libis_ge_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1); // z=(x>=y)
void libis_lt_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x< y)
void libis_lt_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1); // z=(x< y)
void libis_lt_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1); // z=(x< y)
void libis_lt_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x< y)
void libis_lt_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1); // z=(x< y)
void libis_le_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x<=y)
void libis_le_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1); // z=(x<=y)
void libis_le_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1); // z=(x<=y)
void libis_le_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x<=y)
void libis_le_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti **y0,  rmulti  **y1); // z=(x<=y)
void libis_eq_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x==y)
void libis_eq_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1); // z=(x==y)
void libis_eq_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1); // z=(x==y)
void libis_eq_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1); // z=(x==y)
void libis_eq_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1); // z=(x==y)
void libis_ne_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x!=y)
void libis_ne_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1); // z=(x!=y)
void libis_ne_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1); // z=(x!=y)
void libis_ne_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1); // z=(x!=y)
void libis_ne_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1); // z=(x!=y)
void libis_gt_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x> y)
void libis_gt_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1); // z=(x> y)
void libis_gt_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1); // z=(x> y)
void libis_gt_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1); // z=(x> y)
void libis_gt_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1); // z=(x> y)
void libis_ge_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x>=y)
void libis_ge_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1); // z=(x>=y)
void libis_ge_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1); // z=(x>=y)
void libis_ge_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1); // z=(x>=y)
void libis_ge_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1); // z=(x>=y)
void libis_lt_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x< y)
void libis_lt_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1); // z=(x< y)
void libis_lt_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1); // z=(x< y)
void libis_lt_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1); // z=(x< y)
void libis_lt_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1); // z=(x< y)
void libis_le_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x<=y)
void libis_le_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1); // z=(x<=y)
void libis_le_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1); // z=(x<=y)
void libis_le_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1); // z=(x<=y)
void libis_le_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1); // z=(x<=y)


#endif

