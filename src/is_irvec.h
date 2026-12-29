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
void irvec_print(int n, rmulti **x0, rmulti **x1, char *name, char format, int digits);

/*
 * casting
 */
void irvec_set_zeros(int n, rmulti **y0, rmulti **y1);                                   // [y0,y1]=[0,0]
void irvec_set_rvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);          // [rmulti,rmulti] <- [rmulti,rmulti]
void irvec_set_dvec(int n, rmulti **y0, rmulti **y1, double *x0, double *x1);            // [rmulti,rmulti] <- [double,double]
void irvec_set_ivec(int n, rmulti **y0, rmulti **y1, int *x0, int *x1);                  // [rmulti,rmulti] <- [int,int]
void irvec_set_zvec(int n, rmulti **y0, rmulti **y1, dcomplex *x0, dcomplex *x1);        // [rmulti,rmulti] <- [dcomplex,dcomplex]
void rvec_set_irvec(int n, rmulti **y, rmulti **x0, rmulti **x1);                        // [rmulti,rmulti] -> rmulti
void dvec_set_irvec(int n, double *y, rmulti **x0, rmulti **x1);                         // [rmulti,rmulti] -> double
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ivec_set_irvec(int n, int *y, rmulti **x0, rmulti **x);                             // [rmulti,rmulti] -> int
#endif
void zvec_set_irvec(int n, dcomplex *y, rmulti **x0, rmulti **x1);                       // [rmulti,rmulti] -> dcomplex
void irvec_get_rvec(int n, rmulti **y, rmulti **x0, rmulti **x1);                        // [rmulti,rmulti] -> rmulti
void irvec_get_dvec(int n, double *y, rmulti **x0, rmulti **x1);                         // [rmulti,rmulti] -> double
void irvec_get_ivec(int n, int *y, rmulti **x0, rmulti **x);                             // [rmulti,rmulti] -> int
void irvec_set_svec(int n, rmulti **y0, rmulti **y1, char **x);                          // [rmulti,rmulti] <- char
void irvec_get_svec(int n, char **y, rmulti **x0, rmulti **x1, char format, int digits); // [rmulti,rmulti] -> char


/*
 * query
 */
int irvec_has_nan_finite(int n, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
int irvec_has_nan_finite_finite(int n, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1, rmulti **z0, rmulti **z1);
// y=isnan([x0,x1])
void isnan_irvec(int n, int *y, rmulti **x0, rmulti **x1);
// y=isinf([x0,x1])
void isinf_irvec(int n, int *y, rmulti **x0, rmulti **x1);
// y=isfinite([x0,x1])
void isfinite_irvec(int n, int *y, rmulti **x0, rmulti **x1);

/*
 * y=f(x)
 */
void irvec_get_prec(int n, int *p, rmulti **x0, rmulti **x1);                          // y=get_prec(x)
void irvec_get_sgn(int n, int *p, rmulti **x0, rmulti **x1);                           // y=get_sgn(x)
void irvec_get_exp(int n, int *p, rmulti **x0, rmulti **x1);                           // y=get_exp(x)
void irvec_copy_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);      // y=x
void irvec_abs_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);       // y=abs(x)
void irvec_intfloor_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);  // y=floor(x)
void irvec_intceil_irvec (int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);  // y=ceil(x)
void irvec_intround_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);  // y=round(x)
void irvec_inttrunc_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);  // y=trunc(x)
void irvec_trunc10_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, int digits); // y=trunc10(x,digits)
void irvec_trunc2_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, int digits);  // y=trunc2(x,digits)
void irvec_trunc10_irvec_dvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, double *digits); // y=trunc10(x,digits)
void irvec_trunc2_irvec_dvec (int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, double *digits); // y=trunc2(x,digits)
void irvec_neg_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);       // y=-x
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irvec_pow2_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);      // y=x^2
#endif
void irsum_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);             // y=sum(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void iraverage_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);         // y=sum(x)/n
void irsum_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);         // y=sum(abs(x))
#endif
void irsum_pow2_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);    // y=sum(abs(x)^2)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irnorm1_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);           // y=sum(abs(x))
void irnorm2_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);           // y=sqrt(sum(abs(x)^2))
void irnorm_max_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);        // y=max(abs(x))
#endif
void irmax_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);             // [y0,y1]=max([x0,x1])
void irmin_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);             // [y0,y1]=min([x0,x1])
void irmax_up_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);          // [y0,y1]=[x0,max(x1)]
void irmin_up_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);          // [y0,y1]=[x0,min(x1)]
void irmax_down_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);        // [y0,y1]=[max(x0),x1]
void irmin_down_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);        // [y0,y1]=[min(x0),x1]
void irmax_up_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);      // y=max(abs(x))
void irmin_down_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1);    // y=min(abs(x))
void irvec_pm_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x);                      // [y0,y1]=[-abs(x),abs(x)]
void irvec_mid_rad_irvec(int n, rmulti **mid, rmulti **rad, rmulti **x0, rmulti **x1); // mid=(x1+x0)/2, rad=x1-x0
void irvec_mr_irvec(int n, rmulti **mid, rmulti **rad, rmulti **x0, rmulti **x1);      // [m-r,m+r]=[x0,x1]
void rvec_rad_irvec(int n, rmulti **rad, rmulti **x0, rmulti **x1);                    // y=rad([x0,x1])=(x1-x0)/2
void rvec_mid_irvec(int n, rmulti **mid, rmulti **x0, rmulti **x1);                    // y=mid([x0,x1])=(x1+x0)/2
void rvec_mag_irvec(int n, rmulti **mag, rmulti **x0, rmulti **x1);                    // y=mag([x0,x1])=max(abs([x0,x1])
void rvec_mig_irvec(int n, rmulti **mig, rmulti **x0, rmulti **x1);                    // y=mig([x0,x1])=min(abs([x0,x1])
void irvec_sqrt_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1);      // [y0,y1]=sqrt([x0,x1])

/*
 * z=f(x,y)
 */
// z=x+y
void irvec_add_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
void irvec_add_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1);
void irvec_add_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1);
void irvec_add_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);
void irvec_add_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1);
void irvec_add_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1);
void irvec_add_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1);
void irvec_add_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1);
void irvec_add_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1);
// z=x-y
void irvec_sub_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
void irvec_sub_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1);
void irvec_sub_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1);
void irvec_sub_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);
void irvec_sub_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1);
void irvec_sub_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1);
void irvec_sub_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1);
void irvec_sub_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1);
void irvec_sub_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1);
// z=x*y
void irvec_mul_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
void irvec_mul_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1);
void irvec_mul_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1);
void irvec_mul_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);
void irvec_mul_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1);
void irvec_mul_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1);
void irvec_mul_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1);
void irvec_mul_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1);
void irvec_mul_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1);
// z=x/y
void irvec_div_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
void irvec_div_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1);
void irvec_div_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1);
void irvec_div_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);
void irvec_div_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1);
void irvec_div_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1);
void irvec_div_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1);
void irvec_div_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1);
void irvec_div_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1);
// [z0,z1]=[x0,z1]+[-abs(y),abs(y)]
void irvec_add_pm_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y);
// z=abs(x-y)
void irvec_abs_sub_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irvec_abs_sub_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);
void irvec_abs_sub_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1);
#endif
// z=max2(x,y)
void irvec_max2_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
void irvec_max2_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);
// z=min2(x,y)
void irvec_min2_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1);
void irvec_min2_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1);

/*
 * operations
 */
// y=A*x
void irvec_mul_irmat_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1);
// y=y+A*x
void irvec_add_lintr(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1);
// y=y-A*x
void irvec_sub_lintr(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1);
// y=A'*x
void irvec_lintr_t(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1);
// y=y+A'*x
void irvec_add_lintr_t(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1);
// y=y-A'*x
void irvec_sub_lintr_t(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1);


/*
 * compare z=cmp(x,y)
 */
void eq_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x==y)
void eq_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1); // z=(x==y)
void eq_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1); // z=(x==y)
void eq_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x==y)
void eq_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1); // z=(x==y)
void ne_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x!=y)
void ne_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1); // z=(x!=y)
void ne_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1); // z=(x!=y)
void ne_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x!=y)
void ne_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1); // z=(x!=y)
void gt_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x> y)
void gt_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1); // z=(x> y)
void gt_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1); // z=(x> y)
void gt_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x> y)
void gt_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1); // z=(x> y)
void ge_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x>=y)
void ge_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1); // z=(x>=y)
void ge_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1); // z=(x>=y)
void ge_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x>=y)
void ge_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1); // z=(x>=y)
void lt_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x< y)
void lt_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1); // z=(x< y)
void lt_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1); // z=(x< y)
void lt_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x< y)
void lt_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1); // z=(x< y)
void le_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x<=y)
void le_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1); // z=(x<=y)
void le_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1); // z=(x<=y)
void le_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x<=y)
void le_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti **y0,  rmulti  **y1); // z=(x<=y)
void eq_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x==y)
void eq_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1); // z=(x==y)
void eq_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1); // z=(x==y)
void eq_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1); // z=(x==y)
void eq_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1); // z=(x==y)
void ne_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x!=y)
void ne_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1); // z=(x!=y)
void ne_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1); // z=(x!=y)
void ne_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1); // z=(x!=y)
void ne_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1); // z=(x!=y)
void gt_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x> y)
void gt_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1); // z=(x> y)
void gt_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1); // z=(x> y)
void gt_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1); // z=(x> y)
void gt_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1); // z=(x> y)
void ge_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x>=y)
void ge_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1); // z=(x>=y)
void ge_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1); // z=(x>=y)
void ge_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1); // z=(x>=y)
void ge_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1); // z=(x>=y)
void lt_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x< y)
void lt_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1); // z=(x< y)
void lt_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1); // z=(x< y)
void lt_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1); // z=(x< y)
void lt_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1); // z=(x< y)
void le_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x<=y)
void le_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1); // z=(x<=y)
void le_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1); // z=(x<=y)
void le_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1); // z=(x<=y)
void le_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1); // z=(x<=y)


#endif

