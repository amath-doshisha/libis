/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef ISYS_ICVEC_H
#define ISYS_ICVEC_H

#include<is_dcomplex.h>
#include<is_cmulti.h>

/**
 @file  is_icvec.h
 @brief 多倍長精度複素数型cmultiの機械区間演算のベクトルに関する関数の宣言.
*/

/*
 * I/O
 */
void libis_icvec_print(int n, cmulti **x0, cmulti **x1, char *name, char format, int digits);

/*
 * casting
 */
void libis_icvec_set_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1);                                          // [cmulti,cmulti] <- [cmulti,cmulti]
void libis_icvec_set_irvec_irvec(int n, cmulti **y0, cmulti **y1, rmulti **x0_r, rmulti **x0_i, rmulti **x1_r, rmulti **x1_i);   // [cmulti,cmulti] <- [(rmulti,rmulti),(rmulti,rmulti)]
void libis_icvec_set_cvec_rvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, rmulti **x1);                                     // [cmulti,cmulti] <- [cmulti,rmulti]
void libis_icvec_set_rvec_cvec(int n, cmulti **y0, cmulti **y1, rmulti **x0, cmulti **x1);                                     // [cmulti,cmulti] <- [rmulti,cmulti]
void libis_icvec_set_irvec(int n, cmulti **y0, cmulti **y1, rmulti **x0, rmulti **x1);                                          // [cmulti,cmulti] <- [rmulti,rmulti]
void libis_irvec_set_icvec(int n, rmulti **y0, rmulti **y1, cmulti **x0, cmulti **x1);                                          // [rmulti,rmulti] <- [cmulti,cmulti]
void libis_icvec_set_izvec(int n, cmulti **y0, cmulti **y1, dcomplex *x0, dcomplex *x1);                                        // [cmulti,cmulti] <- [dcomplex,dcomplex]
void libis_icvec_set_idvec(int n, cmulti **y0, cmulti **y1, double *x0, double *x1);                                            // [cmulti,cmulti] <- [double,double]
void libis_icvec_set_ivec(int n, cmulti **y0, cmulti **y1, int *x);                                                            // [cmulti,cmulti] <- [int,int]
void libis_icvec_set_dvec_zvec(int n, cmulti **y0, cmulti **y1, double *x0, dcomplex *x1);                                     // [cmulti,cmulti] <- [double,dcomplex]
void libis_icvec_set_zvec_dvec(int n, cmulti **y0, cmulti **y1, dcomplex *x0, double *x1);                                     // [cmulti,cmulti] <- [dcomplex,double]
void libis_icvec_get_cvec(int n, cmulti **y, cmulti **x0, cmulti **x1);  // [cmulti,cmulti] -> cmulti
void libis_irvec_get_cvec(int n, cmulti **y, rmulti **x0, rmulti **x1);  // [rmulti,rmulti] -> cmulti
void libis_icvec_get_zvec(int n, dcomplex *y, cmulti **x0, cmulti **x1); // [cmulti,cmulti] -> dcomplex
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icvec_get_rvec(int n, rmulti **y, cmulti **x0, cmulti **x1);  // [cmulti,cmulti] -> rmulti
void icvec_get_dvec(int n, double *y, cmulti **x0, cmulti **x1);   // [cmulti,cmulti] -> double
#endif
void libis_icvec_get_ivec(int n, int *y, cmulti **x0, cmulti **x1);      // [cmulti,cmulti] -> int
void libis_cvec_set_icvec(int n, cmulti **y, cmulti **x0, cmulti **x1);  // [cmulti,cmulti] -> cmulti
void libis_cvec_set_irvec(int n, cmulti **y, rmulti **x0, rmulti **x1);  // [rmulti,rmulti] -> cmulti
void libis_zvec_set_icvec(int n, dcomplex *y, cmulti **x0, cmulti **x1); // [cmulti,cmulti] -> dcomplex
void libis_rvec_set_icvec(int n, rmulti **y, cmulti **x0, cmulti **x1);  // [cmulti,cmulti] -> rmulti
void libis_dvec_set_icvec(int n, double *y, cmulti **x0, cmulti **x1);   // [cmulti,cmulti] -> double
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ivec_set_icvec(int n, int *y, cmulti **x0, cmulti **x1);      // [cmulti,cmulti] -> int
#endif
void libis_icvec_set_svec(int n, cmulti **y0, cmulti **y1, char **x);                           // [cmulti,cmulti] <- char
void libis_icvec_get_svec(int n, char **y, cmulti **x0, cmulti **x1, char format, int digits);  // [cmulti,cmulti] -> char

/*
 * operations
 */
void libis_icvec_get_prec(int n, int *p, cmulti **x0, cmulti **x1);                          // y=get_prec(x)
void libis_icvec_get_mid_real_sgn(int n, int *p, cmulti **x0, cmulti **x1);                           // y=get_sgn(x)
void libis_icvec_get_mid_exp(int n, int *p, cmulti **x0, cmulti **x1);                           // y=get_exp(x)
void libis_icvec_copy_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1);      // y=x
void libis_icvec_copy_irvec(int n, cmulti **y0, cmulti **y1, rmulti **x0, rmulti **x1);      // y=x
void libis_icvec_copy_cvec_rvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, rmulti **x1);      // y=x
void libis_icvec_copy_rvec_cvec(int n, cmulti **y0, cmulti **y1, rmulti **x0, cmulti **x1);      // y=x
void libis_irvec_real_icvec(int n, rmulti **y0, rmulti **y1, cmulti **x0, cmulti **x1);      // y=real(x)
void libis_irvec_imag_icvec(int n, rmulti **y0, rmulti **y1, cmulti **x0, cmulti **x1);      // y=imag(x)
void libis_irvec_abs_icvec(int n, rmulti **y0, rmulti **y1, cmulti **x0, cmulti **x1);       // y=abs(x)
void libis_icvec_conj_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1);      // y=conj(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icvec_absc_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1);      // y=abs(real(x))+i*abs(imag(x))
#endif
void libis_icvec_intfloor_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1);  // y=floor(x)
void libis_icvec_intceil_icvec (int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1);  // y=ceil(x)
void libis_icvec_intround_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1);  // y=round(x)
void libis_icvec_inttrunc_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1);  // y=trunc(x)
void libis_icvec_trunc10_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1, int digits); // y=trunc10(x,digits)
void libis_icvec_trunc2_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1, int digits);  // y=trunc2(x,digits)
void libis_icvec_trunc10_icvec_dvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1, double *digits); // y=trunc10(x,digits)
void libis_icvec_trunc2_icvec_dvec (int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1, double *digits); // y=trunc2(x,digits)
void libis_icvec_neg_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1);       // y=-x
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icvec_pow2_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1);      // y=x^2
#endif
void libis_icsum_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1);             // y=sum(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icaverage_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1);         // y=sum(x)/n
void irnorm1_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1);           // y=sum(abs(x))
void irsum_abs_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1);         // y=sum(abs(x))
#endif
void libis_irsum_pow2_abs_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1);    // y=sum(abs(x)^2)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irnorm1_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1);           // y=sum(abs(x))
void irnorm2_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1);           // y=sqrt(sum(abs(x)^2))
void irnorm_max_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1);        // y=max(abs(x))
#endif
void libis_icmax_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1);             // [y0,y1]=max([x0,x1])
void libis_icmin_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1);             // [y0,y1]=min([y0,y1])
void libis_icmax_up_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1);          // [y0,y1]=[x0,max(x1)]
void libis_icmin_up_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1);          // [y0,y1]=[x0,min(x1)]
void libis_icmax_down_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1);        // [y0,y1]=[max(x0),x1]
void libis_icmin_down_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1);        // [y0,y1]=[min(x0),x1]
void libis_irmax_up_abs_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1);      // y=max(abs(x))
void libis_irmin_down_abs_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1);    // y=min(abs(x))
void libis_icvec_pm_cvec(int n, cmulti **y0, cmulti **y1, cmulti **x);                      // [y0,y1]=[-absc(x),absc(x)]
void libis_icvec_mid_rad_icvec(int n, cmulti **xc, cmulti **xr, cmulti **x0, cmulti **x1); // mid=(x1+x0)/2, rad=x1-x0
void libis_icvec_mr_icvec(int n, cmulti **mid, cmulti **rad, cmulti **x0, cmulti **x1);      // y=mid([x0,x1])=(x1+x0)/2, y=rad([x0,x1])=(x1-x0)/2
void libis_cvec_rad_icvec(int n, cmulti **rad, cmulti **x0, cmulti **x1);                    // y=rad([x0,x1])=(x1-x0)/2
void libis_cvec_mid_icvec(int n, cmulti **mid, cmulti **x0, cmulti **x1);                    // y=mid([x0,x1])=(x1+x0)/2
void libis_rvec_mag_icvec(int n, rmulti **mag, cmulti **x0, cmulti **x1);                    // y=mag([x0,x1])=max(abs([x0,x1])
void libis_rvec_mig_icvec(int n, rmulti **mig, cmulti **x0, cmulti **x1);                    // y=mig([x0,x1])=min(abs([x0,x1])

/*
 * query
 */
int libis_icvec_has_nan_finite(int n, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1);
int libis_icvec_has_nan_finite_finite(int n, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1, cmulti **z0, cmulti **z1);
// y=isnan([x0,x1])
void libis_isnan_icvec(int n, int *y, cmulti **x0, cmulti **x1);
// y=isinf([x0,x1])
void libis_isinf_icvec(int n, int *y, cmulti **x0, cmulti **x1);
// y=isfinite([x0,x1])
void libis_isfinite_icvec(int n, int *y, cmulti **x0, cmulti **x1);

/*
 * z=f(x,y)
 */
// z=x+y
void libis_icvec_add_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1);
void libis_icvec_add_icvec_irvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti **y0, rmulti **y1);
void libis_icvec_add_irvec_icvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti **y0, cmulti **y1);
void libis_icvec_add_icvec_izvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_add_izvec_icvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti **y0, cmulti **y1);
void libis_icvec_add_icvec_idvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double *y0, double *y1);
void libis_icvec_add_idvec_icvec(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti **y0, cmulti **y1);
void libis_icvec_add_izvec_irvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti **y0, rmulti **y1);
void libis_icvec_add_irvec_izvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_add_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1);
void libis_icvec_add_icvec_irscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1);
void libis_icvec_add_irvec_icscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti *y0, cmulti *y1);
void libis_icvec_add_icvec_izscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1);
void libis_icvec_add_izvec_icscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti *y0, cmulti *y1);
void libis_icvec_add_icvec_idscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1);
void libis_icvec_add_idvec_icscalar(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti *y0, cmulti *y1);
void libis_icvec_add_irvec_izscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex y0, dcomplex y1);
void libis_icvec_add_izvec_irscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti *y0, rmulti *y1);
void libis_icvec_add_icscalar_icvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, cmulti **y0, cmulti **y1);
void libis_icvec_add_icscalar_irvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, rmulti **y0, rmulti **y1);
void libis_icvec_add_irscalar_icvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, cmulti **y0, cmulti **y1);
void libis_icvec_add_icscalar_izvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_add_izscalar_icvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, cmulti **y0, cmulti **y1);
void libis_icvec_add_icscalar_idvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, double *y0, double *y1);
void libis_icvec_add_idscalar_icvec(int n, cmulti **z0, cmulti **z1, double x0, double x1, cmulti **y0, cmulti **y1);
void libis_icvec_add_irscalar_izvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_add_izscalar_irvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, rmulti **y0, rmulti **y1);

// z=x-y
void libis_icvec_sub_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1);
void libis_icvec_sub_icvec_irvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti **y0, rmulti **y1);
void libis_icvec_sub_irvec_icvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti **y0, cmulti **y1);
void libis_icvec_sub_icvec_izvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_sub_izvec_icvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti **y0, cmulti **y1);
void libis_icvec_sub_icvec_idvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double *y0, double *y1);
void libis_icvec_sub_idvec_icvec(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti **y0, cmulti **y1);
void libis_icvec_sub_izvec_irvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti **y0, rmulti **y1);
void libis_icvec_sub_irvec_izvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_sub_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1);
void libis_icvec_sub_icvec_irscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1);
void libis_icvec_sub_irvec_icscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti *y0, cmulti *y1);
void libis_icvec_sub_icvec_izscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1);
void libis_icvec_sub_izvec_icscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti *y0, cmulti *y1);
void libis_icvec_sub_icvec_idscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1);
void libis_icvec_sub_idvec_icscalar(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti *y0, cmulti *y1);
void libis_icvec_sub_irvec_izscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex y0, dcomplex y1);
void libis_icvec_sub_izvec_irscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti *y0, rmulti *y1);
void libis_icvec_sub_icscalar_icvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, cmulti **y0, cmulti **y1);
void libis_icvec_sub_icscalar_irvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, rmulti **y0, rmulti **y1);
void libis_icvec_sub_irscalar_icvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, cmulti **y0, cmulti **y1);
void libis_icvec_sub_icscalar_izvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_sub_izscalar_icvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, cmulti **y0, cmulti **y1);
void libis_icvec_sub_icscalar_idvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, double *y0, double *y1);
void libis_icvec_sub_idscalar_icvec(int n, cmulti **z0, cmulti **z1, double x0, double x1, cmulti **y0, cmulti **y1);
void libis_icvec_sub_irscalar_izvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_sub_izscalar_irvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, rmulti **y0, rmulti **y1);
// z=x*y
void libis_icvec_mul_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1);
void libis_icvec_mul_icvec_irvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti **y0, rmulti **y1);
void libis_icvec_mul_irvec_icvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti **y0, cmulti **y1);
void libis_icvec_mul_icvec_izvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_mul_izvec_icvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti **y0, cmulti **y1);
void libis_icvec_mul_icvec_idvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double *y0, double *y1);
void libis_icvec_mul_idvec_icvec(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti **y0, cmulti **y1);
void libis_icvec_mul_izvec_irvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti **y0, rmulti **y1);
void libis_icvec_mul_irvec_izvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_mul_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1);
void libis_icvec_mul_icvec_irscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1);
void libis_icvec_mul_irvec_icscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti *y0, cmulti *y1);
void libis_icvec_mul_icvec_izscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1);
void libis_icvec_mul_izvec_icscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti *y0, cmulti *y1);
void libis_icvec_mul_icvec_idscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1);
void libis_icvec_mul_idvec_icscalar(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti *y0, cmulti *y1);
void libis_icvec_mul_irvec_izscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex y0, dcomplex y1);
void libis_icvec_mul_izvec_irscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti *y0, rmulti *y1);
void libis_icvec_mul_icscalar_icvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, cmulti **y0, cmulti **y1);
void libis_icvec_mul_icscalar_irvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, rmulti **y0, rmulti **y1);
void libis_icvec_mul_irscalar_icvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, cmulti **y0, cmulti **y1);
void libis_icvec_mul_icscalar_izvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_mul_izscalar_icvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, cmulti **y0, cmulti **y1);
void libis_icvec_mul_icscalar_idvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, double *y0, double *y1);
void libis_icvec_mul_idscalar_icvec(int n, cmulti **z0, cmulti **z1, double x0, double x1, cmulti **y0, cmulti **y1);
void libis_icvec_mul_irscalar_izvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_mul_izscalar_irvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, rmulti **y0, rmulti **y1);
// z=x/y
void libis_icvec_div_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1);
void libis_icvec_div_icvec_irvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti **y0, rmulti **y1);
void libis_icvec_div_irvec_icvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti **y0, cmulti **y1);
void libis_icvec_div_icvec_izvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_div_izvec_icvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti **y0, cmulti **y1);
void libis_icvec_div_icvec_idvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double *y0, double *y1);
void libis_icvec_div_idvec_icvec(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti **y0, cmulti **y1);
void libis_icvec_div_izvec_irvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti **y0, rmulti **y1);
void libis_icvec_div_irvec_izvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_div_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1);
void libis_icvec_div_icvec_irscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1);
void libis_icvec_div_irvec_icscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti *y0, cmulti *y1);
void libis_icvec_div_icvec_izscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1);
void libis_icvec_div_izvec_icscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti *y0, cmulti *y1);
void libis_icvec_div_icvec_idscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1);
void libis_icvec_div_idvec_icscalar(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti *y0, cmulti *y1);
void libis_icvec_div_irvec_izscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex y0, dcomplex y1);
void libis_icvec_div_izvec_irscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti *y0, rmulti *y1);
void libis_icvec_div_icscalar_icvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, cmulti **y0, cmulti **y1);
void libis_icvec_div_icscalar_irvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, rmulti **y0, rmulti **y1);
void libis_icvec_div_irscalar_icvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, cmulti **y0, cmulti **y1);
void libis_icvec_div_icscalar_izvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_div_izscalar_icvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, cmulti **y0, cmulti **y1);
void libis_icvec_div_icscalar_idvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, double *y0, double *y1);
void libis_icvec_div_idscalar_icvec(int n, cmulti **z0, cmulti **z1, double x0, double x1, cmulti **y0, cmulti **y1);
void libis_icvec_div_irscalar_izvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, dcomplex *y0, dcomplex *y1);
void libis_icvec_div_izscalar_irvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, rmulti **y0, rmulti **y1);
// [z0,z1]=[x0,x1]+[-absc(y),absc(y)]
void libis_icvec_add_pm_cvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y);
// z=abs(x-y)
void libis_irvec_abs_sub_icvec_icvec(int n, rmulti **z0, rmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irvec_abs_sub_icvec_icscalar(int n, rmulti **z0, rmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1);
void irvec_abs_sub_icvec_irscalar(int n, rmulti **z0, rmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1);
void irvec_abs_sub_icvec_izscalar(int n, rmulti **z0, rmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1);
void irvec_abs_sub_icvec_idscalar(int n, rmulti **z0, rmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1);
#endif
// z=max2(x,y)
void libis_icvec_max2_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1);
void libis_icvec_max2_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1);
// z=min2(x,y)
void libis_icvec_min2_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1);
void libis_icvec_min2_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1);


////////////////////////////////
void libis_icvec_mul_icmat_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1);        // [y0,y1]=[A0,A1]*[x0,x1]
void libis_icvec_add_mul_icmat_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1);    // [y0,y1]+=[A0,A1]*[x0,x1]
void libis_icvec_sub_mul_icmat_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1);    // [y0,y1]-=[A0,A1]*[x0,x1]
void libis_icvec_mul_icmat_t_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1);      // [y0,y1]=[A0,A1]'*[x0,x1]
void libis_icvec_add_mul_icmat_t_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1);  // [y0,y1]+=[A0,A1]'*[x0,x1]
void libis_icvec_sub_mul_icmat_t_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1);  // [y0,y1]-=[A0,A1]'*[x0,x1]
void libis_icvec_mul_icmat_ct_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1);     // [y0,y1]=[A0,A1]'*[x0,x1]
void libis_icvec_add_mul_icmat_ct_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1); // [y0,y1]+=[A0,A1]'*[x0,x1]
void libis_icvec_sub_mul_icmat_ct_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1); // [y0,y1]-=[A0,A1]'*[x0,x1]

/*
 * compare z=cmp(x,y)
 */
void libis_eq_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1); // z=(x==y)
void libis_eq_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x==y)
void libis_eq_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1); // z=(x==y)
void libis_eq_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x==y
void libis_eq_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1); // z=(x==y)
void libis_eq_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1); // z=(x==y)
void libis_eq_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1); // z=(x==y)
void libis_ne_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1); // z=(x!=y)
void libis_ne_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x!=y)
void libis_ne_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1); // z=(x!=y)
void libis_ne_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x!=y)
void libis_ne_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1); // z=(x!=y)
void libis_ne_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1); // z=(x!=y)
void libis_ne_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1); // z=(x!=y)
void libis_gt_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1); // z=(x> y)
void libis_gt_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x> y)
void libis_gt_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1); // z=(x> y)
void libis_gt_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x> y)
void libis_gt_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1); // z=(x> y)
void libis_gt_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1); // z=(x> y)
void libis_gt_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1); // z=(x> y)
void libis_ge_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1); // z=(x>=y)
void libis_ge_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x>=y)
void libis_ge_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1); // z=(x>=y)
void libis_ge_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x>=y)
void libis_ge_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1); // z=(x>=y)
void libis_ge_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1); // z=(x>=y)
void libis_ge_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1); // z=(x>=y)
void libis_lt_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1); // z=(x< y)
void libis_lt_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x< y)
void libis_lt_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1); // z=(x< y)
void libis_lt_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x< y)
void libis_lt_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1); // z=(x< y)
void libis_lt_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1); // z=(x< y)
void libis_lt_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1); // z=(x< y)
void libis_le_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1); // z=(x<=y)
void libis_le_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1); // z=(x<=y)
void libis_le_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1); // z=(x<=y)
void libis_le_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1); // z=(x<=y)
void libis_le_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1); // z=(x<=y)
void libis_le_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1); // z=(x<=y)
void libis_le_idvec_icvec(int n, int *z, double  *x0, double    *x1, cmulti  **y0, cmulti  **y1); // z=(x<=y)
void libis_eq_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1); // z=(x==y)
void libis_eq_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x==y)
void libis_eq_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1); // z=(x==y)
void libis_eq_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1); // z=(x==y
void libis_eq_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1); // z=(x==y)
void libis_eq_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1); // z=(x==y)
void libis_eq_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1); // z=(x==y)
void libis_ne_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1); // z=(x!=y)
void libis_ne_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x!=y)
void libis_ne_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1); // z=(x!=y)
void libis_ne_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1); // z=(x!=y)
void libis_ne_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1); // z=(x!=y)
void libis_ne_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1); // z=(x!=y)
void libis_ne_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1); // z=(x!=y)
void libis_gt_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1); // z=(x> y)
void libis_gt_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x> y)
void libis_gt_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1); // z=(x> y)
void libis_gt_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1); // z=(x> y)
void libis_gt_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1); // z=(x> y)
void libis_gt_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1); // z=(x> y)
void libis_gt_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1); // z=(x> y)
void libis_ge_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1); // z=(x>=y)
void libis_ge_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x>=y)
void libis_ge_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1); // z=(x>=y)
void libis_ge_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1); // z=(x>=y)
void libis_ge_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1); // z=(x>=y)
void libis_ge_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1); // z=(x>=y)
void libis_ge_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1); // z=(x>=y)
void libis_lt_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1); // z=(x< y)
void libis_lt_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x< y)
void libis_lt_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1); // z=(x< y)
void libis_lt_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1); // z=(x< y)
void libis_lt_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1); // z=(x< y)
void libis_lt_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1); // z=(x< y)
void libis_lt_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1); // z=(x< y)
void libis_le_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1); // z=(x<=y)
void libis_le_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1); // z=(x<=y)
void libis_le_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1); // z=(x<=y)
void libis_le_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1); // z=(x<=y)
void libis_le_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1); // z=(x<=y)
void libis_le_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1); // z=(x<=y)
void libis_le_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1); // z=(x<=y)


#endif
