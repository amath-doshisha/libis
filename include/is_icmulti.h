/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef ISYS_ICMULTI_H
#define ISYS_ICMULTI_H

#include<is_cmulti.h>

/**
 @file  is_icmulti.h
 @brief 多倍長精度複素数型 cmultiの機械区間演算
*/

/*
 * casting
 */
void libis_icset_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1);                                // [cmulti,cmulti] <- [cmulti,cmulti]
void libis_icset_rrrr(cmulti *y0, cmulti *y1, rmulti *x0_r, rmulti *x0_i, rmulti *x1_r, rmulti *x1_i); // [cmulti,cmulti] <- [(rmulti,rmulti),(rmulti,rmulti)]
void libis_icset_z(cmulti *y0, cmulti *y1, dcomplex x0, dcomplex x1);                              // [cmulti,cmulti] <- [dcomplex,dcomplex]
void libis_icset_r(cmulti *y0, cmulti *y1, rmulti *x0, rmulti *x1);                                // [cmulti,cmulti] <- [rmulti,rmulti]
void libis_icset_d(cmulti *y0, cmulti *y1, double x0, double x1);                                  // [cmulti,cmulti] <- [double,double]
void libis_icset_cr(cmulti *y0, cmulti *y1, cmulti *x0, rmulti *x1);                               // [cmulti,cmulti] <- [cmulti,rmulti]
void libis_icset_rc(cmulti *y0, cmulti *y1, rmulti *x0, cmulti *x1);                               // [cmulti,cmulti] <- [rmulti,cmulti]
void libis_icset_zd(cmulti *y0, cmulti *y1, dcomplex x0, double x1);                               // [cmulti,cmulti] <- [dcomplex,double]
void libis_icset_dz(cmulti *y0, cmulti *y1, double x0, dcomplex x1);                               // [cmulti,cmulti] <- [double,dcomplex]
void libis_icset_dddd(cmulti *y0, cmulti *y1, double x0_r, double x0_i, double x1_r, double x1_i);     // [cmulti,cmulti] <- [(double,double),(double,double)]
void libis_icset_s(cmulti *x0, cmulti *x1, char *s);                                               // [cmulti,cmulti] <- char

// y=isnan([x0,x1])
int libis_icis_nan(cmulti *x0, cmulti *x1);
// y=isinf([x0,x1])
int libis_icis_inf(cmulti *x0, cmulti *x1);
// y=isnumber([x0,x1])
int libis_icis_number(cmulti *x0, cmulti *x1);
int libis_icis_finite(cmulti *x0, cmulti *x1);

/*
 * y=f(x)
 */
int libis_icget_prec(cmulti *x0, cmulti *x1);   // y=get_prec(x)
int libis_icget_mid_real_sgn(cmulti *x0, cmulti *x1);    // y=get_sgn(x)
int libis_icget_mid_exp(cmulti *x0, cmulti *x1);    // y=get_exp(x)
// y=conj(x)
void libis_icconj_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icconj_r(cmulti *y0, cmulti *y1, rmulti *x0, rmulti *x1);
void icconj_z(cmulti *y0, cmulti *y1, dcomplex x0, dcomplex x1);
void icconj_d(cmulti *y0, cmulti *y1, double x0, double x1);
#endif
// y=real(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irreal_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1);
void irreal_z(rmulti *y0, rmulti *y1, dcomplex x0, dcomplex x1);
#endif
// y=imag(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irimag_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1);
void irimag_z(rmulti *y0, rmulti *y1, dcomplex x0, dcomplex x1);
#endif
// y=abs(x)
void libis_irabs_c_ws(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1, int n_cws, cmulti **cws); // n_cws>=2
void libis_irabs_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1);
// y=abs(x)^2
void libis_irabs2_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1);
// y=abs(x.r)+i*abs(r.i)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icabsc_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1);
#endif
// y=max(abs(x_r),abs(x_i))
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irmax_absc_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1);
#endif
// y=intfloor(x)
void libis_icintfloor_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1);
// y=intceil(x)
void libis_icintceil_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1);
// y=intround(x)
void libis_icintround_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1);
// y=inttrunc(x)
void libis_icinttrunc_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1);
// y=fix(x/a)*a, a=10^(floor(log10(abs(x)))-(digits-1))
void libis_ictrunc10_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1, int digits);
// y=fix(x/a)*a, a=2^(floor(log2(abs(x)))-(digits-1))
void libis_ictrunc2_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1, int digits);
// y=-x
void libis_icneg_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icneg_z(cmulti *y0, cmulti *y1, dcomplex x0, dcomplex x1);
void icneg_r(cmulti *y0, cmulti *y1, rmulti *x0, rmulti *x1);
void icneg_d(cmulti *y0, cmulti *y1, double x0, double x1);
#endif
// y=1/x
void libis_icinv_c(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icinv_z(cmulti *y0, cmulti *y1, dcomplex x0, dcomplex x1);
void icinv_r(cmulti *y0, cmulti *y1, rmulti *x0, rmulti *x1);
void icinv_d(cmulti *y0, cmulti *y1, double x0, double x1);
#endif
// y=x/abs(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icnormalize_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1);
void icnormalize_r(cmulti *y0, cmulti *y1, dcomplex x0, dcomplex x1);
void icnormalize_z(cmulti *y0, cmulti *y1, rmulti *x0, rmulti *x1);
void icnormalize_d(cmulti *y0, cmulti *y1, double x0, double x1);
#endif
// theta=arg(z)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irarg_c(rmulti *theta0, rmulti *theta1, cmulti *z0, cmulti *z1);
void irarg_z(rmulti *theta0, rmulti *theta1, dcomplex z0, dcomplex z1);
#endif
// y=floor(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icfloor_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1);
void icfloor_r(cmulti *y0, cmulti *y1, dcomplex x0, dcomplex x1);
void icfloor_z(cmulti *y0, cmulti *y1, rmulti *x0, rmulti *x1);
void icfloor_d(cmulti *y0, cmulti *y1, double x0, double x1);
#endif
// y=ceil(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icceil_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1);
void icceil_r(cmulti *y0, cmulti *y1, dcomplex x0, dcomplex x1);
void icceil_z(cmulti *y0, cmulti *y1, rmulti *x0, rmulti *x1);
void icceil_d(cmulti *y0, cmulti *y1, double x0, double x1);
#endif
// y=trunc(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ictrunc_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1);
void ictrunc_r(cmulti *y0, cmulti *y1, dcomplex x0, dcomplex x1);
void ictrunc_z(cmulti *y0, cmulti *y1, rmulti *x0, rmulti *x1);
void ictrunc_d(cmulti *y0, cmulti *y1, double x0, double x1);
#endif
// z=x^n
void libis_icpow_ci(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1, int n);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icpow_r(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, int n);
void icpow_z(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, int n);
void icpow_d(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, int n);
#endif
// [y0,y1]=[-absc(x),absc(x)]
void libis_icpm(cmulti *y0, cmulti *y1, cmulti *x);
// [m-r,m+r]=[x0,x1]
void libis_icmr(cmulti *mid, cmulti *rad, cmulti *x0, cmulti *x1);
void libis_icmid_c(cmulti *mid, cmulti *x0, cmulti *x1);
void libis_icrad_c(cmulti *rad, cmulti *x0, cmulti *x1);
void libis_irmag_c(rmulti *mag, cmulti *x0, cmulti *x1);
void libis_irmig_c(rmulti *mig, cmulti *x0, cmulti *x1);

/*
 * z=f(x,y)
 */
// z=x+y
void libis_icadd_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);
void libis_icadd_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1);
void libis_icadd_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1);
void libis_icadd_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1);
void libis_icadd_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1);
void libis_icadd_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1);
void libis_icadd_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1);
void libis_icadd_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1);
void libis_icadd_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1);
// z=x-y
void libis_icsub_cc_ws(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1, int n_rws, rmulti **rws); // n_rws>=2
void libis_icsub_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);
void libis_icsub_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1);
void libis_icsub_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1);
void libis_icsub_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1);
void libis_icsub_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1);
void libis_icsub_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1);
void libis_icsub_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1);
void libis_icsub_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1);
void libis_icsub_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1);
// z=x*y
void libis_icmul_cc_ws(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1, int n_rws, rmulti **rws, int n_cws, cmulti **cws); // n_rws>=8,n_cws>=2
void libis_icmul_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);
void libis_icmul_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1);
void libis_icmul_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1);
void libis_icmul_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1);
void libis_icmul_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1);
void libis_icmul_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1);
void libis_icmul_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1);
void libis_icmul_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1);
void libis_icmul_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1);
// z=conj(x)*y
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icdot_cc_ws(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1, int n_rws, rmulti **rws, int n_cws, cmulti **cws); // n_rws>=8,n_cws>=2
#endif
void libis_icdot_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icdot_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1);
void icdot_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1);
void icdot_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1);
void icdot_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1);
void icdot_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1);
void icdot_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1);
void icdot_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1);
void icdot_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1);
#endif
// z=x/y
void libis_icdiv_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);
void libis_icdiv_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1);
void libis_icdiv_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1);
void libis_icdiv_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1);
void libis_icdiv_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1);
void libis_icdiv_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1);
void libis_icdiv_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1);
void libis_icdiv_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1);
void libis_icdiv_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1);
// z=abs(x-y)
void libis_irabs_sub_cc(rmulti *z0, rmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irabs_sub_cr(rmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1);
void irabs_sub_rc(rmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1);
void irabs_sub_cz(rmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1);
void irabs_sub_zc(rmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1);
void irabs_sub_cd(rmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1);
void irabs_sub_dc(rmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1);
void irabs_sub_rz(rmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1);
void irabs_sub_zr(rmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1);
#endif
// z=abs(x)+abs(y)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void iradd_abs_abs_cc(rmulti *z0, rmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);
void iradd_abs_abs_cr(rmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1);
void iradd_abs_abs_rc(rmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1);
void iradd_abs_abs_cz(rmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1);
void iradd_abs_abs_zc(rmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1);
void iradd_abs_abs_cd(rmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1);
void iradd_abs_abs_dc(rmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1);
void iradd_abs_abs_rz(rmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1);
void iradd_abs_abs_zr(rmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1);
#endif
// z=max2(x,y)
void libis_icmax2_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);
// z=min2(x,y)
void libis_icmin2_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);

/*
 * y=y+f(x)
 */
// y=y+abs(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void iradd_abs_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1);
void iradd_abs_z(rmulti *z0, rmulti *z1, dcomplex x0, dcomplex x1);
#endif
// y=y+abs(x)^2
void libis_iradd_abs2_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void iradd_abs2_z(rmulti *z0, rmulti *z1, dcomplex x0, dcomplex x1);
#endif
// [z]=[x]+[-absc(y),absc(y)]
void libis_icadd_pm_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y);

/*
 * z=z+f(x,y)
 */
// z=z+x*y
void libis_icadd_mul_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);
void libis_icadd_mul_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1);
void libis_icadd_mul_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icadd_mul_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1);
void icadd_mul_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1);
void icadd_mul_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1);
void icadd_mul_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1);
void icadd_mul_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1);
void icadd_mul_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1);
#endif
// z=z-x*y
void libis_icsub_mul_cc_ws(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1, int n_rws, rmulti **rws, int n_cws, cmulti **cws); // n_rws>=8,n_cws>=4
void libis_icsub_mul_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icsub_mul_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1);
void icsub_mul_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1);
void icsub_mul_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1);
void icsub_mul_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1);
void icsub_mul_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1);
void icsub_mul_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1);
void icsub_mul_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1);
void icsub_mul_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1);
#endif
// z=z+conj(x)*y
void libis_icadd_dot_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icadd_dot_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1);
void icadd_dot_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1);
void icadd_dot_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1);
void icadd_dot_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1);
void icadd_dot_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1);
void icadd_dot_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1);
void icadd_dot_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1);
void icadd_dot_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1);
#endif
// z=z-conj(x)*y
void libis_icsub_dot_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void icsub_dot_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1);
void icsub_dot_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1);
void icsub_dot_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1);
void icsub_dot_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1);
void icsub_dot_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1);
void icsub_dot_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1);
void icsub_dot_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1);
void icsub_dot_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1);
#endif

/*
 * x<=>y
 */
int libis_ic_in_ic(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1); // [y0,y1] in [x0,x1]
int libis_ic_in_icpm(cmulti *y0, cmulti *y1, cmulti *x);            // [y0,y1] in [-abs(x),abs(x)]
// x<=>y
int libis_cmp_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_cmp_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1);
int libis_cmp_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1);
int libis_cmp_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1);
int libis_cmp_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_cmp_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1);
int libis_cmp_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1);
int libis_cmp_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1);
int libis_cmp_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1);
// x==y
int libis_eq_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_eq_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1);
int libis_eq_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1);
int libis_eq_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1);
int libis_eq_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_eq_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1);
int libis_eq_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1);
int libis_eq_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1);
int libis_eq_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1);
// x!=y
int libis_ne_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_ne_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1);
int libis_ne_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1);
int libis_ne_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1);
int libis_ne_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_ne_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1);
int libis_ne_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1);
int libis_ne_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1);
int libis_ne_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1);
// x>y
int libis_gt_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_gt_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_gt_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1);
int libis_gt_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1);
int libis_gt_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1);
int libis_gt_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1);
int libis_gt_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1);
int libis_gt_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1);
int libis_gt_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1);
// x>=y
int libis_ge_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_ge_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_ge_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1);
int libis_ge_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1);
int libis_ge_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1);
int libis_ge_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1);
int libis_ge_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1);
int libis_ge_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1);
int libis_ge_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1);
// x<y
int libis_lt_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_lt_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_lt_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1);
int libis_lt_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1);
int libis_lt_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1);
int libis_lt_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1);
int libis_lt_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1);
int libis_lt_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1);
int libis_lt_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1);
// x<=y
int libis_le_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_le_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1);
int libis_le_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1);
int libis_le_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1);
int libis_le_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1);
int libis_le_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1);
int libis_le_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1);
int libis_le_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1);
int libis_le_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1);

#endif
