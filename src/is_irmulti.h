/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef ISYS_IRMULTI_H
#define ISYS_IRMULTI_H

#include<is_rmulti.h>
#include<is_dcomplex.h>

/**
 @file  is_irmulti.h
 @brief 多倍長精度実数型rmultiの機械区間演算
*/

/*
 * casting
 */
void irset_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);   // [rmulti,rmulti] <- [rmulti,rmulti]
void irset_d(rmulti *y0, rmulti *y1, double x0, double x1);     // [rmulti,rmulti] <- [double,double]
void irset_dr(rmulti *y0, rmulti *y1, double x0, rmulti *x1);   // [rmulti,rmulti] <- [double,rmulti]
void irset_rd(rmulti *y0, rmulti *y1, rmulti *x0, double x1);   // [rmulti,rmulti] <- [rmulti,double]
void irset_s(rmulti *x0, rmulti *x1, char *str);                // [rmulti,rmulti] <- char

// y=isnan([x0,x1])
int iris_nan(rmulti *x0, rmulti *x1);
// y=isinf([x0,x1])
int iris_inf(rmulti *x0, rmulti *x1);
// y=isnumber([x0,x1])
int iris_number(rmulti *x0, rmulti *x1);
// y=isfinite([x0,x1])
int iris_finite(rmulti *x0, rmulti *x1);

/*
 * y=f(x)
 */
int irget_prec(rmulti *x0, rmulti *x1); // y=get_prec(x)
int irget_sgn(rmulti *x0, rmulti *x1);  // y=get_sgn(x)
int irget_exp(rmulti *x0, rmulti *x1);  // y=get_exp
// y=conj(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irconj_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
void irconj_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=real(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irreal_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
void irreal_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=imag(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irimag_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
void irimag_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=abs(x)
void irabs_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
// y=abs(x)^2
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irabs2_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
#endif
// y=abs(x)+i*abs(0)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irabsc_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
#endif
// y=max(abs(x),abs(0))
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irmax_absc_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
#endif
// y=-x
void irneg_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irneg_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=1/x
void irinv_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irinv_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=x/abs(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irnormalize_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
void irnormalize_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// theta=arg(z)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irarg_r(rmulti *theta0, rmulti *theta1, rmulti *z0, rmulti *z1);
void irarg_d(rmulti *theta0, rmulti *theta1, double z0, double z1);
#endif
// y=floor(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irfloor_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
void irfloor_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=ceil(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irceil_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
void irceil_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=trunc(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irtrunc_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
void irtrunc_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=intfloor(x)
void irintfloor_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irintfloor_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=intceil(x)
void irintceil_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irintceil_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=intround(x)
void irintround_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irintround_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=inttrunc(x)
void irinttrunc_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irinttrunc_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=fix(x/a)*a, a=10^(floor(log10(abs(x)))-(digits-1))
void irtrunc10_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1, int digits);
// y=fix(x/a)*a, a=2^(floor(log2(abs(x)))-(digits-1))
void irtrunc2_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1, int digits);
// y=sqrt(x)
void irsqrt_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irsqrt_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// z=x^n
void irpow_r(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, int n);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irpow_d(rmulti *z0, rmulti *z1, double x0, double x1, int n);
#endif
// [y0,y1]=[-abs(x),abs(x)]
void irpm(rmulti *y0, rmulti *y1, rmulti *x);
// [m-r,m+r]=[x0,x1]
void irmr(rmulti *mid, rmulti *rad, rmulti *x0, rmulti *x1);  // [(x1+x0)/2,(x1-0)/2]=mid_rad([x0,x1])
void irmid_r(rmulti *mid, rmulti *x0, rmulti *x1);              // y=mid([x0,x1])=(x1+x0)/2
void irrad_r(rmulti *rad, rmulti *x0, rmulti *x1);              // y=rad([x0,x1])=(x1-x0)/2
void irmag_r(rmulti *mag, rmulti *x0, rmulti *x1);              // y=max(abs([x0,x1]))
void irmig_r(rmulti *mig, rmulti *x0, rmulti *x1);              // y=min(abs([x0,x1]))

/*
 * z=f(x,y)
 */
// z=x+y
void iradd_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1);
void iradd_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1);
void iradd_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void iradd_dd(rmulti *z0, rmulti *z1, double x0, double x1, double y0, double y1);
#endif
// z=x-y
void irsub_rr_ws(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1, int n_rws, rmulti **rws); // n_rws>=2
void irsub_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1);
void irsub_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1);
void irsub_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irsub_dd(rmulti *z0, rmulti *z1, double x0, double x1, double y0, double y1);
#endif
// z=x*y
void irmul_rr_ws(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1, int n_rws, rmulti **rws); // n_rws>=4
void irmul_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1);
void irmul_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1);
void irmul_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irmul_dd(rmulti *z0, rmulti *z1, double x0, double x1, double y0, double y1);
#endif
// z=x/y
void irdiv_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1);
void irdiv_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1);
void irdiv_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irdiv_dd(rmulti *z0, rmulti *z1, double x0, double x1, double y0, double y1);
#endif
// z=abs(x-y)
void irabs_sub_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irabs_sub_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1);
void irabs_sub_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1);
void irabs_sub_dd(rmulti *z0, rmulti *z1, double x0, double x1, double y0, double y1);
#endif
// z=abs(x)+abs(y)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void iradd_abs_abs_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1);
void iradd_abs_abs_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1);
void iradd_abs_abs_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1);
void iradd_abs_abs_dd(rmulti *z0, rmulti *z1, double x0, double x1, double y0, double y1);
#endif
// [z]=[x]+[-abs(y),abs(y)]
void iradd_pm_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y);
// z=max2(x,y)
void irmax2_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1);
// z=min2(x,y)
void irmin2_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1);

/*
 * y=y+f(x)
 */
// y=y+abs(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void iradd_abs_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
void iradd_abs_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif
// y=y+abs(x)^2
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void iradd_abs2_r(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1);
void iradd_abs2_d(rmulti *y0, rmulti *y1, double x0, double x1);
#endif

/*
 * z=z+f(x,y)
 */
// z=z+x*y
void iradd_mul_rr_ws(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1, int n_rws, rmulti **rws);  // n_rws>=6
void iradd_mul_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void iradd_mul_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1);
void iradd_mul_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1);
void iradd_mul_dd(rmulti *z0, rmulti *z1, double x0, double x1, double y0, double y1);
#endif
// z=z-x*y
void irsub_mul_rr_ws(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1, int n_rws, rmulti **rws); // n_rws>=6
void irsub_mul_rr(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, rmulti *y0, rmulti *y1);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void irsub_mul_rd(rmulti *z0, rmulti *z1, rmulti *x0, rmulti *x1, double y0, double y1);
void irsub_mul_dr(rmulti *z0, rmulti *z1, double x0, double x1, rmulti *y0, rmulti *y1);
void irsub_mul_dd(rmulti *z0, rmulti *z1, double x0, double x1, double y0, double y1);
#endif

/*
 * x<=>y
 */
int ir_in_ir(rmulti *y0, rmulti *y1, rmulti *x0, rmulti *x1); // [y0,y1] in [x0,x1]
int ir_in_irpm(rmulti *y0, rmulti *y1, rmulti *x);            // [y0,y1] in [-abs(x),abs(x)]
// x<=>y
int cmp_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1);
int cmp_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1);
int cmp_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1);
// x==y
int eq_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1);
int eq_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1);
int eq_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1);
// x!=y
int ne_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1);
int ne_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1);
int ne_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1);
// x>y
int gt_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1);
int gt_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1);
int gt_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1);
// x>=y
int ge_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1);
int ge_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1);
int ge_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1);
// x<y
int lt_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1);
int lt_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1);
int lt_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1);
// x<=y
int le_irr(rmulti  *x0, rmulti  *x1, rmulti  *y0, rmulti  *y1);
int le_idr(double   x0, double   x1, rmulti  *y0, rmulti  *y1);
int le_ird(rmulti  *x0, rmulti  *x1, double   y0, double   y1);

#endif
