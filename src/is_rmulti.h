/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_RMULTI_H
#define IS_RMULTI_H

/**
 @file  is_rmulti.h
 @brief 多倍長精度実数型rmulti
 */

#include<is_macros.h>
#include<mpfr.h>

/**
 @brief 多倍長精度複素数構造体rmulti
 @details 実体は MPFR(http://www.mpfr.org/)の__mpfr_struct 構造体．
 */
typedef __mpfr_struct rmulti;

/*
 * precision
 */
void libis_set_default_prec(int prec);
int libis_get_default_prec(void);

/*
 * rouding mode
 */
mpfr_rnd_t libis_get_round_mode(void);
void libis_set_round_mode(mpfr_rnd_t mode);

/*
 * allocation
 */
rmulti *libis_rallocate(void);
rmulti *libis_rallocate_prec(int prec);
rmulti *libis_rallocate_clone(rmulti *y);
rmulti *libis_rmfree(rmulti *x);
rmulti *libis_rmepsilon(int prec);         // epsilon=1/2^prec
void libis_rround(rmulti *x, int prec);    // y=round(x)
void libis_rclone_r(rmulti *y, rmulti *x); // y=x
void libis_rswap(rmulti *x, rmulti *y);    // x<->y

/*
 * I/O
 */
void libis_rprint(rmulti *x, const char *name, const char *f, int digits);
void libis_rput(rmulti *x);
void libis_rput_info(rmulti *x, char *name);
void libis_rbin_save(rmulti *x, FILE *fid);
rmulti *libis_rbin_load(FILE *fid);
/** Read one native record. Zero means success. On failure *out is NULL.
 * The caller owns the stream and releases a successful result with libis_rmfree. */
int libis_real_read(FILE *stream, rmulti **out);
int libis_real_write(FILE *f,const rmulti *x);


/*
 * member variables
 */
int libis_rget_prec(rmulti *x);
int libis_rget_exp(rmulti *x);
int libis_rget_sgn(rmulti *x);
int libis_rget_sgn_not0(rmulti *x);
int libis_rget_limb_count(rmulti *x);
int libis_rget_significand_bits(rmulti *x);

/*
 * query
 */
int libis_ris_nan(rmulti *x);       // x==nan
int libis_ris_inf(rmulti *x);       // x==inf
int libis_ris_finite(rmulti *x);    // finite?
int libis_ris_number(rmulti *x);    // number?
int libis_ris_zero(rmulti *x);      // x==0
int libis_ris_positive(rmulti *x);  // x > 0
int libis_ris_negative(rmulti *x);  // x < 0
int libis_ris_integer(rmulti *x);   // integer?

/*
 * setting
 */
void libis_rset_nan(rmulti *x);           // x=nan
void libis_rset_inf(rmulti *x, int sgn);  // x=sgn*inf
void libis_rset_zero(rmulti *x);          // x=0
void libis_rset_one(rmulti *x);           // x=1
void libis_rset_one_neg(rmulti *x);       // x=-1
void libis_rset_rand(rmulti *x);          // x=rand()

/*
 * casting
 */
void   libis_rset_r(rmulti *y, rmulti *x); // rmulti <- rmulti
void   libis_rset_d(rmulti *x, double value);  // rmulti <- double
double libis_rget_d(rmulti *x);            // rmulti -> double
void   libis_rset_i(rmulti *x, int value);     // rmulti <- int
int    libis_rget_i(rmulti *x);            // rmulti -> int
void   libis_rset_s(rmulti *x, char *s);   // rmulti <- char
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void   rget_s(char *y, rmulti *x);   // rmulti -> char
#endif

/*
 * y=f(x)
 */
// y=conj(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rconj_r(rmulti *y, rmulti *x);
void rconj_d(rmulti *y, double x);
#endif
// y=real(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rreal_r(rmulti *y, rmulti *x);
void rreal_d(rmulti *y, double x);
#endif
// y=imag(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rimag_r(rmulti *y, rmulti *x);
void rimag_d(rmulti *y, double x);
#endif
// y=abs(x)
void libis_rabs_r(rmulti *y, rmulti *x);
// y=abs(x)^2
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rabs2_r(rmulti *y, rmulti *x);
#endif
// y=abs(x)+i*abs(0)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rabsc_r(rmulti *y, rmulti *x);
#endif
// y=max(abs(x),abs(0))
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rmax_absc_r(rmulti *y, rmulti *x);
#endif
// y=-x
void libis_rneg_r(rmulti *y, rmulti *x);
void libis_rneg_d(rmulti *y, double x);
// y=1/x
void libis_rinv_r(rmulti *y, rmulti *x);
void libis_rinv_d(rmulti *y, double x);
// y=x/abs(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rnormalize_r(rmulti *y, rmulti *x);
void rnormalize_d(rmulti *y, double x);
#endif
// theta=arg(z)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rarg_r(rmulti *theta, rmulti *z);
void rarg_d(rmulti *theta, double z);
#endif
// y=floor(x)
void libis_rfloor_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rfloor_d(rmulti *y, double x);
#endif
// y=ceil(x)
void libis_rceil_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rceil_d(rmulti *y, double x);
#endif
// y=trunc(x)
void libis_rtrunc_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rtrunc_d(rmulti *y, double x);
#endif
// y=intfloor(x)
void libis_rintfloor_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rintfloor_d(rmulti *y, double x);
#endif
// y=intceil(x)
void libis_rintceil_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rintceil_d(rmulti *y, double x);
#endif
// y=intround(x)
void libis_rintround_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rintround_d(rmulti *y, double x);
#endif
// y=inttrunc(x)
void libis_rinttrunc_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rinttrunc_d(rmulti *y, double x);
#endif
// y=fix(x/a)*a, a=10^(floor(log10(abs(x)))-(digits-1))
void libis_rtrunc10_r(rmulti *y, rmulti *x, int digits);
// y=fix(x/a)*a, a=2^(floor(log2(abs(x)))-(digits-1))
void libis_rtrunc2_r(rmulti *y, rmulti *x, int digits);
// y=sqrt(x)
void libis_rsqrt_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rsqrt_d(rmulti *y, double x);
#endif
// y=exp(x)
void libis_rexp_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rexp_d(rmulti *y, double x);
#endif
// y=exp2(x)
void libis_rexp2_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rexp2_d(rmulti *y, double x);
#endif
// y=exp10(x)
void libis_rexp10_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rexp10_d(rmulti *y, double x);
#endif
// y=log(x)
void libis_rlog_r(rmulti *y, rmulti *x);
void libis_rlog_d(rmulti *y, double x);
// y=log2(x)
void libis_rlog2_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rlog2_d(rmulti *y, double x);
#endif
// y=log10(x)
void libis_rlog10_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rlog10_d(rmulti *y, double x);
#endif
// y=sin(x)
void libis_rsin_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rsin_d(rmulti *y, double x);
#endif
// y=cos(x)
void libis_rcos_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rcos_d(rmulti *y, double x);
#endif
// y=tan(x)
void libis_rtan_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rtan_d(rmulti *y, double x);
#endif
// y=sec(x)
void libis_rsec_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rsec_d(rmulti *y, double x);
#endif
// y=csc(x)
void libis_rcsc_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rcsc_d(rmulti *y, double x);
#endif
// y=cot(x)
void libis_rcot_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rcot_d(rmulti *y, double x);
#endif
// y=asin(x)
void libis_rasin_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rasin_d(rmulti *y, double x);
#endif
// y=acos(x)
void libis_racos_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void racos_d(rmulti *y, double x);
#endif
// y=atan(x)
void libis_ratan_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ratan_d(rmulti *y, double x);
#endif
// y=sinh(x)
void libis_rsinh_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rsinh_d(rmulti *y, double x);
#endif
// y=cosh(x)
void libis_rcosh_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rcosh_d(rmulti *y, double x);
#endif
// y=tanh(x)
void libis_rtanh_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rtanh_d(rmulti *y, double x);
#endif
// y=asinh(x)
void libis_rasinh_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rasinh_d(rmulti *y, double x);
#endif
// y=acosh(x)
void libis_racosh_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void racosh_d(rmulti *y, double x);
#endif
// y=atanh(x)
void libis_ratanh_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ratanh_d(rmulti *y, double x);
#endif
// z=x^n
void libis_rpow_ri(rmulti *z, rmulti *x, int y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rpow_di(rmulti *z, double x, int n);
#endif
// y=x*2^n
void libis_rmul_2exp(rmulti *y, rmulti *x, int n);
// y=x/2^n
void libis_rdiv_2exp(rmulti *y, rmulti *x, int n);

/*
 * z=f(x,y)
 */
// z=x+y
int libis_radd_rr_exact(rmulti *z, rmulti *x, rmulti *y);
void libis_radd_rr(rmulti *z, rmulti *x, rmulti *y);
void libis_radd_rd(rmulti *z, rmulti *x, double y);
void libis_radd_dr(rmulti *z, double x, rmulti *y);
// z=x-y
int libis_rsub_rr_exact(rmulti *z, rmulti *x, rmulti *y);
void libis_rsub_rr(rmulti *z, rmulti *x, rmulti *y);
void libis_rsub_rd(rmulti *z, rmulti *x, double y);
void libis_rsub_dr(rmulti *z, double x, rmulti *y);
// z=x*y
int libis_rmul_rr_exact(rmulti *z, rmulti *x, rmulti *y);
void libis_rmul_rr(rmulti *z, rmulti *x, rmulti *y);
void libis_rmul_rd(rmulti *z, rmulti *x, double y);
void libis_rmul_dr(rmulti *z, double x, rmulti *y);
// z=x/y
int libis_rdiv_rr_rounding_check(rmulti *z, rmulti *x, rmulti *y);
void libis_rdiv_rr(rmulti *z, rmulti *x, rmulti *y);
void libis_rdiv_rd(rmulti *z, rmulti *x, double y);
void libis_rdiv_dr(rmulti *z, double x, rmulti *y);
// z=x^y
void libis_rpow_rr(rmulti *z, rmulti *x, rmulti *y);
void libis_rpow_rd(rmulti *z, rmulti *x, double  y);
void libis_rpow_dr(rmulti *z, double  x, rmulti *y);
// z=atan(x/y)
void libis_ratan2_rr(rmulti *z, rmulti *x, rmulti *y);
// z=abs(x-y)
void libis_rabs_sub_rr(rmulti *z, rmulti *x, rmulti *y);
void libis_rabs_sub_rd(rmulti *z, rmulti *x, double y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rabs_sub_dr(rmulti *z, double x, rmulti *y);
void rabs_sub_dd(rmulti *z, double x, double y);
#endif
// z=abs(x)+abs(y)
void libis_radd_abs_abs_rr(rmulti *z, rmulti *x, rmulti *y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void radd_abs_abs_rd(rmulti *z, rmulti *x, double y);
void radd_abs_abs_dr(rmulti *z, double x, rmulti *y);
void radd_abs_abs_dd(rmulti *z, double x, double y);
#endif
// z=max2(x,y)
void libis_rmax2_rr(rmulti *z, rmulti *x, rmulti *y);
// z=min2(x,y)
void libis_rmin2_rr(rmulti *z, rmulti *x, rmulti *y);
// z=max2(x,y)
void libis_rmax2_rr_up(rmulti *z, rmulti *x, rmulti *y);
// z=min2(x,y)
void libis_rmin2_rr_down(rmulti *z, rmulti *x, rmulti *y);

/*
 * y=y+f(x)
 */
// y=y+abs(x)
void libis_radd_abs_r(rmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void radd_abs_d(rmulti *y, double x);
#endif
// y=y+abs(x)^2
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void radd_abs2_r(rmulti *y, rmulti *x);
void radd_abs2_d(rmulti *y, double x);
#endif

/*
 * z=z+f(x,y)
 */
// z=z+x*y
int libis_radd_mul_rr_exact(rmulti *z, rmulti *x, rmulti *y);
void libis_radd_mul_rr_ws(rmulti *z, rmulti *x, rmulti *y, int n_rws, rmulti **rws);  // n_rws>=1
void libis_radd_mul_rr(rmulti *z, rmulti *x, rmulti *y);
void libis_radd_mul_rd(rmulti *z, rmulti *x, double y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void radd_mul_dr(rmulti *z, double x, rmulti *y);
#endif
// z=z-x*y
int libis_rsub_mul_rr_exact(rmulti *z, rmulti *x, rmulti *y);
void libis_rsub_mul_rr_ws(rmulti *z, rmulti *x, rmulti *y, int n_rws, rmulti **rws);  // n_rws>=1
void libis_rsub_mul_rr(rmulti *z, rmulti *x, rmulti *y);
void libis_rsub_mul_rd(rmulti *z, rmulti *x, double y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rsub_mul_dd(rmulti *z, double x, double y);
#endif

/*
 * w=f(x,y,z)
 */
void libis_radd_abs_abs_abs_rrr(rmulti *z, rmulti *x0, rmulti *x1, rmulti *x2); // z=abs(x0)+abs(x1)+abs(x2)

/*
 * x <=> y
 */
int libis_cmp_rr(rmulti *x, rmulti *y);  // x<=>y
int libis_cmp_rd(rmulti *x, double y);   // x<=>y
int libis_cmp_dr(double x, rmulti *y);   // x<=>y
int libis_eq_rr(rmulti *x, rmulti *y);   // x==y
int libis_eq_rd(rmulti *x, double y);    // x==y
int libis_eq_dr(double x, rmulti *y);    // x==y
int libis_ne_rr(rmulti *x, rmulti *y);   // x!=y
int libis_ne_rd(rmulti *x, double y);    // x!=y
int libis_ne_dr(double x, rmulti *y);    // x!=y
int libis_gt_rr(rmulti *x, rmulti *y);   // x>y
int libis_gt_dr(double x, rmulti *y);    // x>y
int libis_gt_rd(rmulti *x, double y);    // x>y
int libis_ge_rr(rmulti *x, rmulti *y);   // x>=y
int libis_ge_dr(double x, rmulti *y);    // x>=y
int libis_ge_rd(rmulti *x, double y);    // x>=y
int libis_lt_rr(rmulti *x, rmulti *y);   // x<y
int libis_lt_dr(double x, rmulti *y);    // x<y
int libis_lt_rd(rmulti *x, double y);    // x<y
int libis_le_rr(rmulti *x, rmulti *y);   // x<=y
int libis_le_dr(double x, rmulti *y);    // x<=y
int libis_le_rd(rmulti *x, double y);    // x<=y

int libis_cmp_abs_rr(rmulti *x, rmulti *y); // abs(x)<=>abs(y)
int libis_eq_abs_rr(rmulti *x, rmulti *y);  // abs(x)==abs(y)
int libis_gt_abs_rr(rmulti *x, rmulti *y);  // abs(x)> abs(y)
int libis_ge_abs_rr(rmulti *x, rmulti *y);  // abs(x)>=abs(y)
int libis_lt_abs_rr(rmulti *x, rmulti *y);  // abs(x)< xabs(y)
int libis_le_abs_rr(rmulti *x, rmulti *y);  // abs(x)<=abs(y)
int libis_cmp_dist_rrr(rmulti *x, rmulti *y, rmulti *z); // abs(x-y)<=>z
int libis_cmp_dist_rdd(rmulti *x, double y, double z);   // abs(x-y)<=>z
int libis_eq_dist_rrr(rmulti *x, rmulti *y, rmulti *z);  // abs(x-y)==z
int libis_eq_dist_rdd(rmulti *x, double y, double z);    // abs(x-y)==z
int libis_ge_dist_rrr(rmulti *x, rmulti *y, rmulti *z);  // abs(x-y)>=z
int libis_ge_dist_rdd(rmulti *x, double y, double z);    // abs(x-y)>=z
int libis_gt_dist_rrr(rmulti *x, rmulti *y, rmulti *z);  // abs(x-y)> z
int libis_gt_dist_rdd(rmulti *x, double y, double z);    // abs(x-y)> z
int libis_le_dist_rrr(rmulti *x, rmulti *y, rmulti *z);  // abs(x-y)<=z
int libis_le_dist_rdd(rmulti *x, double y, double z);    // abs(x-y)<=z
int libis_lt_dist_rrr(rmulti *x, rmulti *y, rmulti *z);  // abs(x-y)< z
int libis_lt_dist_rdd(rmulti *x, double y, double z);    // abs(x-y)< z

#endif
