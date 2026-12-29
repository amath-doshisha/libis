/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_CMULTI_H
#define IS_CMULTI_H

#include<is_macros.h>
#include<is_dcomplex.h>
#include<is_rmulti.h>

/**
 @file  is_cmulti.h
 @brief 多倍長精度複素数型cmulti
 */

/**
 @brief 多倍長精度複素数構造体cmulti
 */
typedef struct {
  rmulti *r; /**< 実部 */
  rmulti *i; /**< 虚部 */
} cmulti_struct;

/**
 @brief 多倍長精度複素数型
 */
typedef cmulti_struct cmulti;
/** Return a new scalar or NULL. Caller owns the stream. */
cmulti *libis_complex_read_record(FILE *f);


/**
 @brief cmulit型の実部
 */
#define C_R(X) ((X)->r)

/**
 @brief cmulit型の虚部
 */
#define C_I(X) ((X)->i)

/*
 * constructions and destruction
 */
cmulti *libis_callocate(void);
cmulti *libis_callocate_prec(int prec);
cmulti *libis_callocate_clone(cmulti *y);
cmulti *libis_callocate_clone_r(rmulti *y);
cmulti *libis_cmfree(cmulti *x);
void libis_cround(cmulti *x, int prec);
void libis_cclone_c(cmulti *y, cmulti *x);
void libis_cclone_r(cmulti *y, rmulti *x);
void libis_cclone_rr(cmulti *y, rmulti *x_r, rmulti *x_i);
void libis_cswap(cmulti *x, cmulti *y);

/*
 * I/O
 */
void libis_cbin_save(cmulti *x, FILE *fid);
cmulti *libis_cbin_load(FILE *fid);

/*
 * member variables
 */
int libis_cget_prec(cmulti *x); // max(x_r.prec,y_i.prec)
int libis_cget_exp(cmulti *x);  // max(x_r.exp,y_i.exp)

/*
 * query
 */
int libis_cis_nan(cmulti *x);              // x==nan
int libis_cis_inf(cmulti *x);              // x==inf
int libis_cis_zero(cmulti *x);             // x==0
int libis_cis_number(cmulti *x);           // number?
int libis_cis_finite(cmulti *x);           // finite?
int libis_cis_real(cmulti *x);             // real number?
int libis_cis_pure_imaginary(cmulti *x);   // pure imaginary number?
int libis_cis_imaginary(cmulti *x);        // imaginary number?

/*
 * setting
 */
void libis_cset_nan(cmulti *x);                             // x=nan
void libis_cset_inf(cmulti *x, int sgn_r, int sgn_i);       // x=sgn_r*inf+i*sng_i*inf
void libis_cset_zero(cmulti *x);                            // x=0
void libis_cset_one(cmulti *x);                             // x=1
void libis_cset_one_neg(cmulti *x);                         // x=-1
void libis_cset_rand(cmulti *x);                            // x=rand()
void libis_cset_polar(cmulti *z, rmulti *r, rmulti *theta); // z=r*exp(i*theta)
void libis_cget_polar(rmulti *r, rmulti *theta, cmulti *z); // z=r*exp(i*theta)

/*
 * casting
 */
void     libis_cset_c(cmulti *y, cmulti *x);                 // cmulti <- cmulti
void     libis_cset_rr(cmulti *y, rmulti *x_r, rmulti *x_i); // cmulti <- (rmulti,rmulti)
void     libis_cset_z(cmulti *x, dcomplex value);                // cmulti <- dcomplex
dcomplex libis_cget_z(cmulti *x);                            // cmulti -> dcomplex
void     libis_cset_dd(cmulti *x, double real, double imag);     // cmulti <- (double,double)
void     libis_cset_r(cmulti *y, rmulti *x);                 // cmulti <- rmulti
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void     cget_r(rmulti *y, rmulti *x);                 // cmulti -> rmulti
#endif
void     libis_cset_d(cmulti *x, double real);                  // cmulti <- double
double   libis_cget_d(cmulti *x);                            // cmulti -> double
void     libis_cset_i(cmulti *x, int real);                     // cmulti <- int
int      libis_cget_i(cmulti *x);                            // cmulti -> int
void     libis_cset_s(cmulti *x, char *s);                   // cmulti <- char
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void     cget_s(char *y, cmulti *x);                   // cmulti -> char
#endif

/*
 * y=f(x)
 */
// y=intfloor(x)
void libis_cintfloor_c(cmulti *y, cmulti *x);
// y=intceil(x)
void libis_cintceil_c(cmulti *y, cmulti *x);
// y=intround(x)
void libis_cintround_c(cmulti *y, cmulti *x);
// y=inttrunc(x)
void libis_cinttrunc_c(cmulti *y, cmulti *x);
// y=conj(x)
void libis_cconj_c(cmulti *y, cmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cconj_r(cmulti *y, rmulti *x);
void cconj_z(cmulti *y, dcomplex x);
void cconj_d(cmulti *y, double x);
#endif
// y=real(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rreal_c(rmulti *y, cmulti *x);
void rreal_z(rmulti *y, dcomplex x);
#endif
// y=imag(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rimag_c(rmulti *y, cmulti *x);
void rimag_z(rmulti *y, dcomplex x);
#endif
// y=abs(x)
void libis_rabs_c_ws(rmulti *y, cmulti *x, int n_rws, rmulti **rws); // n_rws>=1
void libis_rabs_c(rmulti *y, cmulti *x);
// y=abs(x)^2
void libis_rabs2_c_ws(rmulti *y, cmulti *x, int n_rws, rmulti **rws); // n_rws>=1
void libis_rabs2_c(rmulti *y, cmulti *x);
// y=abs(x_r)+i*abs(x_i)
void libis_cabsc_c(cmulti *y, cmulti *x);
// y=max(abs(x_r),abs(x_i))
void libis_rmax_absc_c(rmulti *y, cmulti *x);
// y=-x
void libis_cneg_c(cmulti *y, cmulti *x);
void libis_cneg_r(cmulti *y, rmulti *x);
void libis_cneg_z(cmulti *y, dcomplex x);
void libis_cneg_d(cmulti *y, double x);
// y=1/x
void libis_cinv_c_ws(cmulti *z, cmulti *x, int n_rws, rmulti **rws, int n_cws, cmulti **cws); // n_rws>=2,n_cws>=1
void libis_cinv_c(cmulti *z, cmulti *x);
void libis_cinv_r(cmulti *z, rmulti *x);
void libis_cinv_z(cmulti *z, dcomplex x);
void libis_cinv_d(cmulti *z, double x);
// y=x/abs(x)
void libis_cnormalize_c(cmulti *y, cmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cnormalize_r(cmulti *y, rmulti *x);
void cnormalize_z(cmulti *y, dcomplex x);
void cnormalize_d(cmulti *y, double x);
#endif
// theta=arg(z)
void libis_rarg_c(rmulti *theta, cmulti *z);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rarg_z(rmulti *theta, dcomplex z);
#endif
// y=floor(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cfloor_c(cmulti *y, cmulti *x);
void cfloor_r(cmulti *y, rmulti *x);
void cfloor_z(cmulti *y, dcomplex x);
void cfloor_d(cmulti *y, double x);
#endif
// y=ceil(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cceil_c(cmulti *y, cmulti *x);
void cceil_r(cmulti *y, rmulti *x);
void cceil_z(cmulti *y, dcomplex x);
void cceil_d(cmulti *y, double x);
#endif
// y=trunc(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ctrunc_c(cmulti *y, cmulti *x);
void ctrunc_r(cmulti *y, rmulti *x);
void ctrunc_z(cmulti *y, dcomplex x);
void ctrunc_d(cmulti *y, double x);
#endif
// y=fix(x/a)*a, a=10^(floor(log10(abs(x)))-(digits-1))
void libis_ctrunc10_c(cmulti *y, cmulti *x, int digits);
// y=fix(x/a)*a, a=2^(floor(log2(abs(x)))-(digits-1))
void libis_ctrunc2_c(cmulti *y, cmulti *x, int digits);
// y=sqrt(x)
void libis_csqrt_c(cmulti *y, cmulti *x);
void libis_csqrt_r(cmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void csqrt_z(cmulti *y, dcomplex x);
void csqrt_d(cmulti *y, double x);
#endif
// y=exp(x)
void libis_cexp_c(cmulti *y, cmulti *x);
void libis_cexp_r(cmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cexp_z(cmulti *y, dcomplex x);
void cexp_d(cmulti *y, double x);
#endif
// y=exp2(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cexp2_c(cmulti *y, cmulti *x);
void cexp2_r(cmulti *y, rmulti *x);
void cexp2_z(cmulti *y, dcomplex x);
void cexp2_d(cmulti *y, double x);
#endif
// y=exp10(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cexp10_c(cmulti *y, cmulti *x);
void cexp10_r(cmulti *y, rmulti *x);
void cexp10_z(cmulti *y, dcomplex x);
void cexp10_d(cmulti *y, double x);
#endif
// y=log(x)
void libis_clog_c(cmulti *y, cmulti *x);
void libis_clog_r(cmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void clog_z(cmulti *y, dcomplex x);
void clog_d(cmulti *y, double x);
#endif
// y=log2(x)
void libis_clog2_c(cmulti *y, cmulti *x);
void libis_clog2_r(cmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void clog2_z(cmulti *y, dcomplex x);
void clog2_d(cmulti *y, double x);
#endif
// y=log10(x)
void libis_clog10_c(cmulti *y, cmulti *x);
void libis_clog10_r(cmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void clog10_z(cmulti *y, dcomplex x);
void clog10_d(cmulti *y, double x);
#endif
// y=sin(x)
void libis_csin_c(cmulti *y, cmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void csin_r(cmulti *y, rmulti *x);
void csin_z(cmulti *y, dcomplex x);
void csin_d(cmulti *y, double x);
#endif
// y=cos(x)
void libis_ccos_c(cmulti *y, cmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ccos_r(cmulti *y, rmulti *x);
void ccos_z(cmulti *y, dcomplex x);
void ccos_d(cmulti *y, double x);
#endif
// y=tan(x)
void libis_ctan_c(cmulti *y, cmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ctan_r(cmulti *y, rmulti *x);
void ctan_z(cmulti *y, dcomplex x);
void ctan_d(cmulti *y, double x);
#endif
// y=asin(x)
void libis_casin_r(cmulti *y, rmulti *x);
void libis_casin_r(cmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void casin_z(cmulti *y, dcomplex x);
void casin_d(cmulti *y, double x);
#endif
// y=asin(x)
void libis_casin_c(cmulti *y, cmulti *x);
void libis_casin_r(cmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void casin_z(cmulti *y, dcomplex x);
void casin_d(cmulti *y, double x);
#endif
// y=cos(x)
void libis_cacos_c(cmulti *y, cmulti *x);
void libis_cacos_r(cmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cacos_z(cmulti *y, dcomplex x);
void cacos_d(cmulti *y, double x);
#endif
// y=tan(x)
void libis_catan_c(cmulti *y, cmulti *x);
void libis_catan_r(cmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void catan_z(cmulti *y, dcomplex x);
void catan_d(cmulti *y, double x);
#endif
// y=sinh(x)
void libis_csinh_c(cmulti *y, cmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void csinh_r(cmulti *y, rmulti *x);
void csinh_z(cmulti *y, dcomplex x);
void csinh_d(cmulti *y, double x);
#endif
// y=cosh(x)
void libis_ccosh_c(cmulti *y, cmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ccosh_r(cmulti *y, rmulti *x);
void ccosh_z(cmulti *y, dcomplex x);
void ccosh_d(cmulti *y, double x);
#endif
// y=tanh(x)
void libis_ctanh_c(cmulti *y, cmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void ctanh_r(cmulti *y, rmulti *x);
void ctanh_z(cmulti *y, dcomplex x);
void ctanh_d(cmulti *y, double x);
#endif
// y=asinh(x)
void libis_casinh_c(cmulti *y, cmulti *x);
void libis_casinh_r(cmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void casinh_z(cmulti *y, dcomplex x);
void casinh_d(cmulti *y, double x);
#endif
// y=acosh(x)
void libis_cacosh_c(cmulti *y, cmulti *x);
void libis_cacosh_r(cmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cacosh_z(cmulti *y, dcomplex x);
void cacosh_d(cmulti *y, double x);
#endif
// y=atanh(x)
void libis_catanh_c(cmulti *y, cmulti *x);
void libis_catanh_r(cmulti *y, rmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void catanh_z(cmulti *y, dcomplex x);
void catanh_d(cmulti *y, double x);
#endif
// z=x^n
void libis_cpow_ci(cmulti *y, cmulti *x, int n);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cpow_ri(cmulti *y, rmulti *x, int n);
void cpow_zi(cmulti *y, dcomplex x, int n);
void cpow_di(cmulti *y, double x, int n);
#endif
// y=x*2^n
void libis_cmul_2exp(cmulti *y, cmulti *x, int nr, int ni);
// y=x/2^n
void libis_cdiv_2exp(cmulti *y, cmulti *x, int nr, int ni);

/*
 * z=f(x,y)
 */
// z=x+y
void libis_cadd_cc(cmulti *z, cmulti *x, cmulti *y);
void libis_cadd_cz(cmulti *z, cmulti *x, dcomplex y);
void libis_cadd_zc(cmulti *z, dcomplex x, cmulti *y);
void libis_cadd_cr(cmulti *z, cmulti *x, rmulti *y);
void libis_cadd_rc(cmulti *z, rmulti *x, cmulti *y);
void libis_cadd_cd(cmulti *z, cmulti *x, double y);
void libis_cadd_dc(cmulti *z, double x, cmulti *y);
void libis_cadd_rz(cmulti *z, rmulti *x, dcomplex y);
void libis_cadd_zr(cmulti *z, dcomplex x, rmulti *y);
// z=x-y
void libis_csub_cc(cmulti *z, cmulti *x, cmulti *y);
void libis_csub_cz(cmulti *z, cmulti *x, dcomplex y);
void libis_csub_zc(cmulti *z, dcomplex x, cmulti *y);
void libis_csub_cr(cmulti *z, cmulti *x, rmulti *y);
void libis_csub_rc(cmulti *z, rmulti *x, cmulti *y);
void libis_csub_cd(cmulti *z, cmulti *x, double y);
void libis_csub_dc(cmulti *z, double x, cmulti *y);
void libis_csub_rz(cmulti *z, rmulti *x, dcomplex y);
void libis_csub_zr(cmulti *z, dcomplex x, rmulti *y);
// z=x*y
void libis_cmul_cc_ws(cmulti *z, cmulti *x, cmulti *y, int n_rws, rmulti **rws, int n_cws, cmulti **cws);  // n_rws>=1,n_cws>=1
void libis_cmul_cc(cmulti *z, cmulti *x, cmulti *y);
void libis_cmul_cz(cmulti *z, cmulti *x, dcomplex y);
void libis_cmul_zc(cmulti *z, dcomplex x, cmulti *y);
void libis_cmul_cr(cmulti *z, cmulti *x, rmulti *y);
void libis_cmul_rc(cmulti *z, rmulti *x, cmulti *y);
void libis_cmul_cd(cmulti *z, cmulti *x, double y);
void libis_cmul_dc(cmulti *z, double x, cmulti *y);
void libis_cmul_rz(cmulti *z, rmulti *x, dcomplex y);
void libis_cmul_zr(cmulti *z, dcomplex x, rmulti *y);
// z=conj(x)*y
void libis_cdot_cc(cmulti *z, cmulti *x, cmulti *y);
void libis_cdot_cz(cmulti *z, cmulti *x, dcomplex y);
void libis_cdot_zc(cmulti *z, dcomplex x, cmulti *y);
void libis_cdot_cr(cmulti *z, cmulti *x, rmulti *y);
void libis_cdot_rc(cmulti *z, rmulti *x, cmulti *y);
void libis_cdot_cd(cmulti *z, cmulti *x, double y);
void libis_cdot_dc(cmulti *z, double x, cmulti *y);
void libis_cdot_rz(cmulti *z, rmulti *x, dcomplex y);
void libis_cdot_zr(cmulti *z, dcomplex x, rmulti *y);
// z=x/y
void libis_cdiv_cc(cmulti *z, cmulti *x, cmulti *y);
void libis_cdiv_cz(cmulti *z, cmulti *x, dcomplex y);
void libis_cdiv_zc(cmulti *z, dcomplex x, cmulti *y);
void libis_cdiv_cr(cmulti *z, cmulti *x, rmulti *y);
void libis_cdiv_rc(cmulti *z, rmulti *x, cmulti *y);
void libis_cdiv_cd(cmulti *z, cmulti *x, double y);
void libis_cdiv_dc(cmulti *z, double x, cmulti *y);
void libis_cdiv_rz(cmulti *z, rmulti *x, dcomplex y);
void libis_cdiv_zr(cmulti *z, dcomplex x, rmulti *y);
// z=x^y
void libis_cpow_cc(cmulti *z, cmulti *x, cmulti *y);
void libis_cpow_cz(cmulti *z, cmulti *x, dcomplex y);
void libis_cpow_zc(cmulti *z, dcomplex x, cmulti *y);
void libis_cpow_cr(cmulti *z, cmulti *x, rmulti *y);
void libis_cpow_rc(cmulti *z, rmulti *x, cmulti *y);
void libis_cpow_rr(cmulti *z, rmulti *x, rmulti *y);
void libis_cpow_cd(cmulti *z, cmulti *x, double y);
void libis_cpow_dc(cmulti *z, double x, cmulti *y);
void libis_cpow_rz(cmulti *z, rmulti *x, dcomplex y);
void libis_cpow_zr(cmulti *z, dcomplex x, rmulti *y);
// z=abs(x-y)
void libis_rabs_sub_cc(rmulti *z, cmulti *x, cmulti *y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rabs_sub_cz(rmulti *z, cmulti *x, dcomplex y);
void rabs_sub_zc(rmulti *z, dcomplex x, cmulti *y);
#endif
void libis_rabs_sub_cr(rmulti *z, cmulti *x, rmulti *y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void rabs_sub_rc(rmulti *z, rmulti *x, cmulti *y);
void rabs_sub_cd(rmulti *z, cmulti *x, double y);
void rabs_sub_dc(rmulti *z, double x, cmulti *y);
void rabs_sub_rz(rmulti *z, rmulti *x, dcomplex y);
void rabs_sub_zr(rmulti *z, dcomplex x, rmulti *y);
#endif
// z=abs(x)+abs(y)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void radd_abs_abs_cc(rmulti *z, cmulti *x, cmulti *y);
void radd_abs_abs_cz(rmulti *z, cmulti *x, dcomplex y);
void radd_abs_abs_zc(rmulti *z, dcomplex x, cmulti *y);
void radd_abs_abs_cr(rmulti *z, cmulti *x, rmulti *y);
void radd_abs_abs_rc(rmulti *z, rmulti *x, cmulti *y);
void radd_abs_abs_cd(rmulti *z, cmulti *x, double y);
void radd_abs_abs_dc(rmulti *z, double x, cmulti *y);
void radd_abs_abs_rz(rmulti *z, rmulti *x, dcomplex y);
void radd_abs_abs_zr(rmulti *z, dcomplex x, rmulti *y);
#endif
// z=10^(floor(log10(abs(x))-y))
void libis_cexp10_floor_log10_abs_sub_cd(cmulti *z, cmulti *x, double y);
// z=2^(floor(log2(abs(x))-y))
void libis_cexp2_floor_log2_abs_sub_cd(cmulti *z, cmulti *x, double y);
// z=max2(x,y)
void libis_cmax2_cc(cmulti *z, cmulti *x, cmulti *y);
// z=min2(x,y)
void libis_cmin2_cc(cmulti *z, cmulti *x, cmulti *y);

/*
 * y=y+f(x)
 */
// y=y+abs(x)
void libis_radd_abs_c(rmulti *y, cmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void radd_abs_z(rmulti *y, dcomplex x);
#endif
// y=y+abs(x)^2
void libis_radd_abs2_c(rmulti *y, cmulti *x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void radd_abs2_z(rmulti *y, dcomplex x);
#endif

/*
 * z=z+f(x,y)
 */
// z=z+x*y
void libis_cadd_mul_cc(cmulti *z, cmulti *x, cmulti *y);
void libis_cadd_mul_cr(cmulti *z, cmulti *x, rmulti *y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cadd_mul_rc(cmulti *z, rmulti *x, cmulti *y);
#endif
void libis_cadd_mul_cz(cmulti *z, cmulti *x, dcomplex y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cadd_mul_zc(cmulti *z, dcomplex x, cmulti *y);
#endif
void libis_cadd_mul_cd(cmulti *z, cmulti *x, double y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cadd_mul_dc(cmulti *z, double x, cmulti *y);
void cadd_mul_rz(cmulti *z, rmulti *x, dcomplex y);
void cadd_mul_zr(cmulti *z, dcomplex x, rmulti *y);
#endif
// z=z-x*y
void libis_csub_mul_cc_ws(cmulti *z, cmulti *x, cmulti *y, int n_rws, rmulti **rws, int n_cws, cmulti **cws);  // n_rws>=1,n_cws>=2
void libis_csub_mul_cc(cmulti *z, cmulti *x, cmulti *y);
void libis_csub_mul_cr(cmulti *z, cmulti *x, rmulti *y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void csub_mul_rc(cmulti *z, rmulti *x, cmulti *y);
#endif
void libis_csub_mul_cz(cmulti *z, cmulti *x, dcomplex y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void csub_mul_zc(cmulti *z, dcomplex x, cmulti *y);
#endif
void libis_csub_mul_cd(cmulti *z, cmulti *x, double y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void csub_mul_dc(cmulti *z, double x, cmulti *y);
void csub_mul_rz(cmulti *z, rmulti *x, dcomplex y);
void csub_mul_zr(cmulti *z, dcomplex x, rmulti *y);
#endif
// z=z+conj(x)*y
void libis_cadd_dot_cc(cmulti *z, cmulti *x, cmulti *y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cadd_dot_cr(cmulti *z, cmulti *x, rmulti *y);
void cadd_dot_rc(cmulti *z, rmulti *x, cmulti *y);
#endif
void libis_cadd_dot_cz(cmulti *z, cmulti *x, dcomplex y);
void libis_cadd_dot_zc(cmulti *z, dcomplex x, cmulti *y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void cadd_dot_cd(cmulti *z, cmulti *x, double y);
void cadd_dot_dc(cmulti *z, double x, cmulti *y);
void cadd_dot_rz(cmulti *z, rmulti *x, dcomplex y);
void cadd_dot_zr(cmulti *z, dcomplex x, rmulti *y);
#endif
// z=z-conj(x)*y
void libis_csub_dot_cc(cmulti *z, cmulti *x, cmulti *y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void csub_dot_cr(cmulti *z, cmulti *x, rmulti *y);
void csub_dot_rc(cmulti *z, rmulti *x, cmulti *y);
#endif
void libis_csub_dot_cz(cmulti *z, cmulti *x, dcomplex y);
void libis_csub_dot_zc(cmulti *z, dcomplex x, cmulti *y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
void csub_dot_cd(cmulti *z, cmulti *x, double y);
void csub_dot_dc(cmulti *z, double x, cmulti *y);
void csub_dot_rz(cmulti *z, rmulti *x, dcomplex y);
void csub_dot_zr(cmulti *z, dcomplex x, rmulti *y);
#endif

/*
 * x<=>y
 */
void libis_ccmp_set_real_imag(void);
void libis_ccmp_set_abs_arg(void);
int libis_ccmp_get_type(void);
// x<=>y
int libis_cmp_cc(cmulti *x, cmulti *y);
int libis_cmp_cz(cmulti *x, dcomplex y);
int libis_cmp_zc(dcomplex x, cmulti *y);
int libis_cmp_cr(cmulti *x, rmulti *y);
int libis_cmp_rc(rmulti *x, cmulti *y);
int libis_cmp_cd(cmulti *x, double y);
int libis_cmp_dc(double x, cmulti *y);
int libis_cmp_rz(rmulti *x, dcomplex y);
int libis_cmp_zr(dcomplex x, rmulti *y);
// x==y
int libis_eq_cc(cmulti *x, cmulti *y);
int libis_eq_cz(cmulti *x, dcomplex y);
int libis_eq_zc(dcomplex x, cmulti *y);
int libis_eq_cr(cmulti *x, rmulti *y);
int libis_eq_rc(rmulti *x, cmulti *y);
int libis_eq_cd(cmulti *x, double y);
int libis_eq_dc(double x, cmulti *y);
int libis_eq_rz(rmulti *x, dcomplex y);
int libis_eq_zr(dcomplex x, rmulti *y);
// x!=y
int libis_ne_cc(cmulti *x, cmulti *y);
int libis_ne_cz(cmulti *x, dcomplex y);
int libis_ne_zc(dcomplex x, cmulti *y);
int libis_ne_cr(cmulti *x, rmulti *y);
int libis_ne_rc(rmulti *x, cmulti *y);
int libis_ne_cd(cmulti *x, double y);
int libis_ne_dc(double x, cmulti *y);
int libis_ne_rz(rmulti *x, dcomplex y);
int libis_ne_zr(dcomplex x, rmulti *y);
// x>y
int libis_gt_cc(cmulti *x, cmulti *y);
int libis_gt_rc(rmulti *x, cmulti *y);
int libis_gt_cr(cmulti *x, rmulti *y);
int libis_gt_zc(dcomplex x, cmulti *y);
int libis_gt_cz(cmulti *x, dcomplex y);
int libis_gt_dc(double x, cmulti *y);
int libis_gt_cd(cmulti *x, double y);
int libis_gt_rz(rmulti *x, dcomplex y);
int libis_gt_zr(dcomplex x, rmulti *y);
// x>=y
int libis_ge_cc(cmulti *x, cmulti *y);
int libis_ge_rc(rmulti *x, cmulti *y);
int libis_ge_cr(cmulti *x, rmulti *y);
int libis_ge_zc(dcomplex x, cmulti *y);
int libis_ge_cz(cmulti *x, dcomplex y);
int libis_ge_dc(double x, cmulti *y);
int libis_ge_cd(cmulti *x, double y);
int libis_ge_rz(rmulti *x, dcomplex y);
int libis_ge_zr(dcomplex x, rmulti *y);
// x<y
int libis_lt_cc(cmulti *x, cmulti *y);
int libis_lt_rc(rmulti *x, cmulti *y);
int libis_lt_cr(cmulti *x, rmulti *y);
int libis_lt_zc(dcomplex x, cmulti *y);
int libis_lt_cz(cmulti *x, dcomplex y);
int libis_lt_dc(double x, cmulti *y);
int libis_lt_cd(cmulti *x, double y);
int libis_lt_rz(rmulti *x, dcomplex y);
int libis_lt_zr(dcomplex x, rmulti *y);
// x<=y
int libis_le_cc(cmulti *x, cmulti *y);
int libis_le_rc(rmulti *x, cmulti *y);
int libis_le_cr(cmulti *x, rmulti *y);
int libis_le_zc(dcomplex x, cmulti *y);
int libis_le_cz(cmulti *x, dcomplex y);
int libis_le_dc(double x, cmulti *y);
int libis_le_cd(cmulti *x, double y);
int libis_le_rz(rmulti *x, dcomplex y);
int libis_le_zr(dcomplex x, rmulti *y);
// others
int libis_cmp_abs_cc(cmulti *x, cmulti *y); // abs(x)<=>abs(y)
int libis_eq_abs_cc(cmulti *x, cmulti *y);  // abs(x)==abs(y)
int libis_gt_abs_cc(cmulti *x, cmulti *y);  // abs(x)>abs(y)
int libis_ge_abs_cc(cmulti *x, cmulti *y);  // abs(x)>=abs(y)
int libis_lt_abs_cc(cmulti *x, cmulti *y);  // abs(x)<abs(y)
int libis_le_abs_cc(cmulti *x, cmulti *y);  // abs(x)<=abs(y)
int libis_ceq_cc(cmulti *x, cmulti *y);     // x.r==y.r && x.i==y.i
int libis_cgt_cc(cmulti *x, cmulti *y);     // x.r> y.r && x.i> y.i
int libis_cge_cc(cmulti *x, cmulti *y);     // x.r>=y.r && x.i>=y.i
int libis_clt_cc(cmulti *x, cmulti *y);     // x.r< y.r && x.i< y.i
int libis_cle_cc(cmulti *x, cmulti *y);     // x.r<=y.r && x.i<=y.i

void libis_cconj_c_clone(cmulti *y, cmulti *x);
#endif

