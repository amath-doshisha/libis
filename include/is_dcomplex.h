/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef IS_COMPLEX_H
#define IS_COMPLEX_H

/**
 @file   is_dcomplex.h
 @brief  倍精度複素数構造体dcomplex
 */

/**
 @brief 倍精度複素数構造体dcomplex
 */
typedef struct {
  double r; /**< 実部 */
  double i; /**< 虚部 */
} dcomplex;


/*
 * query
 */
int libis_dis_nan(double x);       // x==nan
int libis_dis_inf(double x);       // x==inf
int libis_dis_finite(double x);    // finite?
int libis_dis_number(double x);    // number?
int libis_dis_zero(double x);      // x==0
int libis_dis_positive(double x);  // x > 0
int libis_dis_negative(double x);  // x < 0
int libis_dis_integer(double x);   // integer?
int libis_zis_nan(dcomplex x);              // z==nan
int libis_zis_inf(dcomplex x);              // z==inf
int libis_zis_finite(dcomplex x);           // finite
int libis_zis_number(dcomplex x);           // number?
int libis_zis_zero(dcomplex x);             // z==0
int libis_zis_real(dcomplex x);             // real number?
int libis_zis_pure_imaginary(dcomplex x);   // pure imaginary number?
int libis_zis_imaginary(dcomplex x);        // imaginary number?

/*
 * setting
 */
dcomplex libis_zset_polar(double r, double theta);           // z=r*exp(i*theta)
void libis_zget_polar(double *r, double *theta, dcomplex z); // z=r*exp(i*theta)

/*
 * y=f(x)
 */
// y=get_exp(x)
int libis_zget_exp(dcomplex x);
// y=conj(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zconj_z(dcomplex x);
dcomplex zconj_d(double x);
double   dconj_d(double x);
#endif
// y=real(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double dreal_z(dcomplex x);
double dreal_d(double x);
#endif
// y=imag(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double dimag_z(dcomplex x);
double dimag_d(double x);
#endif
// y=abs(x)
double libis_dabs_z(dcomplex x);
double libis_dabs_d(double x);
// y=abs(x)^2
double libis_dabs2_z(dcomplex x);
double libis_dabs2_d(double x);
// y=abs(x_r)+i*abs(x_i)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zabsc_z(dcomplex x);
double   dabsc_d(double x);
#endif
// y=max(abs(x_r),abs(x_i))
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double dmax_absc_z(dcomplex x);
#endif
// y=-x
dcomplex libis_zneg_z(dcomplex x);
dcomplex libis_zneg_d(double x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double   dneg_d(double x);
#endif
// y=1/x
dcomplex libis_zinv_z(dcomplex x);
dcomplex libis_zinv_d(double x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double   dinv_d(double x);
#endif
// y=x/|x|
dcomplex libis_znormalize_z(dcomplex x);
dcomplex libis_znormalize_d(double x);
// theta=arg(z)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double darg_z(dcomplex z);
double darg_d(double z);
#endif
// y=floor(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zfloor_z(dcomplex x);
dcomplex zfloor_d(double x);
double dfloor_d(double x);
#endif
// y=ceil(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zceil_z(dcomplex x);
dcomplex zceil_d(double x);
double dceil_d(double x);
#endif
// y=trunc(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex ztrunc_z(dcomplex x);
double dtrunc_d(double x);
#endif
// y=fix(x/a)*a, a=10^(floor(log10(abs(x)))-(digits-1))
dcomplex libis_ztrunc10_z(dcomplex x, int digits);
double   libis_dtrunc10_d(double   x, int digits);
// y=fix(x/a)*a, a=2^(floor(log2(abs(x)))-(digits-1))
dcomplex libis_ztrunc2_z(dcomplex x, int digits);
double   libis_dtrunc2_d(double   x, int digits);
// y=sqrt(x)
dcomplex libis_zsqrt_z(dcomplex x);
dcomplex libis_zsqrt_d(double x);
double libis_dsqrt_d(double x);
// y=exp(x)
dcomplex libis_zexp_z(dcomplex x);
dcomplex libis_zexp_d(double x);
double libis_dexp_d(double x);
// y=exp2(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zexp2_z(dcomplex x);
dcomplex zexp2_d(double x);
double dexp2_d(double x);
#endif
// y=exp10(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zexp10_z(dcomplex x);
dcomplex zexp10_d(double x);
double dexp10_d(double x);
#endif
// y=log(x)
dcomplex libis_zlog_z(dcomplex x);
dcomplex libis_zlog_d(double x);
double libis_dlog_d(double x);
// y=log2(x)
dcomplex libis_zlog2_z(dcomplex x);
dcomplex libis_zlog2_d(double x);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double dlog2_d(double x);
#endif
// y=log10(x)
dcomplex libis_zlog10_z(dcomplex x);
dcomplex libis_zlog10_d(double x);
double libis_dlog10_d(double x);
// y=sin(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zsin_z(dcomplex x);
dcomplex zsin_d(double x);
double dsin_d(double x);
#endif
// y=cos(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zcos_z(dcomplex x);
dcomplex zcos_d(double x);
double dcos_d(double x);
#endif
// y=tan(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex ztan_z(dcomplex x);
dcomplex ztan_d(double x);
double dtan_d(double x);
#endif
// y=sec(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zsec_z(dcomplex x);
dcomplex zsec_d(double x);
double dsec_d(double x);
#endif
// y=csc(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zcsc_z(dcomplex x);
dcomplex zcsc_d(double x);
double dcsc_d(double x);
#endif
// y=cot(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zcot_z(dcomplex x);
dcomplex zcot_d(double x);
double dcot_d(double x);
#endif
// y=asin(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zasin_z(dcomplex x);
dcomplex zasin_d(double x);
double dasin_d(double x);
#endif
// y=acos(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zacos_z(dcomplex x);
dcomplex zacos_d(double x);
double dacos_d(double x);
#endif
// y=atan(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zatan_z(dcomplex x);
dcomplex zatan_d(double x);
double datan_d(double x);
#endif
// y=sinh(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zsinh_z(dcomplex x);
dcomplex zsinh_d(double x);
double dsinh_d(double x);
#endif
// y=cosh(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zcosh_z(dcomplex x);
dcomplex zcosh_d(double x);
double dcosh_d(double x);
#endif
// y=tanh(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex ztanh_z(dcomplex x);
dcomplex ztanh_d(double x);
double dtanh_d(double x);
#endif
// y=asinh(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zasinh_z(dcomplex x);
dcomplex zasinh_d(double x);
double dasinh_d(double x);
#endif
// y=acosh(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zacosh_z(dcomplex x);
dcomplex zacosh_d(double x);
double dacosh_d(double x);
#endif
// y=atanh(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zatanh_z(dcomplex x);
dcomplex zatanh_d(double x);
double datanh_d(double x);
#endif
// z=x^n
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zpow_z(dcomplex x, int n);
double   dpow_d(double x, int n);
#endif

/*
 * z=f(x,y)
 */
// z=x+y
dcomplex libis_zadd_zz(dcomplex x, dcomplex y);
dcomplex libis_zadd_zd(dcomplex x, double y);
dcomplex libis_zadd_dz(double x, dcomplex y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double   dadd_dd(double x, double y);
#endif
// z=x-y
dcomplex libis_zsub_zz(dcomplex x, dcomplex y);
dcomplex libis_zsub_zd(dcomplex x, double y);
dcomplex libis_zsub_dz(double x, dcomplex y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double   dsub_dd(double x, double y);
#endif
// z=x*y
dcomplex libis_zmul_zz(dcomplex x, dcomplex y);
dcomplex libis_zmul_zd(dcomplex x, double y);
dcomplex libis_zmul_dz(double x, dcomplex y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double   dmul_dd(double x, double y);
#endif
// z=conj(x)*y
dcomplex libis_zdot_zz(dcomplex x, dcomplex y);
dcomplex libis_zdot_zd(dcomplex x, double y);
dcomplex libis_zdot_dz(double x, dcomplex y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double   ddot_dd(double x, double y);
#endif
// z=x/y
dcomplex libis_zdiv_zz(dcomplex x, dcomplex y);
dcomplex libis_zdiv_zd(dcomplex x, double y);
dcomplex libis_zdiv_dz(double x, dcomplex y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double   ddiv_dd(double x, double y);
#endif
// z=x^y
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zpow_zz(dcomplex x, dcomplex y);
#endif
dcomplex libis_zpow_zd(dcomplex x, double y);
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zpow_dz(double x, dcomplex y);
double   dpow_dd(double x, double y);
#endif
// z=abs(x-y)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double dabs_sub_zz(dcomplex x, dcomplex y);
double dabs_sub_zd(dcomplex x, double y);
double dabs_sub_dz(double x, dcomplex y);
double dabs_sub_dd(double x, double y);
#endif
// z=abs(x)+abs(y)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double dadd_abs_abs_zz(dcomplex x, dcomplex y);
double dadd_abs_abs_zd(dcomplex x, double y);
double dadd_abs_abs_dz(double x, dcomplex y);
double dadd_abs_abs_dd(double x, double y);
#endif
// x=max2(x,y)
double   libis_dmax2_dd(double   x, double   y);
dcomplex libis_zmax2_dd(double   x, double   y);
dcomplex libis_zmax2_zd(dcomplex x, double   y);
dcomplex libis_zmax2_dz(double   x, dcomplex y);
dcomplex libis_zmax2_zz(dcomplex x, dcomplex y);
// x=min2(x,y)
double   libis_dmin2_dd(double   x, double   y);
dcomplex libis_zmin2_dd(double   x, double   y);
dcomplex libis_zmin2_zd(dcomplex x, double   y);
dcomplex libis_zmin2_dz(double   x, dcomplex y);
dcomplex libis_zmin2_zz(dcomplex x, dcomplex y);

/*
 * y=y+f(x)
 */
// y=y+abs(x)
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double dadd_abs_z(double y, dcomplex x);
double dadd_abs_d(double y, double x);
#endif
// y=y+abs(x)^2
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
double dadd_abs2_z(double y, dcomplex x);
double dadd_abs2_d(double y, double x);
#endif

/*
 * z=z+f(x,y)
 */
// z=z+x*y
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zadd_mul_zz(dcomplex z, dcomplex x, dcomplex y);
dcomplex zadd_mul_zd(dcomplex z, dcomplex x, double y);
dcomplex zadd_mul_dz(dcomplex z, double x, dcomplex y);
dcomplex dadd_mul_dd(double z, dcomplex x, dcomplex y);
#endif
// z=z-x*y
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zsub_mul_zz(dcomplex z, dcomplex x, dcomplex y);
dcomplex zsub_mul_zd(dcomplex z, dcomplex x, double y);
dcomplex zsub_mul_dz(dcomplex z, double x, dcomplex y);
dcomplex dsub_mul_dd(double z, dcomplex x, dcomplex y);
#endif
// z=z+conj(x)*y
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zadd_dot_zz(dcomplex z, dcomplex x, dcomplex y);
dcomplex zadd_dot_zd(dcomplex z, dcomplex x, double y);
dcomplex zadd_dot_dz(dcomplex z, double x, dcomplex y);
dcomplex dadd_dot_dd(double z, dcomplex x, dcomplex y);
#endif
// z=z-conj(x)*y
#ifdef LIBIS_DECLARE_UNIMPLEMENTED
dcomplex zsub_dot_zz(dcomplex z, dcomplex x, dcomplex y);
dcomplex zsub_dot_zd(dcomplex z, dcomplex x, double y);
dcomplex zsub_dot_dz(dcomplex z, double x, dcomplex y);
dcomplex dsub_dot_dd(double z, dcomplex x, dcomplex y);
#endif

/*
 * x<=>y
 */
void libis_zcmp_set_real_imag(void); // dcomplex型の値の比較 x<=>y を実部，虚部で判定
void libis_zcmp_set_abs_arg(void);   // dcomplex型の値の比較 x<=>y を絶対値，偏角で判定
int libis_zcmp_get_type(void);       // dcomplex型の値の比較 x<=>y の方法の取得
int libis_cmp_zz(dcomplex x, dcomplex y); // x<=>y
int libis_cmp_zd(dcomplex x, double y);   // x<=>y
int libis_cmp_dz(double x, dcomplex y);   // x<=>y
int libis_cmp_dd(double x, double y);     // x<=>y
int libis_eq_zz(dcomplex x, dcomplex y);  // x==y
int libis_eq_zd(dcomplex x, double y);    // x==y
int libis_eq_dz(double x, dcomplex y);    // x==y
int libis_eq_dd(double x, double y);      // x==y
int libis_ne_zz(dcomplex x, dcomplex y);  // x!=y
int libis_ne_zd(dcomplex x, double y);    // x!=y
int libis_ne_dz(double x, dcomplex y);    // x!=y
int libis_ne_dd(double x, double y);      // x!=y
int libis_gt_zz(dcomplex x, dcomplex y);  // x>y
int libis_gt_zd(dcomplex x, double y);    // x>y
int libis_gt_dz(double x, dcomplex y);    // x>y
int libis_gt_dd(double x, double y);      // x>y
int libis_ge_zz(dcomplex x, dcomplex y);  // x>=y
int libis_ge_zd(dcomplex x, double y);    // x>=y
int libis_ge_dz(double x, dcomplex y);    // x>=y
int libis_ge_dd(double x, double y);      // x>=y
int libis_lt_zz(dcomplex x, dcomplex y);  // x<y
int libis_lt_zd(dcomplex x, double y);    // x<y
int libis_lt_dz(double x, dcomplex y);    // x<y
int libis_lt_dd(double x, double y);      // x<y
int libis_le_zz(dcomplex x, dcomplex y);  // x<=y
int libis_le_zd(dcomplex x, double y);    // x<=y
int libis_le_dz(double x, dcomplex y);    // x<=y
int libis_le_dd(double x, double y);      // x<=y

#endif
