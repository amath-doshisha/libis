/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<float.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_dcomplex.h"

/**
 @file   dcomplex.c
 @brief  倍精度複素数構造体 dcomplex に関する関数の定義
 */


/////////////////////////////////////////////

/** @name dcomplex型の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Convert to radius and angle `r = |z|, theta = arg(z)`.
 @param[out] r Radius.
 @param[out] theta Angle in radians.
 @param[in] z Operand z.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. Native floating-point values use double.
 @code{.c}
 libis_zget_polar(r, theta, z);
 @endcode
 @see libis_dabs_z()
 @else
 @brief 極座標への変換 `r = |z|, theta = arg(z)`。
 @param[out] r 動径。
 @param[out] theta 偏角（ラジアン）。
 @param[in] z 被演算数 z。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_zget_polar(r, theta, z);
 @endcode
 @see libis_dabs_z()
 @endif
 */
void libis_zget_polar(double *r, double *theta, dcomplex z)
{
  (*r)=libis_dabs_z(z);
  (*theta)=atan2(Z_I(z),Z_R(z));
}

/**
 @if en
 @brief Convert polar coordinates to Cartesian form `r * exp(i theta)`.
 @param[in] r Polar radius.
 @param[in] theta Angle in radians.
 @return Convert polar coordinates to Cartesian form (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zset_polar(r, theta);
 @endcode
 @see ISO C, math.h
 @else
 @brief 極座標から直交座標への変換 `r * exp(i theta)`。
 @param[in] r 極座標の動径。
 @param[in] theta 偏角（ラジアン）。
 @return 極座標から直交座標への変換（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zset_polar(r, theta);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zset_polar(double r, double theta)
{
  dcomplex z;
  Z_R(z)=r*cos(theta);
  Z_I(z)=r*sin(theta);
  return z;
}

/** @} */

/////////////////////////////////////////////

/** @name dcomplex型に関する関数 y=f(x) */
/** @{ */


/**
 @if en
 @brief Binary exponent.
 @param[in] x Input value.
 @return frexp exponent of the largest absolute component, or zero for zero or nonfinite input.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_zget_exp(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 二進指数。
 @param[in] x 入力値。
 @return 成分の絶対値の最大値に対する frexp の指数。ゼロまたは非有限値では 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_zget_exp(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_zget_exp(dcomplex x)
{
  if(!isfinite(Z_R(x)) || !isfinite(Z_I(x))) return 0;
  int exponent;
  frexp(fmax(fabs(Z_R(x)),fabs(Z_I(x))),&exponent);
  return exponent;
}


/**
 @if en
 @brief Decimal digit adjustment.
 @param[in] x Input value.
 @param[in] digits Significant digits per component. Nonpositive counts give signed zero for finite values.
 @return Truncation toward zero using a double-precision decimal step. Rounding can affect the last digit. A zero step, a nonfinite component or digits ≥ 17 leaves that component unchanged.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = libis_dtrunc10_d(x, digits);
 @endcode
 @see ISO C, math.h
 @else
 @brief 十進桁数の調整。
 @param[in] x 入力値。
 @param[in] digits 成分ごとの有効桁数。0 以下なら有限値を符号付きゼロにする。
 @return 倍精度で求めた十進の刻み幅でゼロ方向に切り捨てた値。丸めにより末尾の桁が変わる場合がある。刻み幅が 0、成分が非有限、または digits が 17 以上なら、その成分は元の値を保つ。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_dtrunc10_d(x, digits);
 @endcode
 @see ISO C, math.h
 @endif
 */
double libis_dtrunc10_d(double x, int digits)
{
  if(!isfinite(x) || x==0 || digits>=17) return x;
  if(digits<=0) return copysign(0.0,x);
  double unit=pow(10.0,floor(log10(fabs(x)))-digits+1);
  if(unit>fabs(x)) unit*=0.1;
  if(unit==0) return x;
  return trunc(x/unit)*unit;
}

/**
 @if en
 @brief Decimal digit adjustment.
 @param[in] x Input value.
 @param[in] digits Significant digits per component. Nonpositive counts give signed zero for finite values.
 @return Truncation toward zero using a double-precision decimal step. Rounding can affect the last digit. A zero step, a nonfinite component or digits ≥ 17 leaves that component unchanged.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_ztrunc10_z(x, digits);
 @endcode
 @see libis_dtrunc10_d()
 @else
 @brief 十進桁数の調整。
 @param[in] x 入力値。
 @param[in] digits 成分ごとの有効桁数。0 以下なら有限値を符号付きゼロにする。
 @return 倍精度で求めた十進の刻み幅でゼロ方向に切り捨てた値。丸めにより末尾の桁が変わる場合がある。刻み幅が 0、成分が非有限、または digits が 17 以上なら、その成分は元の値を保つ。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_ztrunc10_z(x, digits);
 @endcode
 @see libis_dtrunc10_d()
 @endif
 */
dcomplex libis_ztrunc10_z(dcomplex x, int digits)
{
  dcomplex y;
  Z_R(y)=libis_dtrunc10_d(Z_R(x),digits);
  Z_I(y)=libis_dtrunc10_d(Z_I(x),digits);
  return y;
}

/**
 @if en
 @brief Binary digit adjustment.
 @param[in] x Input value.
 @param[in] digits Significant digits per component. Nonpositive counts give signed zero for finite values.
 @return Each component truncated toward zero in base 2. Nonfinite components and components with digits at least DBL_MANT_DIG are unchanged.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = libis_dtrunc2_d(x, digits);
 @endcode
 @see ISO C, math.h
 @else
 @brief 二進桁数の調整。
 @param[in] x 入力値。
 @param[in] digits 成分ごとの有効桁数。0 以下なら有限値を符号付きゼロにする。
 @return 各成分を 2 進でゼロ方向に切り捨てた値。非有限の成分または digits が DBL_MANT_DIG 以上のときは元の値を保つ。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_dtrunc2_d(x, digits);
 @endcode
 @see ISO C, math.h
 @endif
 */
double libis_dtrunc2_d(double x, int digits)
{
  if(!isfinite(x) || x==0 || digits>=DBL_MANT_DIG) return x;
  if(digits<=0) return copysign(0.0,x);
  int exponent;
  double fraction=frexp(x,&exponent);
  return ldexp(trunc(ldexp(fraction,digits)),exponent-digits);
}

/**
 @if en
 @brief Binary digit adjustment.
 @param[in] x Input value.
 @param[in] digits Significant digits per component. Nonpositive counts give signed zero for finite values.
 @return Each component truncated toward zero in base 2. Nonfinite components and components with digits at least DBL_MANT_DIG are unchanged.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_ztrunc2_z(x, digits);
 @endcode
 @see libis_dtrunc2_d()
 @else
 @brief 二進桁数の調整。
 @param[in] x 入力値。
 @param[in] digits 成分ごとの有効桁数。0 以下なら有限値を符号付きゼロにする。
 @return 各成分を 2 進でゼロ方向に切り捨てた値。非有限の成分または digits が DBL_MANT_DIG 以上のときは元の値を保つ。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_ztrunc2_z(x, digits);
 @endcode
 @see libis_dtrunc2_d()
 @endif
 */
dcomplex libis_ztrunc2_z(dcomplex x, int digits)
{
  dcomplex y;
  Z_R(y)=libis_dtrunc2_d(Z_R(x),digits);
  Z_I(y)=libis_dtrunc2_d(Z_I(x),digits);
  return y;
}

/**
 @if en
 @brief Negate `-x`.
 @param[in] x Input value.
 @return Negate (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zneg_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 符号反転 `-x`。
 @param[in] x 入力値。
 @return 符号反転（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zneg_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zneg_z(dcomplex x)
{
  dcomplex z;
  Z_R(z)=-Z_R(x);
  Z_I(z)=-Z_I(x);
  return z;
}

/**
 @if en
 @brief Negate `-x`.
 @param[in] x Input value.
 @return Negate (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zneg_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 符号反転 `-x`。
 @param[in] x 入力値。
 @return 符号反転（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zneg_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zneg_d(double x)
{
  dcomplex z;
  Z_R(z)=-x;
  Z_I(z)=0;
  return z;
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[in] x Input value.
 @return Reciprocal (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zinv_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 逆数 `1/x`。
 @param[in] x 入力値。
 @return 逆数（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zinv_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zinv_z(dcomplex x)
{
  dcomplex z;
  int exponent=libis_zget_exp(x);
  double a=ldexp(Z_R(x),-exponent), b=ldexp(Z_I(x),-exponent);
  double den=a*a+b*b;
  Z_R(z)=ldexp(a/den,-exponent);
  Z_I(z)=ldexp(-b/den,-exponent);
  return z;
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[in] x Input value.
 @return Reciprocal (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zinv_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 逆数 `1/x`。
 @param[in] x 入力値。
 @return 逆数（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zinv_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zinv_d(double x)
{
  dcomplex z;
  Z_R(z)=1/x;
  Z_I(z)=0;
  return z;
}

/**
 @if en
 @brief Absolute value `|x|`.
 @param[in] x Input value.
 @return Absolute value (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = libis_dabs_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 絶対値 `|x|`。
 @param[in] x 入力値。
 @return 絶対値（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_dabs_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double libis_dabs_z(dcomplex x)
{
  return hypot(Z_R(x),Z_I(x));
}

/**
 @if en
 @brief Absolute value `|x|`.
 @param[in] x Input value.
 @return Absolute value (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = libis_dabs_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 絶対値 `|x|`。
 @param[in] x 入力値。
 @return 絶対値（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_dabs_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double libis_dabs_d(double x)
{
  return fabs(x);
}

/**
 @if en
 @brief Squared magnitude `|x|²`.
 @param[in] x Input value.
 @return Squared magnitude (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = libis_dabs2_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 絶対値の二乗 `|x|²`。
 @param[in] x 入力値。
 @return 絶対値の二乗（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_dabs2_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double libis_dabs2_z(dcomplex x)
{
  return Z_R(x)*Z_R(x)+Z_I(x)*Z_I(x);
}

/**
 @if en
 @brief Squared magnitude `|x|²`.
 @param[in] x Input value.
 @return Squared magnitude (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = libis_dabs2_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 絶対値の二乗 `|x|²`。
 @param[in] x 入力値。
 @return 絶対値の二乗（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_dabs2_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double libis_dabs2_d(double x)
{
  return x*x;
}

/**
 @if en
 @brief Normalize the direction.
 @param[in] x Input value.
 @return For finite nonzero x, the unit vector x/|x|. Zero maps to zero.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_znormalize_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 方向の正規化。
 @param[in] x 入力値。
 @return 有限の非零入力では単位ベクトル x/|x|。零入力では零。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_znormalize_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_znormalize_z(dcomplex x)
{
  double a;
  dcomplex z;
  if(Z_R(x)==0 && Z_I(x)==0){
    Z_R(z)=0;
    Z_I(z)=0;
  }else{
    int exponent=libis_zget_exp(x);
    Z_R(x)=ldexp(Z_R(x),-exponent);
    Z_I(x)=ldexp(Z_I(x),-exponent);
    a=hypot(Z_R(x),Z_I(x));
    Z_R(z)=Z_R(x)/a;
    Z_I(z)=Z_I(x)/a;
  }
  return z;
}

/**
 @if en
 @brief Normalize the direction.
 @param[in] x Input value.
 @return The sign of x with zero imaginary part. Zero and NaN give zero.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_znormalize_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 方向の正規化。
 @param[in] x 入力値。
 @return 実部に x の符号、虚部に 0 を持つ値。x が 0 または NaN なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_znormalize_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_znormalize_d(double x)
{
  dcomplex z;
  if(x>0){
    Z_R(z)=1;
    Z_I(z)=0;
  }else if(x<0){
    Z_R(z)=-1;
    Z_I(z)=0;
  }else{
    Z_R(z)=0;
    Z_I(z)=0;
  }
  return z;
}

/**
 @if en
 @brief Evaluate the scalar function `sqrt(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = libis_dsqrt_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `sqrt(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_dsqrt_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double libis_dsqrt_d(double x)
{
  return sqrt(x);
}

/**
 @if en
 @brief Evaluate the scalar function `sqrt(x)`.
 @param[in] x Input value.
 @return A nonnegative real root for nonnegative input, or a root with positive imaginary part for negative input.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zsqrt_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `sqrt(x)`。
 @param[in] x 入力値。
 @return 非負の入力では非負の実数根、負の入力では虚部が正の純虚数根。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zsqrt_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zsqrt_d(double x)
{
  dcomplex y;
  if(x>=0){ Z_R(y)=sqrt(x); Z_I(y)=0; }
  else    { Z_R(y)=0;       Z_I(y)=sqrt(-x); }
  return y;
}

/**
 @if en
 @brief Evaluate the scalar function `sqrt(x)`.
 @param[in] x Input value.
 @return The polar square root with half the angle returned by atan2.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zsqrt_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `sqrt(x)`。
 @param[in] x 入力値。
 @return atan2 で求めた偏角を半分にして極座標で計算した平方根。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zsqrt_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zsqrt_z(dcomplex x)
{
  return libis_zpow_zd(x,0.5);
}

/**
 @if en
 @brief Evaluate the scalar function `exp(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zexp_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `exp(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zexp_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zexp_z(dcomplex x)
{
  // exp(x)=exp(x.r+I*x.i)=exp(x.r)*(cos(x.i)+i*sin(x.i))
  dcomplex y;
  Z_R(y)=exp(Z_R(x)); Z_I(y)=Z_R(y);
  Z_R(y)=Z_R(y)*cos(Z_I(x));
  Z_I(y)=Z_I(y)*sin(Z_I(x));
  return y;
}

/**
 @if en
 @brief Evaluate the scalar function `exp(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zexp_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `exp(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zexp_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zexp_d(double x)
{
  dcomplex y;
  Z_R(y)=exp(x);
  Z_I(y)=0;
  return y;
}

/**
 @if en
 @brief Evaluate the scalar function `exp(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = libis_dexp_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `exp(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_dexp_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double libis_dexp_d(double x)
{
  return exp(x);
}

/**
 @if en
 @brief Evaluate the scalar function `log(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = libis_dlog_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `log(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_dlog_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double libis_dlog_d(double x)
{
  return log(x);
}

/**
 @if en
 @brief Evaluate the scalar function `log(x)`.
 @param[in] x Input value.
 @return Complex logarithm in base e. The phase is obtained from atan2 and divided by the natural logarithm of the base.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zlog_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `log(x)`。
 @param[in] x 入力値。
 @return 底 e の複素対数。虚部は atan2 で求めた偏角を底の自然対数で割った値。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zlog_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zlog_d(double x)
{
  dcomplex input={x,0};
  return libis_zlog_z(input);
}

/**
 @if en
 @brief Evaluate the scalar function `log(x)`.
 @param[in] x Input value.
 @return Complex logarithm in base e. The phase is obtained from atan2 and divided by the natural logarithm of the base.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zlog_z(x);
 @endcode
 @see libis_zget_polar()
 @else
 @brief スカラー関数の計算 `log(x)`。
 @param[in] x 入力値。
 @return 底 e の複素対数。虚部は atan2 で求めた偏角を底の自然対数で割った値。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zlog_z(x);
 @endcode
 @see libis_zget_polar()
 @endif
 */
dcomplex libis_zlog_z(dcomplex x)
{
  dcomplex y;
  double r,theta;
  libis_zget_polar(&r,&theta,x); // x=r*exp(i*theta)
  Z_R(y)=log(r);           // y=log(r)+i*theta
  Z_I(y)=theta;            // y=log(r)+i*theta
  return y;
}

/**
 @if en
 @brief Evaluate the scalar function `log10(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = libis_dlog10_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `log10(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_dlog10_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double libis_dlog10_d(double x)
{
  return log10(x);
}

/**
 @if en
 @brief Evaluate the scalar function `log10(x)`.
 @param[in] x Input value.
 @return Complex logarithm in base 10. The phase is obtained from atan2 and divided by the natural logarithm of the base.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zlog10_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `log10(x)`。
 @param[in] x 入力値。
 @return 底 10 の複素対数。虚部は atan2 で求めた偏角を底の自然対数で割った値。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zlog10_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zlog10_d(double x)
{
  dcomplex input={x,0};
  return libis_zlog10_z(input);
}

/**
 @if en
 @brief Evaluate the scalar function `log2(x)`.
 @param[in] x Input value.
 @return Complex logarithm in base 2. The phase is obtained from atan2 and divided by the natural logarithm of the base.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zlog2_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `log2(x)`。
 @param[in] x 入力値。
 @return 底 2 の複素対数。虚部は atan2 で求めた偏角を底の自然対数で割った値。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zlog2_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zlog2_d(double x)
{
  dcomplex input={x,0};
  return libis_zlog2_z(input);
}

/**
 @if en
 @brief Evaluate the scalar function `log10(x)`.
 @param[in] x Input value.
 @return Complex logarithm in base 10. The phase is obtained from atan2 and divided by the natural logarithm of the base.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zlog10_z(x);
 @endcode
 @see libis_zget_polar()
 @else
 @brief スカラー関数の計算 `log10(x)`。
 @param[in] x 入力値。
 @return 底 10 の複素対数。虚部は atan2 で求めた偏角を底の自然対数で割った値。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zlog10_z(x);
 @endcode
 @see libis_zget_polar()
 @endif
 */
dcomplex libis_zlog10_z(dcomplex x)
{
  dcomplex y;
  double r,theta;
  libis_zget_polar(&r,&theta,x); // x=r*exp(i*theta)
  Z_R(y)=log10(r);         // y=(log(r)+i*theta)/log(10)
  Z_I(y)=theta/log(10);    // y=(log(r)+i*theta)/log(10)
  return y;
}

/**
 @if en
 @brief Evaluate the scalar function `log2(x)`.
 @param[in] x Input value.
 @return Complex logarithm in base 2. The phase is obtained from atan2 and divided by the natural logarithm of the base.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zlog2_z(x);
 @endcode
 @see libis_zget_polar()
 @else
 @brief スカラー関数の計算 `log2(x)`。
 @param[in] x 入力値。
 @return 底 2 の複素対数。虚部は atan2 で求めた偏角を底の自然対数で割った値。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zlog2_z(x);
 @endcode
 @see libis_zget_polar()
 @endif
 */
dcomplex libis_zlog2_z(dcomplex x)
{
  dcomplex y;
  double r,theta;
  libis_zget_polar(&r,&theta,x); // x=r*exp(i*theta)
  Z_R(y)=log2(r);          // y=(log(r)+i*theta)/log(2)
  Z_I(y)=theta/log(2);     // y=(log(r)+i*theta)/log(2)
  return y;
}

/** @} */

/////////////////////////////////////////////

/** @name dcomplex型に関する関数 z=f(x,y) */
/** @{ */

/**
 @if en
 @brief Sum `x + y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sum (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zadd_zz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 和 `x + y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 和（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zadd_zz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zadd_zz(dcomplex x, dcomplex y)
{
  dcomplex z;
  Z_R(z)=Z_R(x)+Z_R(y);
  Z_I(z)=Z_I(x)+Z_I(y);
  return z;
}

/**
 @if en
 @brief Sum `x + y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sum (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zadd_zd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 和 `x + y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 和（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zadd_zd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zadd_zd(dcomplex x, double y)
{
  dcomplex z;
  Z_R(z)=Z_R(x)+y;
  Z_I(z)=Z_I(x);
  return z;
}

/**
 @if en
 @brief Sum `x + y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sum (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zadd_dz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 和 `x + y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 和（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zadd_dz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zadd_dz(double x, dcomplex y)
{
  dcomplex z;
  Z_R(z)=x+Z_R(y);
  Z_I(z)=  Z_I(y);
  return z;
}

/**
 @if en
 @brief Difference `x - y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Difference (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zsub_zz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 差 `x - y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 差（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zsub_zz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zsub_zz(dcomplex x, dcomplex y)
{
  dcomplex z;
  Z_R(z)=Z_R(x)-Z_R(y);
  Z_I(z)=Z_I(x)-Z_I(y);
  return z;
}

/**
 @if en
 @brief Difference `x - y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Difference (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zsub_zd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 差 `x - y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 差（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zsub_zd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zsub_zd(dcomplex x, double y)
{
  dcomplex z;
  Z_R(z)=Z_R(x)-y;
  Z_I(z)=Z_I(x);
  return z;
}

/**
 @if en
 @brief Difference `x - y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Difference (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zsub_dz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 差 `x - y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 差（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zsub_dz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zsub_dz(double x, dcomplex y)
{
  dcomplex z;
  Z_R(z)=x-Z_R(y);
  Z_I(z)= -Z_I(y);
  return z;
}

/**
 @if en
 @brief Product `x * y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Product (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zmul_zz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 積 `x * y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 積（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zmul_zz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zmul_zz(dcomplex x, dcomplex y)
{
  dcomplex z;
  Z_R(z)=Z_R(x)*Z_R(y)-Z_I(x)*Z_I(y);
  Z_I(z)=Z_R(x)*Z_I(y)+Z_I(x)*Z_R(y);
  return z;
}

/**
 @if en
 @brief Product `x * y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Product (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zmul_zd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 積 `x * y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 積（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zmul_zd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zmul_zd(dcomplex x, double y)
{
  dcomplex z;
  Z_R(z)=Z_R(x)*y;
  Z_I(z)=Z_I(x)*y;
  return z;
}

/**
 @if en
 @brief Product `x * y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Product (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zmul_dz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 積 `x * y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 積（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zmul_dz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zmul_dz(double x, dcomplex y)
{
  dcomplex z;
  Z_R(z)=x*Z_R(y);
  Z_I(z)=x*Z_I(y);
  return z;
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Conjugate product (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zdot_zz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 第1因子を共役にした積（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zdot_zz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zdot_zz(dcomplex x, dcomplex y)
{
  dcomplex z;
  Z_R(z)=Z_R(x)*Z_R(y)+Z_I(x)*Z_I(y);
  Z_I(z)=Z_R(x)*Z_I(y)-Z_I(x)*Z_R(y);
  return z;
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Conjugate product (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zdot_zd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 第1因子を共役にした積（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zdot_zd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zdot_zd(dcomplex x, double y)
{
  dcomplex z;
  Z_R(z)= Z_R(x)*y;
  Z_I(z)=-Z_I(x)*y;
  return z;
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Conjugate product (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zdot_dz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 第1因子を共役にした積（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zdot_dz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zdot_dz(double x, dcomplex y)
{
  dcomplex z;
  Z_R(z)=x*Z_R(y);
  Z_I(z)=x*Z_I(y);
  return z;
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Quotient (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zdiv_zz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 商 `x / y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 商（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zdiv_zz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zdiv_zz(dcomplex x, dcomplex y)
{
  dcomplex z;
  if(Z_I(y)==0 && Z_R(y)!=0) return libis_zdiv_zd(x,Z_R(y));
  if(Z_R(y)==0 && Z_I(y)!=0){
    Z_R(z)=Z_I(x)/Z_I(y);
    Z_I(z)=-Z_R(x)/Z_I(y);
    return z;
  }
  /* Scale the two operands independently, then restore their exponent difference. */
  int ex=libis_zget_exp(x), ey=libis_zget_exp(y);
  double a=ldexp(Z_R(x),-ex), b=ldexp(Z_I(x),-ex);
  double c=ldexp(Z_R(y),-ey), d=ldexp(Z_I(y),-ey);
  double den=c*c+d*d;
  Z_R(z)=ldexp((a*c+b*d)/den,ex-ey);
  Z_I(z)=ldexp((b*c-a*d)/den,ex-ey);
  return z;
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Quotient (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zdiv_zd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 商 `x / y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 商（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zdiv_zd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zdiv_zd(dcomplex x, double y)
{
  dcomplex z;
  Z_R(z)=Z_R(x)/y;
  Z_I(z)=Z_I(x)/y;
  return z;
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Quotient (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zdiv_dz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 商 `x / y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 商（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zdiv_dz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex libis_zdiv_dz(double x, dcomplex y)
{
  dcomplex numerator={x,0};
  return libis_zdiv_zz(numerator,y);
}

/**
 @if en
 @brief Power `x^y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Power (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zpow_zd(x, y);
 @endcode
 @see libis_zget_polar(), libis_zset_polar()
 @else
 @brief べき乗 `x^y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return べき乗（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zpow_zd(x, y);
 @endcode
 @see libis_zget_polar(), libis_zset_polar()
 @endif
 */
dcomplex libis_zpow_zd(dcomplex x, double y)
{
  dcomplex z;
  double r,theta;
  libis_zget_polar(&r,&theta,x); // x=r*exp(i*theta)
  r=pow(r,y);              // r=r^y
  theta=theta*y;           // theta=theta*y
  z=libis_zset_polar(r,theta);   // z=r^y*cos(theta*y)+i*r^y*sin(theta*y)
  return z;
}

/**
 @if en
 @brief Select the larger operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return x if libis_ge_zz(x,y) is true, otherwise y. Ties select x. A NaN input selects y.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zmax2_zz(x, y);
 @endcode
 @see libis_ge_zz()
 @else
 @brief 大きい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return libis_ge_zz(x,y) が真なら x、偽なら y。等しい場合は x、NaN が含まれる場合は y。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zmax2_zz(x, y);
 @endcode
 @see libis_ge_zz()
 @endif
 */
dcomplex libis_zmax2_zz(dcomplex x, dcomplex y){             if(libis_ge_zz(x,y)){               return x; }else{               return y; } }
/**
 @if en
 @brief Select the larger operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return x if libis_ge_zd(x,y) is true, otherwise y. Ties select x. A NaN input selects y.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zmax2_zd(x, y);
 @endcode
 @see libis_ge_zd()
 @else
 @brief 大きい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return libis_ge_zd(x,y) が真なら x、偽なら y。等しい場合は x、NaN が含まれる場合は y。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zmax2_zd(x, y);
 @endcode
 @see libis_ge_zd()
 @endif
 */
dcomplex libis_zmax2_zd(dcomplex x, double   y){ dcomplex z; if(libis_ge_zd(x,y)){               return x; }else{ Z_SET(z,y,0); return z; } }
/**
 @if en
 @brief Select the larger operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return x if libis_ge_dz(x,y) is true, otherwise y. Ties select x. A NaN input selects y.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zmax2_dz(x, y);
 @endcode
 @see libis_ge_dz()
 @else
 @brief 大きい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return libis_ge_dz(x,y) が真なら x、偽なら y。等しい場合は x、NaN が含まれる場合は y。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zmax2_dz(x, y);
 @endcode
 @see libis_ge_dz()
 @endif
 */
dcomplex libis_zmax2_dz(double   x, dcomplex y){ dcomplex z; if(libis_ge_dz(x,y)){ Z_SET(z,x,0); return z; }else{               return y; } }
/**
 @if en
 @brief Select the larger operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return x if libis_ge_dd(x,y) is true, otherwise y. Ties select x. A NaN input selects y.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zmax2_dd(x, y);
 @endcode
 @see libis_ge_dd()
 @else
 @brief 大きい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return libis_ge_dd(x,y) が真なら x、偽なら y。等しい場合は x、NaN が含まれる場合は y。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zmax2_dd(x, y);
 @endcode
 @see libis_ge_dd()
 @endif
 */
dcomplex libis_zmax2_dd(double   x, double   y){ dcomplex z; if(libis_ge_dd(x,y)){ Z_SET(z,x,0); return z; }else{ Z_SET(z,y,0); return z; } }
/**
 @if en
 @brief Select the larger operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return x if libis_ge_dd(x,y) is true, otherwise y. Ties select x. A NaN input selects y.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = libis_dmax2_dd(x, y);
 @endcode
 @see libis_ge_dd()
 @else
 @brief 大きい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return libis_ge_dd(x,y) が真なら x、偽なら y。等しい場合は x、NaN が含まれる場合は y。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_dmax2_dd(x, y);
 @endcode
 @see libis_ge_dd()
 @endif
 */
double   libis_dmax2_dd(double   x, double   y){             if(libis_ge_dd(x,y)){               return x; }else{               return y; } }

/**
 @if en
 @brief Select the smaller operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return x if libis_le_zz(x,y) is true, otherwise y. Ties select x. A NaN input selects y.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zmin2_zz(x, y);
 @endcode
 @see libis_le_zz()
 @else
 @brief 小さい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return libis_le_zz(x,y) が真なら x、偽なら y。等しい場合は x、NaN が含まれる場合は y。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zmin2_zz(x, y);
 @endcode
 @see libis_le_zz()
 @endif
 */
dcomplex libis_zmin2_zz(dcomplex x, dcomplex y){             if(libis_le_zz(x,y)){               return x; }else{               return y; } }
/**
 @if en
 @brief Select the smaller operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return x if libis_le_zd(x,y) is true, otherwise y. Ties select x. A NaN input selects y.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zmin2_zd(x, y);
 @endcode
 @see libis_le_zd()
 @else
 @brief 小さい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return libis_le_zd(x,y) が真なら x、偽なら y。等しい場合は x、NaN が含まれる場合は y。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zmin2_zd(x, y);
 @endcode
 @see libis_le_zd()
 @endif
 */
dcomplex libis_zmin2_zd(dcomplex x, double   y){ dcomplex z; if(libis_le_zd(x,y)){               return x; }else{ Z_SET(z,y,0); return z; } }
/**
 @if en
 @brief Select the smaller operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return x if libis_le_dz(x,y) is true, otherwise y. Ties select x. A NaN input selects y.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zmin2_dz(x, y);
 @endcode
 @see libis_le_dz()
 @else
 @brief 小さい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return libis_le_dz(x,y) が真なら x、偽なら y。等しい場合は x、NaN が含まれる場合は y。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zmin2_dz(x, y);
 @endcode
 @see libis_le_dz()
 @endif
 */
dcomplex libis_zmin2_dz(double   x, dcomplex y){ dcomplex z; if(libis_le_dz(x,y)){ Z_SET(z,x,0); return z; }else{               return y; } }
/**
 @if en
 @brief Select the smaller operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return x if libis_le_dd(x,y) is true, otherwise y. Ties select x. A NaN input selects y.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_zmin2_dd(x, y);
 @endcode
 @see libis_le_dd()
 @else
 @brief 小さい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return libis_le_dd(x,y) が真なら x、偽なら y。等しい場合は x、NaN が含まれる場合は y。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_zmin2_dd(x, y);
 @endcode
 @see libis_le_dd()
 @endif
 */
dcomplex libis_zmin2_dd(double   x, double   y){ dcomplex z; if(libis_le_dd(x,y)){ Z_SET(z,x,0); return z; }else{ Z_SET(z,y,0); return z; } }
/**
 @if en
 @brief Select the smaller operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return x if libis_le_dd(x,y) is true, otherwise y. Ties select x. A NaN input selects y.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = libis_dmin2_dd(x, y);
 @endcode
 @see libis_le_dd()
 @else
 @brief 小さい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return libis_le_dd(x,y) が真なら x、偽なら y。等しい場合は x、NaN が含まれる場合は y。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_dmin2_dd(x, y);
 @endcode
 @see libis_le_dd()
 @endif
 */
double   libis_dmin2_dd(double   x, double   y){             if(libis_le_dd(x,y)){               return x; }else{               return y; } }

/** @} */

/////////////////////////////////////////////

/** @name dcomplex型に関する関数 x<=>y */
/** @{ */

static int __zcmp_order=0;

/**
 @if en
 @brief Order by real then imaginary part.
 @details The initial order is Cartesian. The comparison mode is shared. Synchronize changes with all comparisons.
 @code{.c}
 libis_zcmp_set_real_imag();
 @endcode
 @see ISO C, math.h
 @else
 @brief 実部、虚部の順で比較する設定。
 @details 初期設定は直交座標順。比較モードは共有されるので、設定変更と比較処理が同時に行われないよう排他制御する。
 @code{.c}
 libis_zcmp_set_real_imag();
 @endcode
 @see ISO C, math.h
 @endif
 */
void libis_zcmp_set_real_imag(void)
{
  __zcmp_order=0;
}

/**
 @if en
 @brief Order by magnitude then angle.
 @details The initial order is Cartesian. The comparison mode is shared. Synchronize changes with all comparisons.
 @code{.c}
 libis_zcmp_set_abs_arg();
 @endcode
 @see ISO C, math.h
 @else
 @brief 絶対値、偏角の順で比較する設定。
 @details 初期設定は直交座標順。比較モードは共有されるので、設定変更と比較処理が同時に行われないよう排他制御する。
 @code{.c}
 libis_zcmp_set_abs_arg();
 @endcode
 @see ISO C, math.h
 @endif
 */
void libis_zcmp_set_abs_arg(void)
{
  __zcmp_order=1;
}

/**
 @if en
 @brief Comparison mode, zero for Cartesian order.
 @return Comparison mode, zero for Cartesian order (int).
 @details The initial order is Cartesian. The comparison mode is shared. Synchronize changes with all comparisons.
 @code{.c}
 int result = libis_zcmp_get_type();
 @endcode
 @see ISO C, math.h
 @else
 @brief 比較モード（ゼロは直交座標順）。
 @return 比較モード（ゼロは直交座標順）（int）。
 @details 初期設定は直交座標順。比較モードは共有されるので、設定変更と比較処理が同時に行われないよう排他制御する。
 @code{.c}
 int result = libis_zcmp_get_type();
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_zcmp_get_type(void)
{
  return __zcmp_order;
}


/**
 @if en
 @brief Three-way comparison `x vs y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Arguments are passed by value. Native floating-point values use double.
 @warning An unordered pair also yields zero.
 @code{.c}
 int result = libis_cmp_dd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 三方向比較 `x vs y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @warning NaN により順序が定まらない場合も 0 を返す。
 @code{.c}
 int result = libis_cmp_dd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_cmp_dd(double x, double y)
{
  if(x==y){ return 0; }
  else if(x>y){ return 1; }
  else if(x<y){ return -1; }
  else{ return 0; }
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return −1, 0 or 1 for less, equal or greater. A NaN in a comparison key counts as a tie for that key. The second key breaks ties in the first.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_cmp_zz(x, y);
 @endcode
 @see libis_zcmp_get_type(), libis_zget_polar(), libis_cmp_dd()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 小さいとき −1、等しいとき 0、大きいとき 1。比較する値の一方が NaN ならその項目は同順位とし、第 1 項目が同順位なら第 2 項目で判定する。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_cmp_zz(x, y);
 @endcode
 @see libis_zcmp_get_type(), libis_zget_polar(), libis_cmp_dd()
 @endif
 */
int libis_cmp_zz(dcomplex x, dcomplex y)
{
  double xr,yr,xt,yt;
  int value;
  if(libis_zcmp_get_type()){
    libis_zget_polar(&xr,&xt,x);
    libis_zget_polar(&yr,&yt,y);
    value=libis_cmp_dd(xr,yr);
    if(value==0){ value=libis_cmp_dd(xt,yt); }
    return value;
  }else{
    value=libis_cmp_dd(Z_R(x),Z_R(y));
    if(value!=0){ return value; }
    return libis_cmp_dd(Z_I(x),Z_I(y));
  }
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return −1, 0 or 1 for less, equal or greater. A NaN in a comparison key counts as a tie for that key. The second key breaks ties in the first.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_cmp_zd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 小さいとき −1、等しいとき 0、大きいとき 1。比較する値の一方が NaN ならその項目は同順位とし、第 1 項目が同順位なら第 2 項目で判定する。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_cmp_zd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_cmp_zd(dcomplex x, double y)
{
  dcomplex a;
  Z_SET(a,y,0);
  return libis_cmp_zz(x,a);
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return −1, 0 or 1 for less, equal or greater. A NaN in a comparison key counts as a tie for that key. The second key breaks ties in the first.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_cmp_dz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 小さいとき −1、等しいとき 0、大きいとき 1。比較する値の一方が NaN ならその項目は同順位とし、第 1 項目が同順位なら第 2 項目で判定する。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_cmp_dz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_cmp_dz(double x, dcomplex y)
{
  dcomplex a;
  Z_SET(a,x,0);
  return libis_cmp_zz(a,y);
}

/**
 @if en
 @brief Test `x == y` using libis_cmp_zz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_eq_zz(x, y);
 @endcode
 @see libis_cmp_zz()
 @else
 @brief libis_cmp_zz() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_eq_zz(x, y);
 @endcode
 @see libis_cmp_zz()
 @endif
 */
int libis_eq_zz(dcomplex x, dcomplex y){ return (!libis_zis_nan(x) && !libis_zis_nan(y) && libis_cmp_zz(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_zd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_eq_zd(x, y);
 @endcode
 @see libis_cmp_zd()
 @else
 @brief libis_cmp_zd() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_eq_zd(x, y);
 @endcode
 @see libis_cmp_zd()
 @endif
 */
int libis_eq_zd(dcomplex x, double   y){ return (!libis_zis_nan(x) && !libis_dis_nan(y) && libis_cmp_zd(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_dz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_eq_dz(x, y);
 @endcode
 @see libis_cmp_dz()
 @else
 @brief libis_cmp_dz() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_eq_dz(x, y);
 @endcode
 @see libis_cmp_dz()
 @endif
 */
int libis_eq_dz(double   x, dcomplex y){ return (!libis_dis_nan(x) && !libis_zis_nan(y) && libis_cmp_dz(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_dd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Arguments are passed by value.
 @code{.c}
 libis_eq_dd(x, y);
 @endcode
 @see libis_cmp_dd()
 @else
 @brief libis_cmp_dd() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 引数は値渡し。
 @code{.c}
 libis_eq_dd(x, y);
 @endcode
 @see libis_cmp_dd()
 @endif
 */
int libis_eq_dd(double   x, double   y){ return (!libis_dis_nan(x) && !libis_dis_nan(y) && libis_cmp_dd(x,y)==0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_zz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_ne_zz(x, y);
 @endcode
 @see libis_cmp_zz()
 @else
 @brief libis_cmp_zz() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_ne_zz(x, y);
 @endcode
 @see libis_cmp_zz()
 @endif
 */
int libis_ne_zz(dcomplex x, dcomplex y){ return (!libis_zis_nan(x) && !libis_zis_nan(y) && libis_cmp_zz(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_zd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_ne_zd(x, y);
 @endcode
 @see libis_cmp_zd()
 @else
 @brief libis_cmp_zd() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_ne_zd(x, y);
 @endcode
 @see libis_cmp_zd()
 @endif
 */
int libis_ne_zd(dcomplex x, double   y){ return (!libis_zis_nan(x) && !libis_dis_nan(y) && libis_cmp_zd(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_dz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_ne_dz(x, y);
 @endcode
 @see libis_cmp_dz()
 @else
 @brief libis_cmp_dz() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_ne_dz(x, y);
 @endcode
 @see libis_cmp_dz()
 @endif
 */
int libis_ne_dz(double   x, dcomplex y){ return (!libis_dis_nan(x) && !libis_zis_nan(y) && libis_cmp_dz(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_dd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Arguments are passed by value.
 @code{.c}
 libis_ne_dd(x, y);
 @endcode
 @see libis_cmp_dd()
 @else
 @brief libis_cmp_dd() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 引数は値渡し。
 @code{.c}
 libis_ne_dd(x, y);
 @endcode
 @see libis_cmp_dd()
 @endif
 */
int libis_ne_dd(double   x, double   y){ return (!libis_dis_nan(x) && !libis_dis_nan(y) && libis_cmp_dd(x,y)!=0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_zz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_gt_zz(x, y);
 @endcode
 @see libis_cmp_zz()
 @else
 @brief libis_cmp_zz() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_gt_zz(x, y);
 @endcode
 @see libis_cmp_zz()
 @endif
 */
int libis_gt_zz(dcomplex x, dcomplex y){ return (!libis_zis_nan(x) && !libis_zis_nan(y) && libis_cmp_zz(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_zd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_gt_zd(x, y);
 @endcode
 @see libis_cmp_zd()
 @else
 @brief libis_cmp_zd() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_gt_zd(x, y);
 @endcode
 @see libis_cmp_zd()
 @endif
 */
int libis_gt_zd(dcomplex x, double   y){ return (!libis_zis_nan(x) && !libis_dis_nan(y) && libis_cmp_zd(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_dz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_gt_dz(x, y);
 @endcode
 @see libis_cmp_dz()
 @else
 @brief libis_cmp_dz() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_gt_dz(x, y);
 @endcode
 @see libis_cmp_dz()
 @endif
 */
int libis_gt_dz(double   x, dcomplex y){ return (!libis_dis_nan(x) && !libis_zis_nan(y) && libis_cmp_dz(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_dd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Arguments are passed by value.
 @code{.c}
 libis_gt_dd(x, y);
 @endcode
 @see libis_cmp_dd()
 @else
 @brief libis_cmp_dd() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 引数は値渡し。
 @code{.c}
 libis_gt_dd(x, y);
 @endcode
 @see libis_cmp_dd()
 @endif
 */
int libis_gt_dd(double   x, double   y){ return (!libis_dis_nan(x) && !libis_dis_nan(y) && libis_cmp_dd(x,y)>0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_zz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_ge_zz(x, y);
 @endcode
 @see libis_cmp_zz()
 @else
 @brief libis_cmp_zz() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_ge_zz(x, y);
 @endcode
 @see libis_cmp_zz()
 @endif
 */
int libis_ge_zz(dcomplex x, dcomplex y){ return (!libis_zis_nan(x) && !libis_zis_nan(y) && libis_cmp_zz(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_zd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_ge_zd(x, y);
 @endcode
 @see libis_cmp_zd()
 @else
 @brief libis_cmp_zd() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_ge_zd(x, y);
 @endcode
 @see libis_cmp_zd()
 @endif
 */
int libis_ge_zd(dcomplex x, double   y){ return (!libis_zis_nan(x) && !libis_dis_nan(y) && libis_cmp_zd(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_dz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_ge_dz(x, y);
 @endcode
 @see libis_cmp_dz()
 @else
 @brief libis_cmp_dz() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_ge_dz(x, y);
 @endcode
 @see libis_cmp_dz()
 @endif
 */
int libis_ge_dz(double   x, dcomplex y){ return (!libis_dis_nan(x) && !libis_zis_nan(y) && libis_cmp_dz(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_dd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Arguments are passed by value.
 @code{.c}
 libis_ge_dd(x, y);
 @endcode
 @see libis_cmp_dd()
 @else
 @brief libis_cmp_dd() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 引数は値渡し。
 @code{.c}
 libis_ge_dd(x, y);
 @endcode
 @see libis_cmp_dd()
 @endif
 */
int libis_ge_dd(double   x, double   y){ return (!libis_dis_nan(x) && !libis_dis_nan(y) && libis_cmp_dd(x,y)>=0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_zz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_lt_zz(x, y);
 @endcode
 @see libis_cmp_zz()
 @else
 @brief libis_cmp_zz() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_lt_zz(x, y);
 @endcode
 @see libis_cmp_zz()
 @endif
 */
int libis_lt_zz(dcomplex x, dcomplex y){ return (!libis_zis_nan(x) && !libis_zis_nan(y) && libis_cmp_zz(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_zd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_lt_zd(x, y);
 @endcode
 @see libis_cmp_zd()
 @else
 @brief libis_cmp_zd() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_lt_zd(x, y);
 @endcode
 @see libis_cmp_zd()
 @endif
 */
int libis_lt_zd(dcomplex x, double   y){ return (!libis_zis_nan(x) && !libis_dis_nan(y) && libis_cmp_zd(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_dz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_lt_dz(x, y);
 @endcode
 @see libis_cmp_dz()
 @else
 @brief libis_cmp_dz() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_lt_dz(x, y);
 @endcode
 @see libis_cmp_dz()
 @endif
 */
int libis_lt_dz(double   x, dcomplex y){ return (!libis_dis_nan(x) && !libis_zis_nan(y) && libis_cmp_dz(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_dd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Arguments are passed by value.
 @code{.c}
 libis_lt_dd(x, y);
 @endcode
 @see libis_cmp_dd()
 @else
 @brief libis_cmp_dd() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 引数は値渡し。
 @code{.c}
 libis_lt_dd(x, y);
 @endcode
 @see libis_cmp_dd()
 @endif
 */
int libis_lt_dd(double   x, double   y){ return (!libis_dis_nan(x) && !libis_dis_nan(y) && libis_cmp_dd(x,y)<0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_zz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_le_zz(x, y);
 @endcode
 @see libis_cmp_zz()
 @else
 @brief libis_cmp_zz() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_le_zz(x, y);
 @endcode
 @see libis_cmp_zz()
 @endif
 */
int libis_le_zz(dcomplex x, dcomplex y){ return (!libis_zis_nan(x) && !libis_zis_nan(y) && libis_cmp_zz(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_zd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_le_zd(x, y);
 @endcode
 @see libis_cmp_zd()
 @else
 @brief libis_cmp_zd() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_le_zd(x, y);
 @endcode
 @see libis_cmp_zd()
 @endif
 */
int libis_le_zd(dcomplex x, double   y){ return (!libis_zis_nan(x) && !libis_dis_nan(y) && libis_cmp_zd(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_dz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 libis_le_dz(x, y);
 @endcode
 @see libis_cmp_dz()
 @else
 @brief libis_cmp_dz() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 libis_le_dz(x, y);
 @endcode
 @see libis_cmp_dz()
 @endif
 */
int libis_le_dz(double   x, dcomplex y){ return (!libis_dis_nan(x) && !libis_zis_nan(y) && libis_cmp_dz(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_dd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Compare stored values without rounding. Arguments are passed by value.
 @code{.c}
 libis_le_dd(x, y);
 @endcode
 @see libis_cmp_dd()
 @else
 @brief libis_cmp_dd() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 格納値を丸めずに比較する。 引数は値渡し。
 @code{.c}
 libis_le_dd(x, y);
 @endcode
 @see libis_cmp_dd()
 @endif
 */
int libis_le_dd(double   x, double   y){ return (!libis_dis_nan(x) && !libis_dis_nan(y) && libis_cmp_dd(x,y)<=0); }

/** @} */

/////////////////////////////////////////////

/** @name double型に関する問合せ関数 */
/** @{ */

/**
 @if en
 @brief Evaluate the predicate `isnan(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_dis_nan(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `isnan(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_dis_nan(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_dis_nan(double x){ return isnan(x); }

/**
 @if en
 @brief Evaluate the predicate `isinf(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_dis_inf(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `isinf(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_dis_inf(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_dis_inf(double x){ return isinf(x); }

/**
 @if en
 @brief Evaluate the predicate `isfinite(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_dis_finite(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `isfinite(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_dis_finite(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_dis_finite(double x){ return isfinite(x); }

/**
 @if en
 @brief Evaluate the predicate `isfinite(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_dis_number(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `isfinite(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_dis_number(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_dis_number(double x){ return isfinite(x); }

/**
 @if en
 @brief Evaluate the predicate `(isfinite(x)&&x==0)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_dis_zero(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `(isfinite(x)&&x==0)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_dis_zero(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_dis_zero(double x){ return (isfinite(x) && x==0); }

/**
 @if en
 @brief Evaluate the predicate `(isfinite(x)&&x>0)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_dis_positive(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `(isfinite(x)&&x>0)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_dis_positive(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_dis_positive(double x){ return (isfinite(x) && x>0); }

/**
 @if en
 @brief Evaluate the predicate `(isfinite(x)&&x<0)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_dis_negative(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `(isfinite(x)&&x<0)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_dis_negative(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_dis_negative(double x){ return (isfinite(x) && x<0); }

/**
 @if en
 @brief Test whether x is finite and integral.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_dis_integer(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 有限かつ整数値であるかを判定。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_dis_integer(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int libis_dis_integer(double x)
{
  return isfinite(x) && trunc(x)==x;
}

/** @} */

/////////////////////////////////////////////

/** @name dcomplex型に関する問合せ関数 */
/** @{ */

/**
 @if en
 @brief Evaluate the predicate `(libis_dis_nan(Z_R(x))||libis_dis_nan(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_zis_nan(x);
 @endcode
 @see libis_dis_nan()
 @else
 @brief 条件判定 `(libis_dis_nan(Z_R(x))||libis_dis_nan(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_zis_nan(x);
 @endcode
 @see libis_dis_nan()
 @endif
 */
int libis_zis_nan(dcomplex x){ return (libis_dis_nan(Z_R(x)) || libis_dis_nan(Z_I(x))); }

/**
 @if en
 @brief Evaluate the predicate `(libis_dis_inf(Z_R(x))||libis_dis_inf(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_zis_inf(x);
 @endcode
 @see libis_dis_inf()
 @else
 @brief 条件判定 `(libis_dis_inf(Z_R(x))||libis_dis_inf(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_zis_inf(x);
 @endcode
 @see libis_dis_inf()
 @endif
 */
int libis_zis_inf(dcomplex x){ return (libis_dis_inf(Z_R(x)) || libis_dis_inf(Z_I(x))); }

/**
 @if en
 @brief Evaluate the predicate `(libis_dis_finite(Z_R(x))&&libis_dis_finite(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_zis_finite(x);
 @endcode
 @see libis_dis_finite()
 @else
 @brief 条件判定 `(libis_dis_finite(Z_R(x))&&libis_dis_finite(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_zis_finite(x);
 @endcode
 @see libis_dis_finite()
 @endif
 */
int libis_zis_finite(dcomplex x){ return (libis_dis_finite(Z_R(x)) && libis_dis_finite(Z_I(x))); }

/**
 @if en
 @brief Evaluate the predicate `(libis_dis_number(Z_R(x))&&libis_dis_number(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_zis_number(x);
 @endcode
 @see libis_dis_number()
 @else
 @brief 条件判定 `(libis_dis_number(Z_R(x))&&libis_dis_number(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_zis_number(x);
 @endcode
 @see libis_dis_number()
 @endif
 */
int libis_zis_number(dcomplex x){ return (libis_dis_number(Z_R(x)) && libis_dis_number(Z_I(x))); }

/**
 @if en
 @brief Evaluate the predicate `(libis_dis_zero(Z_R(x))&&libis_dis_zero(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_zis_zero(x);
 @endcode
 @see libis_dis_zero()
 @else
 @brief 条件判定 `(libis_dis_zero(Z_R(x))&&libis_dis_zero(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_zis_zero(x);
 @endcode
 @see libis_dis_zero()
 @endif
 */
int libis_zis_zero(dcomplex x){ return (libis_dis_zero(Z_R(x)) && libis_dis_zero(Z_I(x))); }

/**
 @if en
 @brief Evaluate the predicate `(libis_dis_zero(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_zis_real(x);
 @endcode
 @see libis_dis_zero()
 @else
 @brief 条件判定 `(libis_dis_zero(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_zis_real(x);
 @endcode
 @see libis_dis_zero()
 @endif
 */
int libis_zis_real(dcomplex x){ return (libis_dis_zero(Z_I(x))); }

/**
 @if en
 @brief Evaluate the predicate `(libis_dis_zero(Z_R(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_zis_pure_imaginary(x);
 @endcode
 @see libis_dis_zero()
 @else
 @brief 条件判定 `(libis_dis_zero(Z_R(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_zis_pure_imaginary(x);
 @endcode
 @see libis_dis_zero()
 @endif
 */
int libis_zis_pure_imaginary(dcomplex x){ return (libis_dis_zero(Z_R(x))); }

/**
 @if en
 @brief Evaluate the predicate `(!libis_dis_zero(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = libis_zis_imaginary(x);
 @endcode
 @see libis_dis_zero()
 @else
 @brief 条件判定 `(!libis_dis_zero(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_zis_imaginary(x);
 @endcode
 @see libis_dis_zero()
 @endif
 */
int libis_zis_imaginary(dcomplex x){ return (!libis_dis_zero(Z_I(x))); }

/** @} */

/////////////////////////////////////////////



//EOF
