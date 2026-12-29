/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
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
 zget_polar(r, theta, z);
 @endcode
 @see dabs_z()
 @else
 @brief 極座標への変換 `r = |z|, theta = arg(z)`。
 @param[out] r 動径。
 @param[out] theta 偏角（ラジアン）。
 @param[in] z 被演算数 z。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 通常の浮動小数点値は double 精度。
 @code{.c}
 zget_polar(r, theta, z);
 @endcode
 @see dabs_z()
 @endif
 */
void zget_polar(double *r, double *theta, dcomplex z)
{
  (*r)=dabs_z(z);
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
 dcomplex result = zset_polar(r, theta);
 @endcode
 @see ISO C, math.h
 @else
 @brief 極座標から直交座標への変換 `r * exp(i theta)`。
 @param[in] r 極座標の動径。
 @param[in] theta 偏角（ラジアン）。
 @return 極座標から直交座標への変換（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zset_polar(r, theta);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zset_polar(double r, double theta)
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
 @return Binary exponent (int).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = zget_exp(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 二進指数。
 @param[in] x 入力値。
 @return 二進指数（int）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = zget_exp(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int zget_exp(dcomplex x)
{
  int pr,pi;
  frexp(Z_R(x),&pr);
  frexp(Z_I(x),&pi);
  return pr>=pi?pr:pi;
}


/**
 @if en
 @brief Decimal digit adjustment.
 @param[in] x Input value.
 @param[in] digits Digit count.
 @return Decimal digit adjustment (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = dtrunc10_d(x, digits);
 @endcode
 @see ISO C, math.h
 @else
 @brief 十進桁数の調整。
 @param[in] x 入力値。
 @param[in] digits 桁数。
 @return 十進桁数の調整（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = dtrunc10_d(x, digits);
 @endcode
 @see ISO C, math.h
 @endif
 */
double dtrunc10_d(double x, int digits)
{
  double a,y;
  // a=10^(floor(log10(abs(x)))-(digits-1))
  a=pow(10,floor(log10(fabs(x))-digits+1));
  // y=fix(x/a)*a
  y=trunc(x/a)*a;
  return y;
}

/**
 @if en
 @brief Decimal digit adjustment.
 @param[in] x Input value.
 @param[in] digits Digit count.
 @return Decimal digit adjustment (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = ztrunc10_z(x, digits);
 @endcode
 @see dtrunc10_d()
 @else
 @brief 十進桁数の調整。
 @param[in] x 入力値。
 @param[in] digits 桁数。
 @return 十進桁数の調整（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = ztrunc10_z(x, digits);
 @endcode
 @see dtrunc10_d()
 @endif
 */
dcomplex ztrunc10_z(dcomplex x, int digits)
{
  dcomplex y;
  Z_R(y)=dtrunc10_d(Z_R(x),digits);
  Z_I(y)=dtrunc10_d(Z_I(x),digits);
  return y;
}

/**
 @if en
 @brief Binary digit adjustment.
 @param[in] x Input value.
 @param[in] digits Digit count.
 @return Binary digit adjustment (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = dtrunc2_d(x, digits);
 @endcode
 @see ISO C, math.h
 @else
 @brief 二進桁数の調整。
 @param[in] x 入力値。
 @param[in] digits 桁数。
 @return 二進桁数の調整（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = dtrunc2_d(x, digits);
 @endcode
 @see ISO C, math.h
 @endif
 */
double dtrunc2_d(double x, int digits)
{
  double a,y;
  // a=2^(floor(log2(abs(x)))-(digits-1))
  a=pow(2,floor(log2(fabs(x))-digits+1));
  // y=fix(x/a)*a
  y=trunc(x/a)*a;
  return y;
}

/**
 @if en
 @brief Binary digit adjustment.
 @param[in] x Input value.
 @param[in] digits Digit count.
 @return Binary digit adjustment (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = ztrunc2_z(x, digits);
 @endcode
 @see dtrunc2_d()
 @else
 @brief 二進桁数の調整。
 @param[in] x 入力値。
 @param[in] digits 桁数。
 @return 二進桁数の調整（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = ztrunc2_z(x, digits);
 @endcode
 @see dtrunc2_d()
 @endif
 */
dcomplex ztrunc2_z(dcomplex x, int digits)
{
  dcomplex y;
  Z_R(y)=dtrunc2_d(Z_R(x),digits);
  Z_I(y)=dtrunc2_d(Z_I(x),digits);
  return y;
}

/**
 @if en
 @brief Negate `-x`.
 @param[in] x Input value.
 @return Negate (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zneg_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 符号反転 `-x`。
 @param[in] x 入力値。
 @return 符号反転（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zneg_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zneg_z(dcomplex x)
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
 dcomplex result = zneg_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 符号反転 `-x`。
 @param[in] x 入力値。
 @return 符号反転（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zneg_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zneg_d(double x)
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
 dcomplex result = zinv_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 逆数 `1/x`。
 @param[in] x 入力値。
 @return 逆数（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zinv_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zinv_z(dcomplex x)
{
  dcomplex z;
  double den;
  den=Z_R(x)*Z_R(x)+Z_I(x)*Z_I(x);
  Z_R(z)= Z_R(x)/den;
  Z_I(z)=-Z_I(x)/den;
  return z;
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[in] x Input value.
 @return Reciprocal (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zinv_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 逆数 `1/x`。
 @param[in] x 入力値。
 @return 逆数（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zinv_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zinv_d(double x)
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
 double result = dabs_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 絶対値 `|x|`。
 @param[in] x 入力値。
 @return 絶対値（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = dabs_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double dabs_z(dcomplex x)
{
  return sqrt(Z_R(x)*Z_R(x)+Z_I(x)*Z_I(x));
}

/**
 @if en
 @brief Absolute value `|x|`.
 @param[in] x Input value.
 @return Absolute value (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = dabs_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 絶対値 `|x|`。
 @param[in] x 入力値。
 @return 絶対値（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = dabs_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double dabs_d(double x)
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
 double result = dabs2_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 絶対値の二乗 `|x|²`。
 @param[in] x 入力値。
 @return 絶対値の二乗（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = dabs2_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double dabs2_z(dcomplex x)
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
 double result = dabs2_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 絶対値の二乗 `|x|²`。
 @param[in] x 入力値。
 @return 絶対値の二乗（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = dabs2_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double dabs2_d(double x)
{
  return x*x;
}

/**
 @if en
 @brief Normalize the direction.
 @param[in] x Input value.
 @return Normalize the direction (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = znormalize_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 方向の正規化。
 @param[in] x 入力値。
 @return 方向の正規化（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = znormalize_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex znormalize_z(dcomplex x)
{
  double a;
  dcomplex z;
  if(Z_R(x)==0 && Z_I(x)==0){
    Z_R(z)=0;
    Z_I(z)=0;
  }else{
    a=sqrt(Z_R(x)*Z_R(x)+Z_I(x)*Z_I(x));
    Z_R(z)=Z_R(x)/a;
    Z_I(z)=Z_I(x)/a;
  }
  return z;
}

/**
 @if en
 @brief Normalize the direction.
 @param[in] x Input value.
 @return Normalize the direction (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = dnormalize_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 方向の正規化。
 @param[in] x 入力値。
 @return 方向の正規化（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = dnormalize_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex dnormalize_d(double x)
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
 double result = dsqrt_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `sqrt(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = dsqrt_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double dsqrt_d(double x)
{
  return sqrt(x);
}

/**
 @if en
 @brief Evaluate the scalar function `sqrt(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zsqrt_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `sqrt(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zsqrt_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zsqrt_d(double x)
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
 @return Evaluate the scalar function (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zsqrt_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `sqrt(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zsqrt_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zsqrt_z(dcomplex x)
{
  return zpow_zd(x,0.5);
}

/**
 @if en
 @brief Evaluate the scalar function `exp(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zexp_z(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `exp(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zexp_z(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zexp_z(dcomplex x)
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
 dcomplex result = zexp_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `exp(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zexp_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zexp_d(double x)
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
 double result = dexp_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `exp(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = dexp_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double dexp_d(double x)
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
 double result = dlog_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `log(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = dlog_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double dlog_d(double x)
{
  return log(x);
}

/**
 @if en
 @brief Evaluate the scalar function `log(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zlog_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `log(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zlog_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zlog_d(double x)
{
  dcomplex y;
  if(x==0)    { Z_R(y)=log(0);  Z_I(y)=log(0); }
  else if(x>0){ Z_R(y)=log(x);  Z_I(y)=0; }
  else        { Z_R(y)=log(-x); Z_I(y)=M_PI; }
  return y;
}

/**
 @if en
 @brief Evaluate the scalar function `log(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zlog_z(x);
 @endcode
 @see zget_polar()
 @else
 @brief スカラー関数の計算 `log(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zlog_z(x);
 @endcode
 @see zget_polar()
 @endif
 */
dcomplex zlog_z(dcomplex x)
{
  dcomplex y;
  double r,theta;
  zget_polar(&r,&theta,x); // x=r*exp(i*theta)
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
 double result = dlog10_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `log10(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = dlog10_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
double dlog10_d(double x)
{
  return log10(x);
}

/**
 @if en
 @brief Evaluate the scalar function `log10(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zlog10_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `log10(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zlog10_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zlog10_d(double x)
{
  dcomplex y;
  if(x==0)    { Z_R(y)=log10(0);  Z_I(y)=log10(0); }
  else if(x>0){ Z_R(y)=log10(x);  Z_I(y)=0; }
  else        { Z_R(y)=log10(-x); Z_I(y)=M_PI/log(10); }
  return y;
}

/**
 @if en
 @brief Evaluate the scalar function `log2(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zlog2_d(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief スカラー関数の計算 `log2(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zlog2_d(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zlog2_d(double x)
{
  dcomplex y;
  if(x==0)    { Z_R(y)=log2(0);  Z_I(y)=log2(0); }
  else if(x>0){ Z_R(y)=log2(x);  Z_I(y)=0; }
  else        { Z_R(y)=log2(-x); Z_I(y)=M_PI/log(2); }
  return y;
}

/**
 @if en
 @brief Evaluate the scalar function `log10(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zlog10_z(x);
 @endcode
 @see zget_polar()
 @else
 @brief スカラー関数の計算 `log10(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zlog10_z(x);
 @endcode
 @see zget_polar()
 @endif
 */
dcomplex zlog10_z(dcomplex x)
{
  dcomplex y;
  double r,theta;
  zget_polar(&r,&theta,x); // x=r*exp(i*theta)
  Z_R(y)=log10(r);         // y=(log(r)+i*theta)/log(10)
  Z_I(y)=theta/log(10);    // y=(log(r)+i*theta)/log(10)
  return y;
}

/**
 @if en
 @brief Evaluate the scalar function `log2(x)`.
 @param[in] x Input value.
 @return Evaluate the scalar function (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zlog2_z(x);
 @endcode
 @see zget_polar()
 @else
 @brief スカラー関数の計算 `log2(x)`。
 @param[in] x 入力値。
 @return スカラー関数の計算（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zlog2_z(x);
 @endcode
 @see zget_polar()
 @endif
 */
dcomplex zlog2_z(dcomplex x)
{
  dcomplex y;
  double r,theta;
  zget_polar(&r,&theta,x); // x=r*exp(i*theta)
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
 dcomplex result = zadd_zz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 和 `x + y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 和（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zadd_zz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zadd_zz(dcomplex x, dcomplex y)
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
 dcomplex result = zadd_zd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 和 `x + y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 和（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zadd_zd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zadd_zd(dcomplex x, double y)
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
 dcomplex result = zadd_dz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 和 `x + y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 和（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zadd_dz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zadd_dz(double x, dcomplex y)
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
 dcomplex result = zsub_zz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 差 `x - y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 差（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zsub_zz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zsub_zz(dcomplex x, dcomplex y)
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
 dcomplex result = zsub_zd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 差 `x - y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 差（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zsub_zd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zsub_zd(dcomplex x, double y)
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
 dcomplex result = zsub_dz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 差 `x - y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 差（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zsub_dz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zsub_dz(double x, dcomplex y)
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
 dcomplex result = zmul_zz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 積 `x * y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 積（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zmul_zz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zmul_zz(dcomplex x, dcomplex y)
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
 dcomplex result = zmul_zd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 積 `x * y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 積（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zmul_zd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zmul_zd(dcomplex x, double y)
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
 dcomplex result = zmul_dz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 積 `x * y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 積（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zmul_dz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zmul_dz(double x, dcomplex y)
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
 dcomplex result = zdot_zz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 第1因子を共役にした積（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zdot_zz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zdot_zz(dcomplex x, dcomplex y)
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
 dcomplex result = zdot_zd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 第1因子を共役にした積（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zdot_zd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zdot_zd(dcomplex x, double y)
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
 dcomplex result = zdot_dz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 第1因子を共役にした積（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zdot_dz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zdot_dz(double x, dcomplex y)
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
 dcomplex result = zdiv_zz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 商 `x / y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 商（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zdiv_zz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zdiv_zz(dcomplex x, dcomplex y)
{
  dcomplex z;
  double den;
  den=Z_R(y)*Z_R(y)+Z_I(y)*Z_I(y);
  Z_R(z)=( Z_R(x)*Z_R(y)+Z_I(x)*Z_I(y))/den; // xr*yr+xi*yi
  Z_I(z)=(-Z_R(x)*Z_I(y)+Z_I(x)*Z_R(y))/den; // xi*yr-xr*yi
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
 dcomplex result = zdiv_zd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 商 `x / y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 商（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zdiv_zd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zdiv_zd(dcomplex x, double y)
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
 dcomplex result = zdiv_dz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 商 `x / y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 商（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zdiv_dz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
dcomplex zdiv_dz(double x, dcomplex y)
{
  dcomplex z;
  double den;
  den=Z_R(y)*Z_R(y)+Z_I(y)*Z_I(y);
  Z_R(z)= x*Z_R(y)/den;
  Z_I(z)=-x*Z_I(y)/den;
  return z;
}

/**
 @if en
 @brief Power `x^y`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Power (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zpow_zd(x, y);
 @endcode
 @see zget_polar(), zset_polar()
 @else
 @brief べき乗 `x^y`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return べき乗（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zpow_zd(x, y);
 @endcode
 @see zget_polar(), zset_polar()
 @endif
 */
dcomplex zpow_zd(dcomplex x, double y)
{
  dcomplex z;
  double r,theta;
  zget_polar(&r,&theta,x); // x=r*exp(i*theta)
  r=pow(r,y);              // r=r^y
  theta=theta*y;           // theta=theta*y
  z=zset_polar(r,theta);   // z=r^y*cos(theta*y)+i*r^y*sin(theta*y)
  return z;
}

/**
 @if en
 @brief Select the larger operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Select the larger operand (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zmax2_zz(x, y);
 @endcode
 @see ge_zz()
 @else
 @brief 大きい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 大きい方の選択（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zmax2_zz(x, y);
 @endcode
 @see ge_zz()
 @endif
 */
dcomplex zmax2_zz(dcomplex x, dcomplex y){             if(ge_zz(x,y)){               return x; }else{               return y; } }
/**
 @if en
 @brief Select the larger operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Select the larger operand (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zmax2_zd(x, y);
 @endcode
 @see ge_zd()
 @else
 @brief 大きい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 大きい方の選択（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zmax2_zd(x, y);
 @endcode
 @see ge_zd()
 @endif
 */
dcomplex zmax2_zd(dcomplex x, double   y){ dcomplex z; if(ge_zd(x,y)){               return x; }else{ Z_SET(z,y,0); return z; } }
/**
 @if en
 @brief Select the larger operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Select the larger operand (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zmax2_dz(x, y);
 @endcode
 @see ge_dz()
 @else
 @brief 大きい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 大きい方の選択（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zmax2_dz(x, y);
 @endcode
 @see ge_dz()
 @endif
 */
dcomplex zmax2_dz(double   x, dcomplex y){ dcomplex z; if(ge_dz(x,y)){ Z_SET(z,x,0); return z; }else{               return y; } }
/**
 @if en
 @brief Select the larger operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Select the larger operand (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zmax2_dd(x, y);
 @endcode
 @see ge_dd()
 @else
 @brief 大きい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 大きい方の選択（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zmax2_dd(x, y);
 @endcode
 @see ge_dd()
 @endif
 */
dcomplex zmax2_dd(double   x, double   y){ dcomplex z; if(ge_dd(x,y)){ Z_SET(z,x,0); return z; }else{ Z_SET(z,y,0); return z; } }
/**
 @if en
 @brief Select the larger operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Select the larger operand (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = dmax2_dd(x, y);
 @endcode
 @see ge_dd()
 @else
 @brief 大きい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 大きい方の選択（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = dmax2_dd(x, y);
 @endcode
 @see ge_dd()
 @endif
 */
double   dmax2_dd(double   x, double   y){             if(ge_dd(x,y)){               return x; }else{               return y; } }

/**
 @if en
 @brief Select the smaller operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Select the smaller operand (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zmin2_zz(x, y);
 @endcode
 @see le_zz()
 @else
 @brief 小さい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 小さい方の選択（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zmin2_zz(x, y);
 @endcode
 @see le_zz()
 @endif
 */
dcomplex zmin2_zz(dcomplex x, dcomplex y){             if(le_zz(x,y)){               return x; }else{               return y; } }
/**
 @if en
 @brief Select the smaller operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Select the smaller operand (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zmin2_zd(x, y);
 @endcode
 @see le_zd()
 @else
 @brief 小さい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 小さい方の選択（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zmin2_zd(x, y);
 @endcode
 @see le_zd()
 @endif
 */
dcomplex zmin2_zd(dcomplex x, double   y){ dcomplex z; if(le_zd(x,y)){               return x; }else{ Z_SET(z,y,0); return z; } }
/**
 @if en
 @brief Select the smaller operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Select the smaller operand (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zmin2_dz(x, y);
 @endcode
 @see le_dz()
 @else
 @brief 小さい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 小さい方の選択（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zmin2_dz(x, y);
 @endcode
 @see le_dz()
 @endif
 */
dcomplex zmin2_dz(double   x, dcomplex y){ dcomplex z; if(le_dz(x,y)){ Z_SET(z,x,0); return z; }else{               return y; } }
/**
 @if en
 @brief Select the smaller operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Select the smaller operand (dcomplex).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 dcomplex result = zmin2_dd(x, y);
 @endcode
 @see le_dd()
 @else
 @brief 小さい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 小さい方の選択（dcomplex）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = zmin2_dd(x, y);
 @endcode
 @see le_dd()
 @endif
 */
dcomplex zmin2_dd(double   x, double   y){ dcomplex z; if(le_dd(x,y)){ Z_SET(z,x,0); return z; }else{ Z_SET(z,y,0); return z; } }
/**
 @if en
 @brief Select the smaller operand.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Select the smaller operand (double).
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 double result = dmin2_dd(x, y);
 @endcode
 @see le_dd()
 @else
 @brief 小さい方の選択。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 小さい方の選択（double）。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = dmin2_dd(x, y);
 @endcode
 @see le_dd()
 @endif
 */
double   dmin2_dd(double   x, double   y){             if(le_dd(x,y)){               return x; }else{               return y; } }

/** @} */

/////////////////////////////////////////////

/** @name dcomplex型に関する関数 x<=>y */
/** @{ */

static int __zcmp_order=0;

/**
 @if en
 @brief Order by real then imaginary part.
 @details No arguments. No return value.
 @code{.c}
 zcmp_set_real_imag();
 @endcode
 @see ISO C, math.h
 @else
 @brief 実部、虚部の順で比較する設定。
 @details 引数なし。 戻り値なし。
 @code{.c}
 zcmp_set_real_imag();
 @endcode
 @see ISO C, math.h
 @endif
 */
void zcmp_set_real_imag()
{
  __zcmp_order=0;
}

/**
 @if en
 @brief Order by magnitude then angle.
 @details No arguments. No return value.
 @code{.c}
 zcmp_set_abs_arg();
 @endcode
 @see ISO C, math.h
 @else
 @brief 絶対値、偏角の順で比較する設定。
 @details 引数なし。 戻り値なし。
 @code{.c}
 zcmp_set_abs_arg();
 @endcode
 @see ISO C, math.h
 @endif
 */
void zcmp_set_abs_arg()
{
  __zcmp_order=1;
}

/**
 @if en
 @brief Comparison mode, zero for Cartesian order.
 @return Comparison mode, zero for Cartesian order (int).
 @details No arguments.
 @code{.c}
 int result = zcmp_get_type();
 @endcode
 @see ISO C, math.h
 @else
 @brief 比較モード（ゼロは直交座標順）。
 @return 比較モード（ゼロは直交座標順）（int）。
 @details 引数なし。
 @code{.c}
 int result = zcmp_get_type();
 @endcode
 @see ISO C, math.h
 @endif
 */
int zcmp_get_type()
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
 int result = cmp_dd(x, y);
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
 int result = cmp_dd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
int cmp_dd(double x, double y)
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
 @return Sign of the comparison for ordered inputs.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = cmp_zz(x, y);
 @endcode
 @see zcmp_get_type(), zget_polar(), cmp_dd()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = cmp_zz(x, y);
 @endcode
 @see zcmp_get_type(), zget_polar(), cmp_dd()
 @endif
 */
int cmp_zz(dcomplex x, dcomplex y)
{
  double xr,yr,xt,yt;
  int value;
  if(zcmp_get_type()){
    zget_polar(&xr,&xt,x);
    zget_polar(&yr,&yt,y);
    value=cmp_dd(xr,yr);
    if(value==0){ value=cmp_dd(xt,yt); }
    return value;
  }else{
    value=cmp_dd(Z_R(x),Z_R(y));
    if(value!=0){ return value; }
    return cmp_dd(Z_I(x),Z_I(y));
  }
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = cmp_zd(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = cmp_zd(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
int cmp_zd(dcomplex x, double y)
{
  dcomplex a;
  Z_SET(a,y,0);
  return cmp_zz(x,a);
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = cmp_dz(x, y);
 @endcode
 @see ISO C, math.h
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = cmp_dz(x, y);
 @endcode
 @see ISO C, math.h
 @endif
 */
int cmp_dz(double x, dcomplex y)
{
  dcomplex a;
  Z_SET(a,x,0);
  return cmp_zz(a,y);
}

/**
 @if en
 @brief Test `(!zis_nan(x)&&!zis_nan(y)&&cmp_zz(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 eq_zz(x, y);
 @endcode
 @see cmp_zz()
 @else
 @brief 判定式は `(!zis_nan(x)&&!zis_nan(y)&&cmp_zz(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 eq_zz(x, y);
 @endcode
 @see cmp_zz()
 @endif
 */
int eq_zz(dcomplex x, dcomplex y){ return (!zis_nan(x) && !zis_nan(y) && cmp_zz(x,y)==0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!dis_nan(y)&&cmp_zd(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 eq_zd(x, y);
 @endcode
 @see cmp_zd()
 @else
 @brief 判定式は `(!zis_nan(x)&&!dis_nan(y)&&cmp_zd(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 eq_zd(x, y);
 @endcode
 @see cmp_zd()
 @endif
 */
int eq_zd(dcomplex x, double   y){ return (!zis_nan(x) && !dis_nan(y) && cmp_zd(x,y)==0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!zis_nan(y)&&cmp_dz(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 eq_dz(x, y);
 @endcode
 @see cmp_dz()
 @else
 @brief 判定式は `(!dis_nan(x)&&!zis_nan(y)&&cmp_dz(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 eq_dz(x, y);
 @endcode
 @see cmp_dz()
 @endif
 */
int eq_dz(double   x, dcomplex y){ return (!dis_nan(x) && !zis_nan(y) && cmp_dz(x,y)==0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!dis_nan(y)&&cmp_dd(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Arguments are passed by value.
 @code{.c}
 eq_dd(x, y);
 @endcode
 @see cmp_dd()
 @else
 @brief 判定式は `(!dis_nan(x)&&!dis_nan(y)&&cmp_dd(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 引数は値渡し。
 @code{.c}
 eq_dd(x, y);
 @endcode
 @see cmp_dd()
 @endif
 */
int eq_dd(double   x, double   y){ return (!dis_nan(x) && !dis_nan(y) && cmp_dd(x,y)==0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!zis_nan(y)&&cmp_zz(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 ne_zz(x, y);
 @endcode
 @see cmp_zz()
 @else
 @brief 判定式は `(!zis_nan(x)&&!zis_nan(y)&&cmp_zz(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 ne_zz(x, y);
 @endcode
 @see cmp_zz()
 @endif
 */
int ne_zz(dcomplex x, dcomplex y){ return (!zis_nan(x) && !zis_nan(y) && cmp_zz(x,y)!=0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!dis_nan(y)&&cmp_zd(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 ne_zd(x, y);
 @endcode
 @see cmp_zd()
 @else
 @brief 判定式は `(!zis_nan(x)&&!dis_nan(y)&&cmp_zd(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 ne_zd(x, y);
 @endcode
 @see cmp_zd()
 @endif
 */
int ne_zd(dcomplex x, double   y){ return (!zis_nan(x) && !dis_nan(y) && cmp_zd(x,y)!=0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!zis_nan(y)&&cmp_dz(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 ne_dz(x, y);
 @endcode
 @see cmp_dz()
 @else
 @brief 判定式は `(!dis_nan(x)&&!zis_nan(y)&&cmp_dz(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 ne_dz(x, y);
 @endcode
 @see cmp_dz()
 @endif
 */
int ne_dz(double   x, dcomplex y){ return (!dis_nan(x) && !zis_nan(y) && cmp_dz(x,y)!=0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!dis_nan(y)&&cmp_dd(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Arguments are passed by value.
 @code{.c}
 ne_dd(x, y);
 @endcode
 @see cmp_dd()
 @else
 @brief 判定式は `(!dis_nan(x)&&!dis_nan(y)&&cmp_dd(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 引数は値渡し。
 @code{.c}
 ne_dd(x, y);
 @endcode
 @see cmp_dd()
 @endif
 */
int ne_dd(double   x, double   y){ return (!dis_nan(x) && !dis_nan(y) && cmp_dd(x,y)!=0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!zis_nan(y)&&cmp_zz(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 gt_zz(x, y);
 @endcode
 @see cmp_zz()
 @else
 @brief 判定式は `(!zis_nan(x)&&!zis_nan(y)&&cmp_zz(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 gt_zz(x, y);
 @endcode
 @see cmp_zz()
 @endif
 */
int gt_zz(dcomplex x, dcomplex y){ return (!zis_nan(x) && !zis_nan(y) && cmp_zz(x,y)>0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!dis_nan(y)&&cmp_zd(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 gt_zd(x, y);
 @endcode
 @see cmp_zd()
 @else
 @brief 判定式は `(!zis_nan(x)&&!dis_nan(y)&&cmp_zd(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 gt_zd(x, y);
 @endcode
 @see cmp_zd()
 @endif
 */
int gt_zd(dcomplex x, double   y){ return (!zis_nan(x) && !dis_nan(y) && cmp_zd(x,y)>0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!zis_nan(y)&&cmp_dz(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 gt_dz(x, y);
 @endcode
 @see cmp_dz()
 @else
 @brief 判定式は `(!dis_nan(x)&&!zis_nan(y)&&cmp_dz(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 gt_dz(x, y);
 @endcode
 @see cmp_dz()
 @endif
 */
int gt_dz(double   x, dcomplex y){ return (!dis_nan(x) && !zis_nan(y) && cmp_dz(x,y)>0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!dis_nan(y)&&cmp_dd(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Arguments are passed by value.
 @code{.c}
 gt_dd(x, y);
 @endcode
 @see cmp_dd()
 @else
 @brief 判定式は `(!dis_nan(x)&&!dis_nan(y)&&cmp_dd(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 引数は値渡し。
 @code{.c}
 gt_dd(x, y);
 @endcode
 @see cmp_dd()
 @endif
 */
int gt_dd(double   x, double   y){ return (!dis_nan(x) && !dis_nan(y) && cmp_dd(x,y)>0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!zis_nan(y)&&cmp_zz(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 ge_zz(x, y);
 @endcode
 @see cmp_zz()
 @else
 @brief 判定式は `(!zis_nan(x)&&!zis_nan(y)&&cmp_zz(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 ge_zz(x, y);
 @endcode
 @see cmp_zz()
 @endif
 */
int ge_zz(dcomplex x, dcomplex y){ return (!zis_nan(x) && !zis_nan(y) && cmp_zz(x,y)>=0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!dis_nan(y)&&cmp_zd(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 ge_zd(x, y);
 @endcode
 @see cmp_zd()
 @else
 @brief 判定式は `(!zis_nan(x)&&!dis_nan(y)&&cmp_zd(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 ge_zd(x, y);
 @endcode
 @see cmp_zd()
 @endif
 */
int ge_zd(dcomplex x, double   y){ return (!zis_nan(x) && !dis_nan(y) && cmp_zd(x,y)>=0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!zis_nan(y)&&cmp_dz(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 ge_dz(x, y);
 @endcode
 @see cmp_dz()
 @else
 @brief 判定式は `(!dis_nan(x)&&!zis_nan(y)&&cmp_dz(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 ge_dz(x, y);
 @endcode
 @see cmp_dz()
 @endif
 */
int ge_dz(double   x, dcomplex y){ return (!dis_nan(x) && !zis_nan(y) && cmp_dz(x,y)>=0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!dis_nan(y)&&cmp_dd(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Arguments are passed by value.
 @code{.c}
 ge_dd(x, y);
 @endcode
 @see cmp_dd()
 @else
 @brief 判定式は `(!dis_nan(x)&&!dis_nan(y)&&cmp_dd(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 引数は値渡し。
 @code{.c}
 ge_dd(x, y);
 @endcode
 @see cmp_dd()
 @endif
 */
int ge_dd(double   x, double   y){ return (!dis_nan(x) && !dis_nan(y) && cmp_dd(x,y)>=0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!zis_nan(y)&&cmp_zz(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 lt_zz(x, y);
 @endcode
 @see cmp_zz()
 @else
 @brief 判定式は `(!zis_nan(x)&&!zis_nan(y)&&cmp_zz(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 lt_zz(x, y);
 @endcode
 @see cmp_zz()
 @endif
 */
int lt_zz(dcomplex x, dcomplex y){ return (!zis_nan(x) && !zis_nan(y) && cmp_zz(x,y)<0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!dis_nan(y)&&cmp_zd(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 lt_zd(x, y);
 @endcode
 @see cmp_zd()
 @else
 @brief 判定式は `(!zis_nan(x)&&!dis_nan(y)&&cmp_zd(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 lt_zd(x, y);
 @endcode
 @see cmp_zd()
 @endif
 */
int lt_zd(dcomplex x, double   y){ return (!zis_nan(x) && !dis_nan(y) && cmp_zd(x,y)<0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!zis_nan(y)&&cmp_dz(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 lt_dz(x, y);
 @endcode
 @see cmp_dz()
 @else
 @brief 判定式は `(!dis_nan(x)&&!zis_nan(y)&&cmp_dz(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 lt_dz(x, y);
 @endcode
 @see cmp_dz()
 @endif
 */
int lt_dz(double   x, dcomplex y){ return (!dis_nan(x) && !zis_nan(y) && cmp_dz(x,y)<0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!dis_nan(y)&&cmp_dd(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Arguments are passed by value.
 @code{.c}
 lt_dd(x, y);
 @endcode
 @see cmp_dd()
 @else
 @brief 判定式は `(!dis_nan(x)&&!dis_nan(y)&&cmp_dd(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 引数は値渡し。
 @code{.c}
 lt_dd(x, y);
 @endcode
 @see cmp_dd()
 @endif
 */
int lt_dd(double   x, double   y){ return (!dis_nan(x) && !dis_nan(y) && cmp_dd(x,y)<0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!zis_nan(y)&&cmp_zz(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 le_zz(x, y);
 @endcode
 @see cmp_zz()
 @else
 @brief 判定式は `(!zis_nan(x)&&!zis_nan(y)&&cmp_zz(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 le_zz(x, y);
 @endcode
 @see cmp_zz()
 @endif
 */
int le_zz(dcomplex x, dcomplex y){ return (!zis_nan(x) && !zis_nan(y) && cmp_zz(x,y)<=0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!dis_nan(y)&&cmp_zd(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 le_zd(x, y);
 @endcode
 @see cmp_zd()
 @else
 @brief 判定式は `(!zis_nan(x)&&!dis_nan(y)&&cmp_zd(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 le_zd(x, y);
 @endcode
 @see cmp_zd()
 @endif
 */
int le_zd(dcomplex x, double   y){ return (!zis_nan(x) && !dis_nan(y) && cmp_zd(x,y)<=0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!zis_nan(y)&&cmp_dz(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details zcmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Arguments are passed by value.
 @code{.c}
 le_dz(x, y);
 @endcode
 @see cmp_dz()
 @else
 @brief 判定式は `(!dis_nan(x)&&!zis_nan(y)&&cmp_dz(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details zcmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 引数は値渡し。
 @code{.c}
 le_dz(x, y);
 @endcode
 @see cmp_dz()
 @endif
 */
int le_dz(double   x, dcomplex y){ return (!dis_nan(x) && !zis_nan(y) && cmp_dz(x,y)<=0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!dis_nan(y)&&cmp_dd(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare stored values without rounding. Arguments are passed by value.
 @code{.c}
 le_dd(x, y);
 @endcode
 @see cmp_dd()
 @else
 @brief 判定式は `(!dis_nan(x)&&!dis_nan(y)&&cmp_dd(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 格納値を丸めずに比較する。 引数は値渡し。
 @code{.c}
 le_dd(x, y);
 @endcode
 @see cmp_dd()
 @endif
 */
int le_dd(double   x, double   y){ return (!dis_nan(x) && !dis_nan(y) && cmp_dd(x,y)<=0); }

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
 int result = dis_nan(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `isnan(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = dis_nan(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int dis_nan(double x){ return isnan(x); }

/**
 @if en
 @brief Evaluate the predicate `isinf(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = dis_inf(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `isinf(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = dis_inf(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int dis_inf(double x){ return isinf(x); }

/**
 @if en
 @brief Evaluate the predicate `isfinite(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = dis_finite(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `isfinite(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = dis_finite(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int dis_finite(double x){ return isfinite(x); }

/**
 @if en
 @brief Evaluate the predicate `isfinite(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = dis_number(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `isfinite(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = dis_number(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int dis_number(double x){ return isfinite(x); }

/**
 @if en
 @brief Evaluate the predicate `(isfinite(x)&&x==0)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = dis_zero(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `(isfinite(x)&&x==0)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = dis_zero(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int dis_zero(double x){ return (isfinite(x) && x==0); }

/**
 @if en
 @brief Evaluate the predicate `(isfinite(x)&&x>0)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = dis_positive(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `(isfinite(x)&&x>0)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = dis_positive(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int dis_positive(double x){ return (isfinite(x) && x>0); }

/**
 @if en
 @brief Evaluate the predicate `(isfinite(x)&&x<0)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = dis_negative(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `(isfinite(x)&&x<0)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = dis_negative(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int dis_negative(double x){ return (isfinite(x) && x<0); }

/**
 @if en
 @brief Evaluate the predicate `integer(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = dis_integer(x);
 @endcode
 @see ISO C, math.h
 @else
 @brief 条件判定 `integer(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = dis_integer(x);
 @endcode
 @see ISO C, math.h
 @endif
 */
int dis_integer(double x)
{
  double a;
  a=floor(x);
  if(a==x){ return 1; }
  else    { return 0;}
}

/** @} */

/////////////////////////////////////////////

/** @name dcomplex型に関する問合せ関数 */
/** @{ */

/**
 @if en
 @brief Evaluate the predicate `(dis_nan(Z_R(x))||dis_nan(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = zis_nan(x);
 @endcode
 @see dis_nan()
 @else
 @brief 条件判定 `(dis_nan(Z_R(x))||dis_nan(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = zis_nan(x);
 @endcode
 @see dis_nan()
 @endif
 */
int zis_nan(dcomplex x){ return (dis_nan(Z_R(x)) || dis_nan(Z_I(x))); }

/**
 @if en
 @brief Evaluate the predicate `(dis_inf(Z_R(x))||dis_inf(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = zis_inf(x);
 @endcode
 @see dis_inf()
 @else
 @brief 条件判定 `(dis_inf(Z_R(x))||dis_inf(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = zis_inf(x);
 @endcode
 @see dis_inf()
 @endif
 */
int zis_inf(dcomplex x){ return (dis_inf(Z_R(x)) || dis_inf(Z_I(x))); }

/**
 @if en
 @brief Evaluate the predicate `(dis_finite(Z_R(x))&&dis_finite(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = zis_finite(x);
 @endcode
 @see dis_finite()
 @else
 @brief 条件判定 `(dis_finite(Z_R(x))&&dis_finite(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = zis_finite(x);
 @endcode
 @see dis_finite()
 @endif
 */
int zis_finite(dcomplex x){ return (dis_finite(Z_R(x)) && dis_finite(Z_I(x))); }

/**
 @if en
 @brief Evaluate the predicate `(dis_number(Z_R(x))&&dis_number(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = zis_number(x);
 @endcode
 @see dis_number()
 @else
 @brief 条件判定 `(dis_number(Z_R(x))&&dis_number(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = zis_number(x);
 @endcode
 @see dis_number()
 @endif
 */
int zis_number(dcomplex x){ return (dis_number(Z_R(x)) && dis_number(Z_I(x))); }

/**
 @if en
 @brief Evaluate the predicate `(dis_zero(Z_R(x))&&dis_zero(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = zis_zero(x);
 @endcode
 @see dis_zero()
 @else
 @brief 条件判定 `(dis_zero(Z_R(x))&&dis_zero(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = zis_zero(x);
 @endcode
 @see dis_zero()
 @endif
 */
int zis_zero(dcomplex x){ return (dis_zero(Z_R(x)) && dis_zero(Z_I(x))); }

/**
 @if en
 @brief Evaluate the predicate `(dis_zero(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = zis_real(x);
 @endcode
 @see dis_zero()
 @else
 @brief 条件判定 `(dis_zero(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = zis_real(x);
 @endcode
 @see dis_zero()
 @endif
 */
int zis_real(dcomplex x){ return (dis_zero(Z_I(x))); }

/**
 @if en
 @brief Evaluate the predicate `(dis_zero(Z_R(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = zis_pure_imaginary(x);
 @endcode
 @see dis_zero()
 @else
 @brief 条件判定 `(dis_zero(Z_R(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = zis_pure_imaginary(x);
 @endcode
 @see dis_zero()
 @endif
 */
int zis_pure_imaginary(dcomplex x){ return (dis_zero(Z_R(x))); }

/**
 @if en
 @brief Evaluate the predicate `(!dis_zero(Z_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Arguments are passed by value. Native floating-point values use double.
 @code{.c}
 int result = zis_imaginary(x);
 @endcode
 @see dis_zero()
 @else
 @brief 条件判定 `(!dis_zero(Z_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 引数は値渡し。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = zis_imaginary(x);
 @endcode
 @see dis_zero()
 @endif
 */
int zis_imaginary(dcomplex x){ return (!dis_zero(Z_I(x))); }

/** @} */

/////////////////////////////////////////////



//EOF
