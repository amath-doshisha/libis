/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<isys.h>
#include <float.h>
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_dcomplex.h"
#include"is_cmulti.h"
#include"is_cmat.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_func.h"

/**
 @file icmulti.c
 @if en
 @brief Scalar operations for multiple-precision complex intervals.
 @see @ref icvec.c, @ref icmat.c
 @else
 @brief 多倍長精度の複素区間を用いたスカラー演算。
 @see @ref icvec.c, @ref icmat.c
 @endif
 */

#define RA(X,P) ((X)=libis_rallocate_prec(P))
#define CA(X,P) ((X)=libis_callocate_prec(P))
#define RF(X) ((X)=libis_rmfree(X))
#define CF(X) ((X)=libis_cmfree(X))
#define RAr(X,P) ((X)=libis_rallocate_prec(libis_rget_prec(P)))
#define CAr(X,P) ((X)=libis_callocate_prec(libis_rget_prec(P)))


/** @name icmulti型の値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Round the lower and upper corners of the complex rectangle outward.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icset_c(y0, y1, x0, x1);
 @endcode
 @see libis_irset_r()
 @else
 @brief 複素長方形区間の下端と上端を外向きに丸めて設定する。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icset_c(y0, y1, x0, x1);
 @endcode
 @see libis_irset_r()
 @endif
 */
void libis_icset_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  libis_irset_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  libis_irset_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}

/**
 @if en
 @brief Set the real interval and set both imaginary endpoints to zero.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icset_d(y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @else
 @brief 実区間を代入し、虚部の両端を零に設定する。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icset_d(y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @endif
 */
void libis_icset_d(cmulti *y0, cmulti *y1, double x0, double x1)
{
  libis_irset_d(C_R(y0),C_R(y1),x0,x1);
  libis_irset_d(C_I(y0),C_I(y1),0, 0);
}

/**
 @if en
 @brief Round the lower and upper corners of the complex rectangle outward.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icset_z(y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @else
 @brief 複素長方形区間の下端と上端を外向きに丸めて設定する。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icset_z(y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @endif
 */
void libis_icset_z(cmulti *y0, cmulti *y1, dcomplex x0, dcomplex x1)
{
  libis_irset_d(C_R(y0),C_R(y1),Z_R(x0),Z_R(x1));
  libis_irset_d(C_I(y0),C_I(y1),Z_I(x0),Z_I(x1));
}

/**
 @if en
 @brief Set the real interval and set both imaginary endpoints to zero.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icset_r(y0, y1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_irset_d()
 @else
 @brief 実区間を代入し、虚部の両端を零に設定する。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icset_r(y0, y1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_irset_d()
 @endif
 */
void libis_icset_r(cmulti *y0, cmulti *y1, rmulti *x0, rmulti *x1)
{
  libis_irset_r  (C_R(y0),C_R(y1),x0,x1);
  libis_irset_d(C_I(y0),C_I(y1),0, 0);
}

/**
 @if en
 @brief Round the lower and upper corners of the complex rectangle outward.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0_r Real lower endpoint of x.
 @param[in] x0_i Imaginary lower endpoint of x.
 @param[in] x1_r Real upper endpoint of x.
 @param[in] x1_i Imaginary upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icset_dddd(y0, y1, x0_r, x0_i, x1_r, x1_i);
 @endcode
 @see libis_irset_d()
 @else
 @brief 複素長方形区間の下端と上端を外向きに丸めて設定する。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0_r x の実部の下端。
 @param[in] x0_i x の虚部の下端。
 @param[in] x1_r x の実部の上端。
 @param[in] x1_i x の虚部の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icset_dddd(y0, y1, x0_r, x0_i, x1_r, x1_i);
 @endcode
 @see libis_irset_d()
 @endif
 */
void libis_icset_dddd(cmulti *y0, cmulti *y1, double x0_r, double x0_i, double x1_r, double x1_i)
{
  libis_irset_d(C_R(y0),C_R(y1),x0_r,x1_r);
  libis_irset_d(C_I(y0),C_I(y1),x0_i,x1_i);
}

/**
 @if en
 @brief Set a rectangle with zero as the upper imaginary endpoint.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icset_zd(y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @else
 @brief 虚部の上端を零とする長方形区間を設定する。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icset_zd(y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @endif
 */
void libis_icset_zd(cmulti *y0, cmulti *y1, dcomplex x0, double x1)
{
  libis_irset_d(C_R(y0),C_R(y1),Z_R(x0),x1);
  libis_irset_d(C_I(y0),C_I(y1),Z_I(x0),0);
}

/**
 @if en
 @brief Set a rectangle with zero as the lower imaginary endpoint.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icset_dz(y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @else
 @brief 虚部の下端を零とする長方形区間を設定する。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icset_dz(y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @endif
 */
void libis_icset_dz(cmulti *y0, cmulti *y1, double x0, dcomplex x1)
{
  libis_irset_d(C_R(y0),C_R(y1),x0,Z_R(x1));
  libis_irset_d(C_I(y0),C_I(y1),0, Z_I(x1));
}

/**
 @if en
 @brief Parse decimal bounds with outward rounding, including a single point.
 @param[out] x0 Lower endpoint.
 @param[out] x1 Upper endpoint.
 @param[in] s NUL-terminated text.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_icset_s(x0, x1, s);
 @endcode
 @see libis_cset_nan(), libis_strings_split_complex_interval_parts(), libis_strings_size(), libis_strings_at(), mpfr_set_str()
 @else
 @brief 単一値も含め、十進表記を外向きに丸めて区間に変換。
 @param[out] x0 下端。
 @param[out] x1 上端。
 @param[in] s NUL 終端文字列。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_icset_s(x0, x1, s);
 @endcode
 @see libis_cset_nan(), libis_strings_split_complex_interval_parts(), libis_strings_size(), libis_strings_at(), mpfr_set_str()
 @endif
 */
void libis_icset_s(cmulti *x0, cmulti *x1, char *s)
{
  int ret,upper;
  strings *a=NULL;
  NULL_EXC3(x0,x1,s);
  libis_cset_nan(x0); libis_cset_nan(x1);
  a=libis_strings_split_complex_interval_parts(s);
  if(libis_strings_size(a)!=4){ libis_strings_del(a); ERROR_AT; return; }
  if(libis_strings_at(a,0)!=NULL){ ret=mpfr_set_str(C_R(x0),libis_strings_at(a,0),10,MPFR_RNDD); if(ret){ libis_rset_nan(C_R(x0)); } }
  if(libis_strings_at(a,1)!=NULL){ ret=mpfr_set_str(C_I(x0),libis_strings_at(a,1),10,MPFR_RNDD); if(ret){ libis_rset_nan(C_I(x0)); } }
  upper=libis_strings_at(a,2)==NULL ? 0 : 2;
  if(libis_strings_at(a,upper)!=NULL && mpfr_set_str(C_R(x1),libis_strings_at(a,upper),10,MPFR_RNDU)){ libis_rset_nan(C_R(x1)); }
  if(libis_strings_at(a,upper+1)!=NULL && mpfr_set_str(C_I(x1),libis_strings_at(a,upper+1),10,MPFR_RNDU)){ libis_rset_nan(C_I(x1)); }
  libis_strings_del(a);
}

/**
 @if en
 @brief Round the lower and upper corners of the complex rectangle outward.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0_r Real lower endpoint of x.
 @param[in] x0_i Imaginary lower endpoint of x.
 @param[in] x1_r Real upper endpoint of x.
 @param[in] x1_i Imaginary upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icset_rrrr(y0, y1, x0_r, x0_i, x1_r, x1_i);
 @endcode
 @see libis_irset_r()
 @else
 @brief 複素長方形区間の下端と上端を外向きに丸めて設定する。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0_r x の実部の下端。
 @param[in] x0_i x の虚部の下端。
 @param[in] x1_r x の実部の上端。
 @param[in] x1_i x の虚部の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icset_rrrr(y0, y1, x0_r, x0_i, x1_r, x1_i);
 @endcode
 @see libis_irset_r()
 @endif
 */
void libis_icset_rrrr(cmulti *y0, cmulti *y1, rmulti *x0_r, rmulti *x0_i, rmulti *x1_r, rmulti *x1_i)
{
  libis_irset_r(C_R(y0),C_R(y1),x0_r,x1_r);
  libis_irset_r(C_I(y0),C_I(y1),x0_i,x1_i);
}

/**
 @if en
 @brief Set a rectangle with zero as the lower imaginary endpoint.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icset_rc(y0, y1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_irset_dr()
 @else
 @brief 虚部の下端を零とする長方形区間を設定する。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icset_rc(y0, y1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_irset_dr()
 @endif
 */
void libis_icset_rc(cmulti *y0, cmulti *y1, rmulti *x0, cmulti *x1)
{
  libis_irset_r  (C_R(y0),C_R(y1),x0,C_R(x1));
  libis_irset_dr(C_I(y0),C_I(y1),.0,C_I(x1));
}

/**
 @if en
 @brief Set a rectangle with zero as the upper imaginary endpoint.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icset_cr(y0, y1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_irset_rd()
 @else
 @brief 虚部の上端を零とする長方形区間を設定する。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icset_cr(y0, y1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_irset_rd()
 @endif
 */
void libis_icset_cr(cmulti *y0, cmulti *y1, cmulti *x0, rmulti *x1)
{
  libis_irset_r  (C_R(y0),C_R(y1),C_R(x0),x1);
  libis_irset_rd(C_I(y0),C_I(y1),C_I(x0),.0);
}

/** @} */

//////////////////////////////////////////////////////////////

/** @name icmulti型の型変換に関する関数 */
/** @{ */

/** @} */

//////////////////////////////////////////////////////////////

/** @name icmulti型の１入力の数学演算子 */
/** @{ */

/**
 @if en
 @brief Maximum component precision in bits.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Maximum component precision in bits (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_icget_prec(x0, x1);
 @endcode
 @see libis_cget_prec()
 @else
 @brief 成分精度の最大値（ビット）。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 成分精度の最大値（ビット）（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_icget_prec(x0, x1);
 @endcode
 @see libis_cget_prec()
 @endif
 */
int libis_icget_prec(cmulti *x0, cmulti *x1)
{
  int p0,p1;
  p0=libis_cget_prec(x0);
  p1=libis_cget_prec(x1);
  return MAX2(p0,p1);
}

/**
 @if en
 @brief Sign of the real part of the midpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Sign of the real part of the midpoint (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_icget_mid_real_sgn(x0, x1);
 @endcode
 @see libis_callocate_prec(), libis_cget_prec(), libis_icmid_c(), libis_rget_sgn()
 @else
 @brief 中点の実部の符号。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 中点の実部の符号（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_icget_mid_real_sgn(x0, x1);
 @endcode
 @see libis_callocate_prec(), libis_cget_prec(), libis_icmid_c(), libis_rget_sgn()
 @endif
 */
int libis_icget_mid_real_sgn(cmulti *x0, cmulti *x1)
{
  int value;
  cmulti *mid=NULL;
  mid=libis_callocate_prec(MAX2(libis_cget_prec(x0),libis_cget_prec(x1)));
  libis_icmid_c(mid,x0,x1);
  value=libis_rget_sgn(C_R(mid));
  CF(mid);
  return value;
}

/**
 @if en
 @brief Exponent of the midpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Largest binary exponent among nonzero midpoint components. A zero or nonfinite midpoint gives zero.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_icget_mid_exp(x0, x1);
 @endcode
 @see libis_callocate_prec(), libis_cget_prec(), libis_icmid_c(), libis_cget_exp()
 @else
 @brief 中点の指数。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 中点の非零成分の二進指数の最大値。中点が零または非有限なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_icget_mid_exp(x0, x1);
 @endcode
 @see libis_callocate_prec(), libis_cget_prec(), libis_icmid_c(), libis_cget_exp()
 @endif
 */
int libis_icget_mid_exp(cmulti *x0, cmulti *x1)
{
  int value;
  cmulti *mid=NULL;
  mid=libis_callocate_prec(MAX2(libis_cget_prec(x0),libis_cget_prec(x1)));
  libis_icmid_c(mid,x0,x1);
  value=libis_cget_exp(mid);
  CF(mid);
  return value;
}

/**
 @if en
 @brief Complex conjugate.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icconj_c(y0, y1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_irneg_r()
 @else
 @brief 複素共役。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icconj_c(y0, y1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_irneg_r()
 @endif
 */
void libis_icconj_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  libis_irset_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  libis_irneg_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}

/**
 @if en
 @brief Round toward negative infinity.
 @param[out] y0 Lower endpoint of the result.
 @param[out] y1 Upper endpoint of the result.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @note Apply the real interval operation separately to the real and imaginary parts.
 @code{.c}
 libis_icintfloor_c(y0, y1, x0, x1);
 @endcode
 @see libis_irintfloor_r()
 @else
 @brief 負の無限大方向への整数化。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @note 実部と虚部の各区間に個別に適用する。
 @code{.c}
 libis_icintfloor_c(y0, y1, x0, x1);
 @endcode
 @see libis_irintfloor_r()
 @endif
 */
void libis_icintfloor_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  libis_irintfloor_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  libis_irintfloor_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}
/**
 @if en
 @brief Round toward positive infinity.
 @param[out] y0 Lower endpoint of the result.
 @param[out] y1 Upper endpoint of the result.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @note Apply the real interval operation separately to the real and imaginary parts.
 @code{.c}
 libis_icintceil_c(y0, y1, x0, x1);
 @endcode
 @see libis_irintceil_r()
 @else
 @brief 正の無限大方向への整数化。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @note 実部と虚部の各区間に個別に適用する。
 @code{.c}
 libis_icintceil_c(y0, y1, x0, x1);
 @endcode
 @see libis_irintceil_r()
 @endif
 */
void libis_icintceil_c (cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  libis_irintceil_r (C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  libis_irintceil_r (C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}
/**
 @if en
 @brief Round to the nearest integer, breaking ties away from zero.
 @param[out] y0 Lower endpoint of the result.
 @param[out] y1 Upper endpoint of the result.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @note Apply the real interval operation separately to the real and imaginary parts.
 @code{.c}
 libis_icintround_c(y0, y1, x0, x1);
 @endcode
 @see libis_irintround_r()
 @else
 @brief 最も近い整数に丸める。ちょうど中間ならゼロから遠い方を選ぶ。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @note 実部と虚部の各区間に個別に適用する。
 @code{.c}
 libis_icintround_c(y0, y1, x0, x1);
 @endcode
 @see libis_irintround_r()
 @endif
 */
void libis_icintround_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  libis_irintround_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  libis_irintround_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}
/**
 @if en
 @brief Truncate toward zero.
 @param[out] y0 Lower endpoint of the result.
 @param[out] y1 Upper endpoint of the result.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @note Apply the real interval operation separately to the real and imaginary parts.
 @code{.c}
 libis_icinttrunc_c(y0, y1, x0, x1);
 @endcode
 @see libis_irinttrunc_r()
 @else
 @brief ゼロ方向への整数化。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @note 実部と虚部の各区間に個別に適用する。
 @code{.c}
 libis_icinttrunc_c(y0, y1, x0, x1);
 @endcode
 @see libis_irinttrunc_r()
 @endif
 */
void libis_icinttrunc_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  libis_irinttrunc_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  libis_irinttrunc_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}
/**
 @if en
 @brief Decimal digit adjustment.
 @param[out] y0 Lower endpoint of the result.
 @param[out] y1 Upper endpoint of the result.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] digits Significant digit count. Nonpositive counts give signed zeros for finite endpoints. A component with a nonfinite endpoint is copied instead.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @note Apply the real interval operation separately to the real and imaginary parts.
 @code{.c}
 libis_ictrunc10_c(y0, y1, x0, x1, digits);
 @endcode
 @see libis_irtrunc10_r()
 @else
 @brief 十進桁数の調整。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] digits 有効桁数。両端が有限なら 0 以下の指定で符号付きの零を返す。非有限の端点を含む成分はそのまま複写する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @note 実部と虚部の各区間に個別に適用する。
 @code{.c}
 libis_ictrunc10_c(y0, y1, x0, x1, digits);
 @endcode
 @see libis_irtrunc10_r()
 @endif
 */
void libis_ictrunc10_c (cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1, int digits)
{
  libis_irtrunc10_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1),digits);
  libis_irtrunc10_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1),digits);
}
/**
 @if en
 @brief Binary digit adjustment.
 @param[out] y0 Lower endpoint of the result.
 @param[out] y1 Upper endpoint of the result.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] digits Significant digit count. Nonpositive counts give signed zeros for finite endpoints. A component with a nonfinite endpoint is copied instead.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @note Apply the real interval operation separately to the real and imaginary parts.
 @code{.c}
 libis_ictrunc2_c(y0, y1, x0, x1, digits);
 @endcode
 @see libis_irtrunc2_r()
 @else
 @brief 二進桁数の調整。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] digits 有効桁数。両端が有限なら 0 以下の指定で符号付きの零を返す。非有限の端点を含む成分はそのまま複写する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @note 実部と虚部の各区間に個別に適用する。
 @code{.c}
 libis_ictrunc2_c(y0, y1, x0, x1, digits);
 @endcode
 @see libis_irtrunc2_r()
 @endif
 */
void libis_ictrunc2_c  (cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1, int digits)
{
  libis_irtrunc2_r (C_R(y0),C_R(y1),C_R(x0),C_R(x1),digits);
  libis_irtrunc2_r (C_I(y0),C_I(y1),C_I(x0),C_I(x1),digits);
}

/**
 @if en
 @brief Negate `-x`.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icneg_c(y0, y1, x0, x1);
 @endcode
 @see libis_irneg_r()
 @else
 @brief 符号反転 `-x`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icneg_c(y0, y1, x0, x1);
 @endcode
 @see libis_irneg_r()
 @endif
 */
void libis_icneg_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  libis_irneg_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  libis_irneg_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}

/**
 @if en
 @brief Symmetric bounds around zero.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icpm(y0, y1, x);
 @endcode
 @see libis_irpm()
 @else
 @brief ゼロを中心とする対称区間。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icpm(y0, y1, x);
 @endcode
 @see libis_irpm()
 @endif
 */
void libis_icpm(cmulti *y0, cmulti *y1, cmulti *x)
{
  libis_irpm(C_R(y0),C_R(y1),C_R(x));
  libis_irpm(C_I(y0),C_I(y1),C_I(x));
}

/**
 @if en
 @brief Interval midpoint `(x0+x1)/2`.
 @param[out] mid Midpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icmid_c(mid, x0, x1);
 @endcode
 @see libis_irmid_r()
 @else
 @brief 区間の中点 `(x0+x1)/2`。
 @param[out] mid 中点。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icmid_c(mid, x0, x1);
 @endcode
 @see libis_irmid_r()
 @endif
 */
void libis_icmid_c(cmulti *mid, cmulti *x0, cmulti *x1)
{
  libis_irmid_r(C_R(mid),C_R(x0),C_R(x1));
  libis_irmid_r(C_I(mid),C_I(x0),C_I(x1));
}

/**
 @if en
 @brief Enclose each component radius `(x1-x0)/2` from above.
 @param[out] rad Radius.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icrad_c(rad, x0, x1);
 @endcode
 @see libis_irrad_r()
 @else
 @brief 実部と虚部の各半径 `(x1-x0)/2` を上向きに丸める。
 @param[out] rad 半径。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icrad_c(rad, x0, x1);
 @endcode
 @see libis_irrad_r()
 @endif
 */
void libis_icrad_c(cmulti *rad, cmulti *x0, cmulti *x1)
{
  libis_irrad_r(C_R(rad),C_R(x0),C_R(x1));
  libis_irrad_r(C_I(rad),C_I(x0),C_I(x1));
}

/**
 @if en
 @brief Compute the midpoint and a covering radius separately for each component.
 @param[out] mid Midpoint.
 @param[out] rad Radius.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icmr(mid, rad, x0, x1);
 @endcode
 @see libis_irmr()
 @else
 @brief 実部と虚部ごとに中点と両端を覆う半径を求める。
 @param[out] mid 中点。
 @param[out] rad 半径。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icmr(mid, rad, x0, x1);
 @endcode
 @see libis_irmr()
 @endif
 */
void libis_icmr(cmulti *mid, cmulti *rad, cmulti *x0, cmulti *x1)
{
  libis_irmr(C_R(mid),C_R(rad),C_R(x0),C_R(x1));
  libis_irmr(C_I(mid),C_I(rad),C_I(x0),C_I(x1));
}

/**
 @if en
 @brief Interval magnitude.
 @param[out] mag Result storage.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_irmag_c(mag, x0, x1);
 @endcode
 @see libis_rallocate_prec(), libis_cget_prec(), libis_irabs_c()
 @else
 @brief 区間の絶対値の上限。
 @param[out] mag 結果の格納先。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_irmag_c(mag, x0, x1);
 @endcode
 @see libis_rallocate_prec(), libis_cget_prec(), libis_irabs_c()
 @endif
 */
void libis_irmag_c(rmulti *mag, cmulti *x0, cmulti *x1)
{
  rmulti *mig=NULL;
  mig=libis_rallocate_prec(libis_cget_prec(x0));
  libis_irabs_c(mig,mag,x0,x1);
  RF(mig);
}

/**
 @if en
 @brief Interval mignitude.
 @param[out] mig Result storage.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_irmig_c(mig, x0, x1);
 @endcode
 @see libis_rallocate_prec(), libis_cget_prec(), libis_irabs_c()
 @else
 @brief 区間の絶対値の下限。
 @param[out] mig 結果の格納先。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_irmig_c(mig, x0, x1);
 @endcode
 @see libis_rallocate_prec(), libis_cget_prec(), libis_irabs_c()
 @endif
 */
void libis_irmig_c(rmulti *mig, cmulti *x0, cmulti *x1)
{
  rmulti *mag=NULL;
  mag=libis_rallocate_prec(libis_cget_prec(x1));
  libis_irabs_c(mig,mag,x0,x1);
  RF(mag);
}

/**
 @if en
 @brief Compute `conj(x)/|x|²`. If the computed denominator contains zero, all components are NaN.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icinv_c(z0, z1, x0, x1);
 @endcode
 @see libis_cget_prec(), libis_irabs2_c(), libis_icconj_c(), libis_icdiv_cr(), libis_icset_c()
 @else
 @brief 逆数 `conj(x)/|x|²` を計算する。計算した分母が零を含むと全成分を NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icinv_c(z0, z1, x0, x1);
 @endcode
 @see libis_cget_prec(), libis_irabs2_c(), libis_icconj_c(), libis_icdiv_cr(), libis_icset_c()
 @endif
 */
void libis_icinv_c(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1)
{
  int prec;
  rmulti *den0=NULL,*den1=NULL;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  RA(den0,prec); RA(den1,prec); CA(a0,prec); CA(a1,prec);
  libis_irabs2_c(den0,den1,x0,x1);         // den=|x|^2
  libis_icconj_c(a0,a1,x0,x1);             // z=conj(x)
  libis_icdiv_cr(a0,a1,a0,a1,den0,den1); // z/=den
  libis_icset_c(z0,z1,a0,a1);
  RF(den0); RF(den1); CF(a0); CF(a1);
}

/**
 @if en
 @brief Squared magnitude `|x|²`.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_irabs2_c(y0, y1, x0, x1);
 @endcode
 @see libis_irpow_ri(), libis_iradd_rr()
 @else
 @brief 絶対値の二乗 `|x|²`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_irabs2_c(y0, y1, x0, x1);
 @endcode
 @see libis_irpow_ri(), libis_iradd_rr()
 @endif
 */
void libis_irabs2_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1)
{
  int prec=MAX2(libis_rget_prec(y0),libis_rget_prec(y1));
  rmulti *a0=NULL,*a1=NULL;
  RA(a0,prec); RA(a1,prec);
  /* Squaring a component crossing zero has minimum zero. */
  libis_irpow_ri(a0,a1,C_I(x0),C_I(x1),2);
  libis_irpow_ri(y0,y1,C_R(x0),C_R(x1),2);
  libis_iradd_rr(y0,y1,y0,y1,a0,a1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Accumulate the squared magnitude `y + |x|²`.
 @param[in,out] y0 Value to update.
 @param[in,out] y1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_iradd_abs2_c(y0, y1, x0, x1);
 @endcode
 @see libis_rget_prec(), libis_irabs2_c(), libis_iradd_rr()
 @else
 @brief 絶対値の二乗の加算 `y + |x|²`。
 @param[in,out] y0 更新対象。
 @param[in,out] y1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_iradd_abs2_c(y0, y1, x0, x1);
 @endcode
 @see libis_rget_prec(), libis_irabs2_c(), libis_iradd_rr()
 @endif
 */
void libis_iradd_abs2_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1)
{
  int prec;
  rmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_rget_prec(y0),libis_rget_prec(y1));
  RA(a0,prec); RA(a1,prec);
  libis_irabs2_c(a0,a1,x0,x1);       // a=abs(x)^2
  libis_iradd_rr(y0,y1,y0,y1,a0,a1); // y=y+a
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Absolute value `|x|`.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_irabs_c(y0, y1, x0, x1);
 @endcode
 @see libis_cis_nan(), libis_gt_rr(), libis_rset_nan(), libis_cget_prec(), libis_irabs_r()
 @else
 @brief 絶対値 `|x|`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_irabs_c(y0, y1, x0, x1);
 @endcode
 @see libis_cis_nan(), libis_gt_rr(), libis_rset_nan(), libis_cget_prec(), libis_irabs_r()
 @endif
 */
void libis_irabs_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  if(libis_cis_nan(x0) || libis_cis_nan(x1) || libis_gt_rr(C_R(x0),C_R(x1)) || libis_gt_rr(C_I(x0),C_I(x1))){ libis_rset_nan(y0); libis_rset_nan(y1); return; }
  prec=MAX2(libis_cget_prec(x0),libis_cget_prec(x1));
  CA(a0,prec); CA(a1,prec);
  libis_irabs_r(C_R(a0),C_R(a1),C_R(x0),C_R(x1));
  libis_irabs_r(C_I(a0),C_I(a1),C_I(x0),C_I(x1));
  libis_irabs2_c(y0,y1,a0,a1);
  libis_irsqrt_r(y0,y1,y0,y1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Absolute value `|x|`.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] n_cws Number of complex scratch values.
 @param[in,out] cws Initialized scratch space, n_cws >= 2.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_irabs_c_ws(y0, y1, x0, x1, n_cws, cws);
 @endcode
 @see libis_cis_nan(), libis_rset_nan(), libis_irabs_r(), libis_irabs2_c(), libis_irsqrt_r()
 @else
 @brief 絶対値 `|x|`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] n_cws 複素作業領域の要素数。
 @param[in,out] cws 初期化済み作業領域。n_cws >= 2。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_irabs_c_ws(y0, y1, x0, x1, n_cws, cws);
 @endcode
 @see libis_cis_nan(), libis_rset_nan(), libis_irabs_r(), libis_irabs2_c(), libis_irsqrt_r()
 @endif
 */
void libis_irabs_c_ws(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1, int n_cws, cmulti **cws)
{
  if(n_cws<2){ ERROR_EXIT("Error `n_cws=%d<2' in libis_irabs_c_ws().\n",n_cws); }
  if(libis_cis_nan(x0) || libis_cis_nan(x1)){ libis_rset_nan(y0); libis_rset_nan(y1); return; }
  libis_irabs_r(C_R(cws[0]),C_R(cws[1]),C_R(x0),C_R(x1));
  libis_irabs_r(C_I(cws[0]),C_I(cws[1]),C_I(x0),C_I(x1));
  libis_irabs2_c(y0,y1,cws[0],cws[1]);
  libis_irsqrt_r(y0,y1,y0,y1);
}


/** @} */

//////////////////////////////////////////////////////////////

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate the predicate `(libis_cis_nan(x0)||libis_cis_nan(x1))`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_icis_nan(x0, x1);
 @endcode
 @see libis_cis_nan()
 @else
 @brief 条件判定 `(libis_cis_nan(x0)||libis_cis_nan(x1))`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_icis_nan(x0, x1);
 @endcode
 @see libis_cis_nan()
 @endif
 */
int libis_icis_nan(cmulti *x0, cmulti *x1)
{
    return (libis_cis_nan(x0) || libis_cis_nan(x1));
}

/**
 @if en
 @brief Evaluate the predicate `(libis_cis_inf(x0)||libis_cis_inf(x1))`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_icis_inf(x0, x1);
 @endcode
 @see libis_cis_inf()
 @else
 @brief 条件判定 `(libis_cis_inf(x0)||libis_cis_inf(x1))`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_icis_inf(x0, x1);
 @endcode
 @see libis_cis_inf()
 @endif
 */
int libis_icis_inf(cmulti *x0, cmulti *x1)
{
    return (libis_cis_inf(x0) || libis_cis_inf(x1));
}

/**
 @if en
 @brief Evaluate the predicate `(libis_cis_number(x0)&&libis_cis_number(x1))`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_icis_number(x0, x1);
 @endcode
 @see libis_cis_number()
 @else
 @brief 条件判定 `(libis_cis_number(x0)&&libis_cis_number(x1))`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_icis_number(x0, x1);
 @endcode
 @see libis_cis_number()
 @endif
 */
int libis_icis_number(cmulti *x0, cmulti *x1)
{
    return (libis_cis_number(x0) && libis_cis_number(x1));
}

/**
 @if en
 @brief Evaluate the predicate `libis_icis_number(x0,x1)`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_icis_finite(x0, x1);
 @endcode
 @see icmulti.c
 @else
 @brief 条件判定 `libis_icis_number(x0,x1)`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_icis_finite(x0, x1);
 @endcode
 @see icmulti.c
 @endif
 */
int libis_icis_finite(cmulti *x0, cmulti *x1)
{
  return libis_icis_number(x0,x1);
}

/////////////////////////////////////////////////////////////


/** @name icmulti型の２入力の数学演算子 */
/** @{ */

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icadd_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rr()
 @else
 @brief 和 `x + y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icadd_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rr()
 @endif
 */
void libis_icadd_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  libis_iradd_rr(C_R(z0),C_R(z1),C_R(x0),C_R(x1),C_R(y0),C_R(y1)); // z.r=x.r+y.r
  libis_iradd_rr(C_I(z0),C_I(z1),C_I(x0),C_I(x1),C_I(y0),C_I(y1)); // z.i=x.i+y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icadd_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rr(), libis_irset_r()
 @else
 @brief 和 `x + y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icadd_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rr(), libis_irset_r()
 @endif
 */
void libis_icadd_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1)
{
  libis_iradd_rr(C_R(z0),C_R(z1),C_R(x0),C_R(x1),y0,y1); // z.r=x.r+y.r
  libis_irset_r(C_I(z0),C_I(z1),C_I(x0),C_I(x1));       // z.i=x.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icadd_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rr(), libis_irset_r()
 @else
 @brief 和 `x + y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icadd_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rr(), libis_irset_r()
 @endif
 */
void libis_icadd_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1)
{
  libis_iradd_rr(C_R(z0),C_R(z1),x0,x1,C_R(y0),C_R(y1)); // z.r=x.r+y.r
  libis_irset_r(C_I(z0),C_I(z1),      C_I(y0),C_I(y1)); // z.i=    y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icadd_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rd()
 @else
 @brief 和 `x + y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icadd_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rd()
 @endif
 */
void libis_icadd_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1)
{
  libis_iradd_rd(C_R(z0),C_R(z1),C_R(x0),C_R(x1),Z_R(y0),Z_R(y1)); // z.r=x.r+y.r
  libis_iradd_rd(C_I(z0),C_I(z1),C_I(x0),C_I(x1),Z_I(y0),Z_I(y1)); // z.i=x.i+y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icadd_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_dr()
 @else
 @brief 和 `x + y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icadd_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_dr()
 @endif
 */
void libis_icadd_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1)
{
  libis_iradd_dr(C_R(z0),C_R(z1),Z_R(x0),Z_R(x1),C_R(y0),C_R(y1)); // z.r=x.r+y.r
  libis_iradd_dr(C_I(z0),C_I(z1),Z_I(x0),Z_I(x1),C_I(y0),C_I(y1)); // z.i=x.i+y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icadd_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rd(), libis_irset_r()
 @else
 @brief 和 `x + y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icadd_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rd(), libis_irset_r()
 @endif
 */
void libis_icadd_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1)
{
  libis_iradd_rd(C_R(z0),C_R(z1),C_R(x0),C_R(x1),y0,y1); // z.r=x.r+y.r
  libis_irset_r(C_I(z0),C_I(z1),C_I(x0),C_I(x1));       // z.i=x.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icadd_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_dr(), libis_irset_r()
 @else
 @brief 和 `x + y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icadd_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_dr(), libis_irset_r()
 @endif
 */
void libis_icadd_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1)
{
  libis_iradd_dr(C_R(z0),C_R(z1),x0,x1,C_R(y0),C_R(y1)); // z.r=x.r+y.r
  libis_irset_r(C_I(z0),C_I(z1),      C_I(y0),C_I(y1)); // z.i=    y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icadd_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rd(), libis_irset_d()
 @else
 @brief 和 `x + y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icadd_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rd(), libis_irset_d()
 @endif
 */
void libis_icadd_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1)
{
  libis_iradd_rd(C_R(z0),C_R(z1),x0,x1,Z_R(y0),Z_R(y1)); // z.r=x+y.r
  libis_irset_d(C_I(z0),C_I(z1),      Z_I(y0),Z_I(y1)); // z.i=  y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icadd_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_dr(), libis_irset_d()
 @else
 @brief 和 `x + y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icadd_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_dr(), libis_irset_d()
 @endif
 */
void libis_icadd_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1)
{
  libis_iradd_dr(C_R(z0),C_R(z1),Z_R(x0),Z_R(x1),y0,y1); // z.r=x.r+y
  libis_irset_d(C_I(z0),C_I(z1),Z_I(x0),Z_I(x1));       // z.i=x.i
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 2.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_icsub_cc_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see libis_irsub_rr_ws()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 2。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_icsub_cc_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see libis_irsub_rr_ws()
 @endif
 */
void libis_icsub_cc_ws(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1, int n_rws, rmulti **rws)
{
  if(n_rws<2){ ERROR_EXIT("Error `n_rws=%d<2' in libis_icsub_cc_ws().\n",n_rws); }
  libis_irsub_rr_ws(C_R(z0),C_R(z1),C_R(x0),C_R(x1),C_R(y0),C_R(y1),n_rws,rws); // z.r=x.r-y.r
  libis_irsub_rr_ws(C_I(z0),C_I(z1),C_I(x0),C_I(x1),C_I(y0),C_I(y1),n_rws,rws); // z.i=x.i-y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icsub_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icsub_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr()
 @endif
 */
void libis_icsub_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  libis_irsub_rr(C_R(z0),C_R(z1),C_R(x0),C_R(x1),C_R(y0),C_R(y1)); // z.r=x.r-y.r
  libis_irsub_rr(C_I(z0),C_I(z1),C_I(x0),C_I(x1),C_I(y0),C_I(y1)); // z.i=x.i-y.i
}


/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icsub_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr(), libis_irset_r()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icsub_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr(), libis_irset_r()
 @endif
 */
void libis_icsub_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1)
{
  libis_irsub_rr(C_R(z0),C_R(z1),C_R(x0),C_R(x1),y0,y1); // z.r=x.r-y.r
  libis_irset_r(C_I(z0),C_I(z1),C_I(x0),C_I(x1));       // z.i=x.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icsub_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr(), libis_irneg_r()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icsub_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr(), libis_irneg_r()
 @endif
 */
void libis_icsub_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1)
{
  libis_irsub_rr(C_R(z0),C_R(z1),x0,x1,C_R(y0),C_R(y1)); // z.r=x.r-y.r
  libis_irneg_r  (C_I(z0),C_I(z1),      C_I(y0),C_I(y1)); // z.i=   -y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icsub_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rd()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icsub_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rd()
 @endif
 */
void libis_icsub_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1)
{
  libis_irsub_rd(C_R(z0),C_R(z1),C_R(x0),C_R(x1),Z_R(y0),Z_R(y1)); // z.r=x.r-y.r
  libis_irsub_rd(C_I(z0),C_I(z1),C_I(x0),C_I(x1),Z_I(y0),Z_I(y1)); // z.i=x.i-y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icsub_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_dr()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icsub_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_dr()
 @endif
 */
void libis_icsub_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1)
{
  libis_irsub_dr(C_R(z0),C_R(z1),Z_R(x0),Z_R(x1),C_R(y0),C_R(y1)); // z.r=x.r-y.r
  libis_irsub_dr(C_I(z0),C_I(z1),Z_I(x0),Z_I(x1),C_I(y0),C_I(y1)); // z.i=x.i-y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icsub_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rd(), libis_irset_r()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icsub_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rd(), libis_irset_r()
 @endif
 */
void libis_icsub_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1)
{
  libis_irsub_rd(C_R(z0),C_R(z1),C_R(x0),C_R(x1),y0,y1); // z.r=x.r-y
  libis_irset_r(C_I(z0),C_I(z1),C_I(x0),C_I(x1));       // z.i=x.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icsub_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_dr(), libis_irneg_r()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icsub_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_dr(), libis_irneg_r()
 @endif
 */
void libis_icsub_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1)
{
  libis_irsub_dr(C_R(z0),C_R(z1),x0,x1,C_R(y0),C_R(y1)); // z.r=x.r-y.r
  libis_irneg_r  (C_I(z0),C_I(z1),      C_I(y0),C_I(y1)); // z.i=   -y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icsub_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rd(), libis_irset_d()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icsub_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rd(), libis_irset_d()
 @endif
 */
void libis_icsub_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1)
{
  libis_irsub_rd(C_R(z0),C_R(z1),x0,x1, Z_R(y0), Z_R(y1)); // z.r=x-y.r
  libis_irset_d(C_I(z0),C_I(z1),      -Z_I(y1),-Z_I(y0)); // z.i= -y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icsub_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_dr(), libis_irset_d()
 @else
 @brief 差 `x - y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icsub_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_dr(), libis_irset_d()
 @endif
 */
void libis_icsub_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1)
{
  libis_irsub_dr(C_R(z0),C_R(z1),Z_R(x0),Z_R(x1),y0,y1); // z.r=x.r-y
  libis_irset_d(C_I(z0),C_I(z1),Z_I(x0),Z_I(x1));       // z.i=x.i
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 8.
 @param[in] n_cws Number of complex scratch values.
 @param[in,out] cws Initialized scratch space, n_cws >= 2.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_icmul_cc_ws(z0, z1, x0, x1, y0, y1, n_rws, rws, n_cws, cws);
 @endcode
 @see libis_irmul_rr_ws(), libis_irsub_mul_rr_ws(), libis_iradd_mul_rr_ws(), libis_icset_c()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 8。
 @param[in] n_cws 複素作業領域の要素数。
 @param[in,out] cws 初期化済み作業領域。n_cws >= 2。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_icmul_cc_ws(z0, z1, x0, x1, y0, y1, n_rws, rws, n_cws, cws);
 @endcode
 @see libis_irmul_rr_ws(), libis_irsub_mul_rr_ws(), libis_iradd_mul_rr_ws(), libis_icset_c()
 @endif
 */
void libis_icmul_cc_ws(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1, int n_rws, rmulti **rws, int n_cws, cmulti **cws)
{
  if(n_rws<8){ ERROR_EXIT("Error `n_rws=%d<8' in libis_icmul_cc_ws().\n",n_rws); }
  if(n_cws<2){ ERROR_EXIT("Error `n_cws=%d<2' in libis_icmul_cc_ws().\n",n_cws); }
  libis_irmul_rr_ws  (C_R(cws[0]),C_R(cws[1]),C_R(x0),C_R(x1),C_R(y0),C_R(y1),n_rws-2,rws+2); // z.r =x.r*y.r
  libis_irsub_mul_rr_ws(C_R(cws[0]),C_R(cws[1]),C_I(x0),C_I(x1),C_I(y0),C_I(y1),n_rws-2,rws+2); // z.r-=x.i*y.i
  libis_irmul_rr_ws  (C_I(cws[0]),C_I(cws[1]),C_I(x0),C_I(x1),C_R(y0),C_R(y1),n_rws-2,rws+2); // z.i =x.i*y.r
  libis_iradd_mul_rr_ws(C_I(cws[0]),C_I(cws[1]),C_R(x0),C_R(x1),C_I(y0),C_I(y1),n_rws-2,rws+2); // z.i+=x.r*y.i
  libis_icset_c(z0,z1,cws[0],cws[1]);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icmul_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irmul_rr(), libis_irsub_mul_rr(), libis_iradd_mul_rr(), libis_icset_c()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icmul_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irmul_rr(), libis_irsub_mul_rr(), libis_iradd_mul_rr(), libis_icset_c()
 @endif
 */
void libis_icmul_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_irmul_rr  (C_R(a0),C_R(a1),C_R(x0),C_R(x1),C_R(y0),C_R(y1)); // z.r =x.r*y.r
  libis_irsub_mul_rr(C_R(a0),C_R(a1),C_I(x0),C_I(x1),C_I(y0),C_I(y1)); // z.r-=x.i*y.i
  libis_irmul_rr  (C_I(a0),C_I(a1),C_I(x0),C_I(x1),C_R(y0),C_R(y1)); // z.i =x.i*y.r
  libis_iradd_mul_rr(C_I(a0),C_I(a1),C_R(x0),C_R(x1),C_I(y0),C_I(y1)); // z.i+=x.r*y.i
  libis_icset_c(z0,z1,a0,a1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icmul_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irmul_rr(), libis_icset_c()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icmul_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irmul_rr(), libis_icset_c()
 @endif
 */
void libis_icmul_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_irmul_rr(C_R(a0),C_R(a1),C_R(x0),C_R(x1),y0,y1); // z.r =x.r*y.r
  libis_irmul_rr(C_I(a0),C_I(a1),C_I(x0),C_I(x1),y0,y1); // z.i =x.i*y.r
  libis_icset_c(z0,z1,a0,a1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icmul_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irmul_rr(), libis_icset_c()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icmul_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irmul_rr(), libis_icset_c()
 @endif
 */
void libis_icmul_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_irmul_rr(C_R(a0),C_R(a1),x0,x1,C_R(y0),C_R(y1)); // z.r =x.r*y.r
  libis_irmul_rr(C_I(a0),C_I(a1),x0,x1,C_I(y0),C_I(y1)); // z.i =x.r*y.i
  libis_icset_c(z0,z1,a0,a1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icmul_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icmul_cc()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icmul_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icmul_cc()
 @endif
 */
void libis_icmul_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icset_z(a0,a1,y0,y1);
  libis_icmul_cc(z0,z1,x0,x1,a0,a1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icmul_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icmul_cc()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icmul_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icmul_cc()
 @endif
 */
void libis_icmul_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icset_z(a0,a1,x0,x1);
  libis_icmul_cc(z0,z1,a0,a1,y0,y1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icmul_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irset_d(), libis_icmul_cr()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icmul_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irset_d(), libis_icmul_cr()
 @endif
 */
void libis_icmul_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1)
{
  int prec;
  rmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  RA(a0,prec); RA(a1,prec);
  libis_irset_d(a0,a1,y0,y1);
  libis_icmul_cr(z0,z1,x0,x1,a0,a1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icmul_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irset_d(), libis_icmul_rc()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icmul_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irset_d(), libis_icmul_rc()
 @endif
 */
void libis_icmul_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1)
{
  int prec;
  rmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  RA(a0,prec); RA(a1,prec);
  libis_irset_d(a0,a1,x0,x1);
  libis_icmul_rc(z0,z1,a0,a1,y0,y1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icmul_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icmul_rc()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icmul_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icmul_rc()
 @endif
 */
void libis_icmul_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icset_z(a0,a1,y0,y1);
  libis_icmul_rc(z0,z1,x0,x1,a0,a1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icmul_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icmul_cr()
 @else
 @brief 積 `x * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icmul_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icmul_cr()
 @endif
 */
void libis_icmul_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icset_z(a0,a1,x0,x1);
  libis_icmul_cr(z0,z1,a0,a1,y0,y1);
  CF(a0); CF(a1);
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Quotient `x / y`. If the computed real denominator contains zero, all components are NaN.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icdiv_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irabs2_c(), libis_icdot_cc(), libis_icdiv_cr(), libis_icset_c()
 @else
 @brief 商 `x / y`。計算した実区間の分母が零を含むと全成分を NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icdiv_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irabs2_c(), libis_icdot_cc(), libis_icdiv_cr(), libis_icset_c()
 @endif
 */
void libis_icdiv_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  rmulti *den0=NULL,*den1=NULL;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  RA(den0,prec); RA(den1,prec); CA(a0,prec); CA(a1,prec);
  libis_irabs2_c(den0,den1,y0,y1);        // den=|y|^2
  libis_icdot_cc(a0,a1,y0,y1,x0,x1);       // z=conj(y)*x
  libis_icdiv_cr(a0,a1,a0,a1,den0,den1); // z/=den
  libis_icset_c(z0,z1,a0,a1);
  RF(den0); RF(den1); CF(a0); CF(a1);
}

/**
 @if en
 @brief Quotient `x / y`. If the computed real denominator contains zero, all components are NaN.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icdiv_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rr()
 @else
 @brief 商 `x / y`。計算した実区間の分母が零を含むと全成分を NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icdiv_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rr()
 @endif
 */
void libis_icdiv_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1)
{
  libis_irdiv_rr(C_R(z0),C_R(z1),C_R(x0),C_R(x1),y0,y1);
  libis_irdiv_rr(C_I(z0),C_I(z1),C_I(x0),C_I(x1),y0,y1);
}

/**
 @if en
 @brief Quotient `x / y`. If the computed real denominator contains zero, all components are NaN.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icdiv_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irabs2_c(), libis_irmul_rr(), libis_icconj_c(), libis_icdiv_cr()
 @else
 @brief 商 `x / y`。計算した実区間の分母が零を含むと全成分を NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icdiv_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irabs2_c(), libis_irmul_rr(), libis_icconj_c(), libis_icdiv_cr()
 @endif
 */
void libis_icdiv_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  rmulti *den0=NULL,*den1=NULL;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  RA(den0,prec); RA(den1,prec); CA(a0,prec); CA(a1,prec);
  libis_irabs2_c(den0,den1,y0,y1);                         // den=|y|^2
  libis_irmul_rr(C_R(a0),C_R(a1),C_R(y0),C_R(y1),x0,x1);  // Re(a) = x * Re(y)
  libis_irmul_rr(C_I(a0),C_I(a1),C_I(y0),C_I(y1),x0,x1);  // Im(a) = x * Im(y)
  libis_icconj_c(a0,a1,a0,a1);                             // a = x * conj(y)
  libis_icdiv_cr(a0,a1,a0,a1,den0,den1);                  // a = x * conj(y)/den
  libis_icset_c(z0,z1,a0,a1);
  RF(den0); RF(den1); CF(a0); CF(a1);
}

/**
 @if en
 @brief Quotient `x / y`. If the computed real denominator contains zero, all components are NaN.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icdiv_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icdiv_cc()
 @else
 @brief 商 `x / y`。計算した実区間の分母が零を含むと全成分を NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icdiv_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icdiv_cc()
 @endif
 */
void libis_icdiv_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icset_z(a0,a1,y0,y1);
  libis_icdiv_cc(z0,z1,x0,x1,a0,a1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Quotient `x / y`. If the computed real denominator contains zero, all components are NaN.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icdiv_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icdiv_cc()
 @else
 @brief 商 `x / y`。計算した実区間の分母が零を含むと全成分を NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icdiv_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icdiv_cc()
 @endif
 */
void libis_icdiv_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icset_z(a0,a1,x0,x1);
  libis_icdiv_cc(z0,z1,a0,a1,y0,y1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Quotient `x / y`. If the computed real denominator contains zero, all components are NaN.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icdiv_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irset_d(), libis_icdiv_cr()
 @else
 @brief 商 `x / y`。計算した実区間の分母が零を含むと全成分を NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icdiv_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irset_d(), libis_icdiv_cr()
 @endif
 */
void libis_icdiv_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1)
{
  int prec;
  rmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  RA(a0,prec); RA(a1,prec);
  libis_irset_d(a0,a1,y0,y1);
  libis_icdiv_cr(z0,z1,x0,x1,a0,a1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Quotient `x / y`. If the computed real denominator contains zero, all components are NaN.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icdiv_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irset_d(), libis_icdiv_rc()
 @else
 @brief 商 `x / y`。計算した実区間の分母が零を含むと全成分を NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icdiv_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irset_d(), libis_icdiv_rc()
 @endif
 */
void libis_icdiv_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1)
{
  int prec;
  rmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  RA(a0,prec); RA(a1,prec);
  libis_irset_d(a0,a1,x0,x1);
  libis_icdiv_rc(z0,z1,a0,a1,y0,y1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Quotient `x / y`. If the computed real denominator contains zero, all components are NaN.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icdiv_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icdiv_rc()
 @else
 @brief 商 `x / y`。計算した実区間の分母が零を含むと全成分を NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icdiv_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icdiv_rc()
 @endif
 */
void libis_icdiv_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icset_z(a0,a1,y0,y1);
  libis_icdiv_rc(z0,z1,x0,x1,a0,a1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Quotient `x / y`. If the computed real denominator contains zero, all components are NaN.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_icdiv_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icdiv_cr()
 @else
 @brief 商 `x / y`。計算した実区間の分母が零を含むと全成分を NaN とする。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_icdiv_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icset_z(), libis_icdiv_cr()
 @endif
 */
void libis_icdiv_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icset_z(a0,a1,x0,x1);
  libis_icdiv_cr(z0,z1,a0,a1,y0,y1);
  CF(a0); CF(a1);
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Select interval x if `mid(x) >= mid(y)`, otherwise select y. Compare midpoints, not separate endpoints.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icmax2_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icc(), libis_icset_c()
 @else
 @brief 中点を比較し、`mid(x) >= mid(y)` なら区間 x、それ以外なら区間 y を選ぶ。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icmax2_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icc(), libis_icset_c()
 @endif
 */
void libis_icmax2_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  if(libis_ge_icc(x0,x1,y0,y1)){ libis_icset_c(z0,z1,x0,x1); }
  else                   { libis_icset_c(z0,z1,y0,y1); }
}

/**
 @if en
 @brief Select interval x if `mid(x) <= mid(y)`, otherwise select y. Compare midpoints, not separate endpoints.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icmin2_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_le_icc(), libis_icset_c()
 @else
 @brief 中点を比較し、`mid(x) <= mid(y)` なら区間 x、それ以外なら区間 y を選ぶ。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icmin2_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_le_icc(), libis_icset_c()
 @endif
 */
void libis_icmin2_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  if(libis_le_icc(x0,x1,y0,y1)){ libis_icset_c(z0,z1,x0,x1); }
  else                   { libis_icset_c(z0,z1,y0,y1); }
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Expand bounds by y.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y Nonnegative real and imaginary increments.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icadd_pm_cc(z0, z1, x0, x1, y);
 @endcode
 @see libis_iradd_pm_rr()
 @else
 @brief y による両端の拡張。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y 実部と虚部のそれぞれに対する非負の拡張幅。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icadd_pm_cc(z0, z1, x0, x1, y);
 @endcode
 @see libis_iradd_pm_rr()
 @endif
 */
void libis_icadd_pm_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y)
{
  libis_iradd_pm_rr(C_R(z0),C_R(z1),C_R(x0),C_R(x1),C_R(y)); // z.r=x.r + [-y.r,y.r]
  libis_iradd_pm_rr(C_I(z0),C_I(z1),C_I(x0),C_I(x1),C_I(y)); // z.i=x.i + [-y.i,y.i]
}

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z0 Value to update.
 @param[in,out] z1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icadd_mul_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icmul_cc(), libis_icadd_cc()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z0 更新対象。
 @param[in,out] z1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icadd_mul_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icmul_cc(), libis_icadd_cc()
 @endif
 */
void libis_icadd_mul_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icmul_cc(a0,a1,x0,x1,y0,y1); // a=x*y
  libis_icadd_cc(z0,z1,z0,z1,a0,a1); // z=z+x*y
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z0 Value to update.
 @param[in,out] z1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icadd_mul_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icmul_rc(), libis_icadd_cc()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z0 更新対象。
 @param[in,out] z1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icadd_mul_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icmul_rc(), libis_icadd_cc()
 @endif
 */
void libis_icadd_mul_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icmul_rc(a0,a1,x0,x1,y0,y1); // a=x*y
  libis_icadd_cc(z0,z1,z0,z1,a0,a1);    // z=z+x*y
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z0 Value to update.
 @param[in,out] z1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icadd_mul_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icmul_cr(), libis_icadd_cc()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z0 更新対象。
 @param[in,out] z1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icadd_mul_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icmul_cr(), libis_icadd_cc()
 @endif
 */
void libis_icadd_mul_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icmul_cr(a0,a1,x0,x1,y0,y1); // a=x*y
  libis_icadd_cc(z0,z1,z0,z1,a0,a1);    // z=z+x*y
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z0 Value to update.
 @param[in,out] z1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icsub_mul_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icmul_cc(), libis_icsub_cc()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z0 更新対象。
 @param[in,out] z1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icsub_mul_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icmul_cc(), libis_icsub_cc()
 @endif
 */
void libis_icsub_mul_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icmul_cc(a0,a1,x0,x1,y0,y1); // a=x*y
  libis_icsub_cc(z0,z1,z0,z1,a0,a1); // z=z-x*y
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z0 Value to update.
 @param[in,out] z1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 8.
 @param[in] n_cws Number of complex scratch values.
 @param[in,out] cws Initialized scratch space, n_cws >= 4.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_icsub_mul_cc_ws(z0, z1, x0, x1, y0, y1, n_rws, rws, n_cws, cws);
 @endcode
 @see libis_icmul_cc_ws(), libis_icsub_cc_ws()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z0 更新対象。
 @param[in,out] z1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 8。
 @param[in] n_cws 複素作業領域の要素数。
 @param[in,out] cws 初期化済み作業領域。n_cws >= 4。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_icsub_mul_cc_ws(z0, z1, x0, x1, y0, y1, n_rws, rws, n_cws, cws);
 @endcode
 @see libis_icmul_cc_ws(), libis_icsub_cc_ws()
 @endif
 */
void libis_icsub_mul_cc_ws(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1, int n_rws, rmulti **rws, int n_cws, cmulti **cws)
{
  if(n_rws<8){ ERROR_EXIT("Error `n_rws=%d<8' in libis_icsub_mul_cc_ws().\n",n_rws); }
  if(n_cws<4){ ERROR_EXIT("Error `n_cws=%d<4' in libis_icsub_mul_cc_ws().\n",n_cws); }
  libis_icmul_cc_ws(cws[0],cws[1],x0,x1,y0,y1,n_rws,rws,n_cws-2,cws+2); // a=x*y
  libis_icsub_cc_ws(z0,z1,z0,z1,cws[0],cws[1],n_rws,rws);               // z=z-x*y
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icdot_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irmul_rr(), libis_iradd_mul_rr(), libis_irsub_mul_rr(), libis_icset_c()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icdot_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_irmul_rr(), libis_iradd_mul_rr(), libis_irsub_mul_rr(), libis_icset_c()
 @endif
 */
void libis_icdot_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_irmul_rr    (C_R(a0),C_R(a1),C_R(x0),C_R(x1),C_R(y0),C_R(y1));  // z.r =x.r*y.r
  libis_iradd_mul_rr(C_R(a0),C_R(a1),C_I(x0),C_I(x1),C_I(y0),C_I(y1));  // z.r+=x.i*y.i
  libis_irmul_rr    (C_I(a0),C_I(a1),C_R(x0),C_R(x1),C_I(y0),C_I(y1));  // z.i =x.r*y.i
  libis_irsub_mul_rr(C_I(a0),C_I(a1),C_I(x0),C_I(x1),C_R(y0),C_R(y1));  // z.i-=x.i*y.r
  libis_icset_c(z0,z1,a0,a1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Accumulate a conjugate product `z + conj(x) * y`.
 @param[in,out] z0 Value to update.
 @param[in,out] z1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icadd_dot_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icdot_cc(), libis_icadd_cc()
 @else
 @brief 共役積の加算 `z + conj(x) * y`。
 @param[in,out] z0 更新対象。
 @param[in,out] z1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icadd_dot_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icdot_cc(), libis_icadd_cc()
 @endif
 */
void libis_icadd_dot_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icdot_cc(a0,a1,x0,x1,y0,y1); // a=conj(x)*y
  libis_icadd_cc(z0,z1,z0,z1,a0,a1); // z=z+conj(x)*y
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Subtract a conjugate product `z - conj(x) * y`.
 @param[in,out] z0 Value to update.
 @param[in,out] z1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icsub_dot_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icdot_cc(), libis_icsub_cc()
 @else
 @brief 共役積の減算 `z - conj(x) * y`。
 @param[in,out] z0 更新対象。
 @param[in,out] z1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icsub_dot_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_cget_prec(), libis_icdot_cc(), libis_icsub_cc()
 @endif
 */
void libis_icsub_dot_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(libis_cget_prec(z0),libis_cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  libis_icdot_cc(a0,a1,x0,x1,y0,y1); // a=conj(x)*y
  libis_icsub_cc(z0,z1,z0,z1,a0,a1); // z=z-conj(x)*y
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Absolute difference `|x-y|`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_irabs_sub_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cc(), libis_irabs_c()
 @else
 @brief 差の絶対値 `|x-y|`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_irabs_sub_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cc(), libis_irabs_c()
 @endif
 */
void libis_irabs_sub_cc(rmulti *z0, rmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  cmulti *a0=NULL,*a1=NULL;
  CAr(a0,z0); CAr(a1,z1);
  libis_icsub_cc(a0,a1,x0,x1,y0,y1);
  libis_irabs_c(z0,z1,a0,a1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Power `x^n` by repeated squaring. Zero exponent gives one. A negative exponent takes the reciprocal of the resulting rectangle.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] n Signed integer exponent, including INT_MIN.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_icpow_ci(y0, y1, x0, x1, n);
 @endcode
 @see libis_cget_prec(), libis_icset_d(), libis_icset_c(), libis_icmul_cc(), libis_icinv_c()
 @else
 @brief 繰り返し二乗法で `x^n` を計算する。指数が零なら 1、負なら正のべきの長方形区間の逆数を求める。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] n INT_MIN を含む整数指数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_icpow_ci(y0, y1, x0, x1, n);
 @endcode
 @see libis_cget_prec(), libis_icset_d(), libis_icset_c(), libis_icmul_cc(), libis_icinv_c()
 @endif
 */
void libis_icpow_ci(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1, int n)
{
  cmulti *a0=NULL,*a1=NULL;
  unsigned int power=n<0 ? 0u-(unsigned int)n : (unsigned int)n;
  int prec=MAX2(libis_cget_prec(y0),libis_cget_prec(y1));
  if(!power){ libis_icset_d(y0,y1,1,1); return; }
  CA(a0,prec); CA(a1,prec);
  libis_icset_c(a0,a1,x0,x1);
  libis_icset_d(y0,y1,1,1);
  while(power){
    if(power & 1u) libis_icmul_cc(y0,y1,y0,y1,a0,a1);
    power>>=1;
    if(power) libis_icmul_cc(a0,a1,a0,a1,a0,a1);
  }
  if(n<0) libis_icinv_c(y0,y1,y0,y1);
  CF(a0); CF(a1);
}


/** @} */



//////////////////////////////////////////////////////

/** @name icmulti型の判定に関する関数 */
/** @{ */

/**
 @if en
 @brief Test rectangular containment of Y in X.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return 1 for containment including boundary contact, 0 otherwise. Test both components for complex inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_ic_in_ic(y0, y1, x0, x1);
 @endcode
 @see libis_ir_in_ir()
 @else
 @brief 複素長方形 Y の X への包含判定。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 実部と虚部がともに境界を含めて収まれば 1、それ以外は 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_ic_in_ic(y0, y1, x0, x1);
 @endcode
 @see libis_ir_in_ir()
 @endif
 */
int libis_ic_in_ic(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  return (libis_ir_in_ir(C_R(y0),C_R(y1),C_R(x0),C_R(x1)) && libis_ir_in_ir(C_I(y0),C_I(y1),C_I(x0),C_I(x1)));
}

/**
 @if en
 @brief Test containment in the symmetric rectangle of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] x Input value.
 @return 1 for containment including boundary contact, 0 otherwise. Test both components for complex inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = libis_ic_in_icpm(y0, y1, x);
 @endcode
 @see libis_ir_in_irpm()
 @else
 @brief x の対称長方形への包含判定。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] x 入力値。
 @return 実部と虚部がともに境界を含めて収まれば 1、それ以外は 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = libis_ic_in_icpm(y0, y1, x);
 @endcode
 @see libis_ir_in_irpm()
 @endif
 */
int libis_ic_in_icpm(cmulti *y0, cmulti *y1, cmulti *x)
{
  return (libis_ir_in_irpm(C_R(y0),C_R(y1),C_R(x)) && libis_ir_in_irpm(C_I(y0),C_I(y1),C_I(x)));
}

/**
 @if en
 @brief Compare interval operands via libis_cmp_cc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return For ordered midpoints, a negative value if x precedes y, zero for equality and a positive value if x follows y.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_cmp_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_cc()
 @else
 @brief libis_cmp_cc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 中点が比較可能な場合、x が y より小さければ負、等しければ 0、大きければ正の整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_cmp_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_cc()
 @endif
 */
int libis_cmp_icc(cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int px=libis_icget_prec(x0,x1),py=libis_icget_prec(y0,y1);
  int p=MAX2(px,py),value;
  cmulti *mx=NULL,*my=NULL;
  CA(mx,p); CA(my,p);
  libis_icmid_c(mx,x0,x1);
  libis_icmid_c(my,y0,y1);
  value=libis_cmp_cc(mx,my);
  CF(mx); CF(my);
  return value;
}

/**
 @if en
 @brief Compare interval operands via libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return For ordered midpoints, a negative value if x precedes y, zero for equality and a positive value if x follows y.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_cmp_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 中点が比較可能な場合、x が y より小さければ負、等しければ 0、大きければ正の整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_cmp_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_cmp_icz(cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL;
  CA(a0,DBL_MANT_DIG); CA(a1,DBL_MANT_DIG);
  libis_icset_z(a0,a1,y0,y1);
  value=libis_cmp_icc(x0,x1,a0,a1);
  CF(a0); CF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return For ordered midpoints, a negative value if x precedes y, zero for equality and a positive value if x follows y.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_cmp_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 中点が比較可能な場合、x が y より小さければ負、等しければ 0、大きければ正の整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_cmp_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_cmp_izc(dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL;
  CA(a0,DBL_MANT_DIG); CA(a1,DBL_MANT_DIG);
  libis_icset_z(a0,a1,x0,x1);
  value=libis_cmp_icc(a0,a1,y0,y1);
  CF(a0); CF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return For ordered midpoints, a negative value if x precedes y, zero for equality and a positive value if x follows y.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_cmp_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 中点が比較可能な場合、x が y より小さければ負、等しければ 0、大きければ正の整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_cmp_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_cmp_icd(cmulti *x0, cmulti *x1, double y0, double y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL;
  CA(a0,DBL_MANT_DIG); CA(a1,DBL_MANT_DIG);
  libis_icset_d(a0,a1,y0,y1);
  value=libis_cmp_icc(x0,x1,a0,a1);
  CF(a0); CF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return For ordered midpoints, a negative value if x precedes y, zero for equality and a positive value if x follows y.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_cmp_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 中点が比較可能な場合、x が y より小さければ負、等しければ 0、大きければ正の整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_cmp_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_cmp_idc(double x0, double x1, cmulti *y0, cmulti *y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL;
  CA(a0,DBL_MANT_DIG); CA(a1,DBL_MANT_DIG);
  libis_icset_d(a0,a1,x0,x1);
  value=libis_cmp_icc(a0,a1,y0,y1);
  CF(a0); CF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return For ordered midpoints, a negative value if x precedes y, zero for equality and a positive value if x follows y.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_cmp_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 中点が比較可能な場合、x が y より小さければ負、等しければ 0、大きければ正の整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_cmp_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_cmp_icr(cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL;
  CA(a0,libis_irget_prec(y0,y1)); CA(a1,libis_irget_prec(y0,y1));
  libis_icset_r(a0,a1,y0,y1);
  value=libis_cmp_icc(x0,x1,a0,a1);
  CF(a0); CF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return For ordered midpoints, a negative value if x precedes y, zero for equality and a positive value if x follows y.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_cmp_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 中点が比較可能な場合、x が y より小さければ負、等しければ 0、大きければ正の整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_cmp_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_cmp_irc(rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL;
  CA(a0,libis_irget_prec(x0,x1)); CA(a1,libis_irget_prec(x0,x1));
  libis_icset_r(a0,a1,x0,x1);
  value=libis_cmp_icc(a0,a1,y0,y1);
  CF(a0); CF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return For ordered midpoints, a negative value if x precedes y, zero for equality and a positive value if x follows y.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_cmp_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 中点が比較可能な場合、x が y より小さければ負、等しければ 0、大きければ正の整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_cmp_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_cmp_irz(rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL,*b0=NULL,*b1=NULL;
  CA(a0,libis_irget_prec(x0,x1)); CA(a1,libis_irget_prec(x0,x1)); CA(b0,DBL_MANT_DIG); CA(b1,DBL_MANT_DIG);
  libis_icset_r(a0,a1,x0,x1); libis_icset_z(b0,b1,y0,y1);
  value=libis_cmp_icc(a0,a1,b0,b1);
  CF(a0); CF(a1); CF(b0); CF(b1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return For ordered midpoints, a negative value if x precedes y, zero for equality and a positive value if x follows y.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_cmp_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 中点が比較可能な場合、x が y より小さければ負、等しければ 0、大きければ正の整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_cmp_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_cmp_izr(dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL,*b0=NULL,*b1=NULL;
  CA(a0,DBL_MANT_DIG); CA(a1,DBL_MANT_DIG); CA(b0,libis_irget_prec(y0,y1)); CA(b1,libis_irget_prec(y0,y1));
  libis_icset_z(a0,a1,x0,x1); libis_icset_r(b0,b1,y0,y1);
  value=libis_cmp_icc(a0,a1,b0,b1);
  CF(a0); CF(a1); CF(b0); CF(b1);
  return value;
}

/**
 @if en
 @brief Test `mid(x) == mid(y)` using libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() により `mid(x) == mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_eq_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_icc(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `mid(x) == mid(y)` using libis_cmp_icz().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icz()
 @else
 @brief libis_cmp_icz() により `mid(x) == mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icz()
 @endif
 */
int libis_eq_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_zis_nan(y0) && !libis_zis_nan(y1) && libis_cmp_icz(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `mid(x) == mid(y)` using libis_cmp_izc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izc()
 @else
 @brief libis_cmp_izc() により `mid(x) == mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izc()
 @endif
 */
int libis_eq_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1){ return (!libis_zis_nan(x0) && !libis_zis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_izc(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `mid(x) == mid(y)` using libis_cmp_icr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icr()
 @else
 @brief libis_cmp_icr() により `mid(x) == mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icr()
 @endif
 */
int libis_eq_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_icr(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `mid(x) == mid(y)` using libis_cmp_irc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irc()
 @else
 @brief libis_cmp_irc() により `mid(x) == mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irc()
 @endif
 */
int libis_eq_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_irc(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `mid(x) == mid(y)` using libis_cmp_icd().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icd()
 @else
 @brief libis_cmp_icd() により `mid(x) == mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icd()
 @endif
 */
int libis_eq_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_dis_nan(y0) && !libis_dis_nan(y1) && libis_cmp_icd(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `mid(x) == mid(y)` using libis_cmp_idc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idc()
 @else
 @brief libis_cmp_idc() により `mid(x) == mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idc()
 @endif
 */
int libis_eq_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1){ return (!libis_dis_nan(x0) && !libis_dis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_idc(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `mid(x) == mid(y)` using libis_cmp_irz().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irz()
 @else
 @brief libis_cmp_irz() により `mid(x) == mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irz()
 @endif
 */
int libis_eq_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_zis_nan(y0) && !libis_zis_nan(y1) && libis_cmp_irz(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `mid(x) == mid(y)` using libis_cmp_izr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izr()
 @else
 @brief libis_cmp_izr() により `mid(x) == mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izr()
 @endif
 */
int libis_eq_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1){ return (!libis_zis_nan(x0) && !libis_zis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_izr(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `mid(x) != mid(y)` using libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() により `mid(x) != mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_ne_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_icc(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `mid(x) != mid(y)` using libis_cmp_icz().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icz()
 @else
 @brief libis_cmp_icz() により `mid(x) != mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icz()
 @endif
 */
int libis_ne_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_zis_nan(y0) && !libis_zis_nan(y1) && libis_cmp_icz(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `mid(x) != mid(y)` using libis_cmp_izc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izc()
 @else
 @brief libis_cmp_izc() により `mid(x) != mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izc()
 @endif
 */
int libis_ne_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1){ return (!libis_zis_nan(x0) && !libis_zis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_izc(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `mid(x) != mid(y)` using libis_cmp_icr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icr()
 @else
 @brief libis_cmp_icr() により `mid(x) != mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icr()
 @endif
 */
int libis_ne_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_icr(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `mid(x) != mid(y)` using libis_cmp_irc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irc()
 @else
 @brief libis_cmp_irc() により `mid(x) != mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irc()
 @endif
 */
int libis_ne_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_irc(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `mid(x) != mid(y)` using libis_cmp_icd().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icd()
 @else
 @brief libis_cmp_icd() により `mid(x) != mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icd()
 @endif
 */
int libis_ne_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_dis_nan(y0) && !libis_dis_nan(y1) && libis_cmp_icd(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `mid(x) != mid(y)` using libis_cmp_idc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idc()
 @else
 @brief libis_cmp_idc() により `mid(x) != mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idc()
 @endif
 */
int libis_ne_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1){ return (!libis_dis_nan(x0) && !libis_dis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_idc(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `mid(x) != mid(y)` using libis_cmp_irz().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irz()
 @else
 @brief libis_cmp_irz() により `mid(x) != mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irz()
 @endif
 */
int libis_ne_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_zis_nan(y0) && !libis_zis_nan(y1) && libis_cmp_irz(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `mid(x) != mid(y)` using libis_cmp_izr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izr()
 @else
 @brief libis_cmp_izr() により `mid(x) != mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izr()
 @endif
 */
int libis_ne_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1){ return (!libis_zis_nan(x0) && !libis_zis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_izr(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `mid(x) > mid(y)` using libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() により `mid(x) > mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_gt_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_icc(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `mid(x) > mid(y)` using libis_cmp_icz().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icz()
 @else
 @brief libis_cmp_icz() により `mid(x) > mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icz()
 @endif
 */
int libis_gt_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_zis_nan(y0) && !libis_zis_nan(y1) && libis_cmp_icz(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `mid(x) > mid(y)` using libis_cmp_izc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izc()
 @else
 @brief libis_cmp_izc() により `mid(x) > mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izc()
 @endif
 */
int libis_gt_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1){ return (!libis_zis_nan(x0) && !libis_zis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_izc(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `mid(x) > mid(y)` using libis_cmp_icr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icr()
 @else
 @brief libis_cmp_icr() により `mid(x) > mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icr()
 @endif
 */
int libis_gt_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_icr(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `mid(x) > mid(y)` using libis_cmp_irc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irc()
 @else
 @brief libis_cmp_irc() により `mid(x) > mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irc()
 @endif
 */
int libis_gt_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_irc(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `mid(x) > mid(y)` using libis_cmp_icd().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icd()
 @else
 @brief libis_cmp_icd() により `mid(x) > mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icd()
 @endif
 */
int libis_gt_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_dis_nan(y0) && !libis_dis_nan(y1) && libis_cmp_icd(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `mid(x) > mid(y)` using libis_cmp_idc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idc()
 @else
 @brief libis_cmp_idc() により `mid(x) > mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idc()
 @endif
 */
int libis_gt_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1){ return (!libis_dis_nan(x0) && !libis_dis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_idc(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `mid(x) > mid(y)` using libis_cmp_irz().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irz()
 @else
 @brief libis_cmp_irz() により `mid(x) > mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irz()
 @endif
 */
int libis_gt_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_zis_nan(y0) && !libis_zis_nan(y1) && libis_cmp_irz(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `mid(x) > mid(y)` using libis_cmp_izr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izr()
 @else
 @brief libis_cmp_izr() により `mid(x) > mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izr()
 @endif
 */
int libis_gt_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1){ return (!libis_zis_nan(x0) && !libis_zis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_izr(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `mid(x) >= mid(y)` using libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() により `mid(x) >= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_ge_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_icc(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `mid(x) >= mid(y)` using libis_cmp_icz().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icz()
 @else
 @brief libis_cmp_icz() により `mid(x) >= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icz()
 @endif
 */
int libis_ge_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_zis_nan(y0) && !libis_zis_nan(y1) && libis_cmp_icz(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `mid(x) >= mid(y)` using libis_cmp_izc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izc()
 @else
 @brief libis_cmp_izc() により `mid(x) >= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izc()
 @endif
 */
int libis_ge_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1){ return (!libis_zis_nan(x0) && !libis_zis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_izc(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `mid(x) >= mid(y)` using libis_cmp_icr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icr()
 @else
 @brief libis_cmp_icr() により `mid(x) >= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icr()
 @endif
 */
int libis_ge_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_icr(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `mid(x) >= mid(y)` using libis_cmp_irc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irc()
 @else
 @brief libis_cmp_irc() により `mid(x) >= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irc()
 @endif
 */
int libis_ge_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_irc(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `mid(x) >= mid(y)` using libis_cmp_icd().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icd()
 @else
 @brief libis_cmp_icd() により `mid(x) >= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icd()
 @endif
 */
int libis_ge_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_dis_nan(y0) && !libis_dis_nan(y1) && libis_cmp_icd(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `mid(x) >= mid(y)` using libis_cmp_idc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idc()
 @else
 @brief libis_cmp_idc() により `mid(x) >= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idc()
 @endif
 */
int libis_ge_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1){ return (!libis_dis_nan(x0) && !libis_dis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_idc(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `mid(x) >= mid(y)` using libis_cmp_irz().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irz()
 @else
 @brief libis_cmp_irz() により `mid(x) >= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irz()
 @endif
 */
int libis_ge_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_zis_nan(y0) && !libis_zis_nan(y1) && libis_cmp_irz(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `mid(x) >= mid(y)` using libis_cmp_izr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izr()
 @else
 @brief libis_cmp_izr() により `mid(x) >= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izr()
 @endif
 */
int libis_ge_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1){ return (!libis_zis_nan(x0) && !libis_zis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_izr(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `mid(x) < mid(y)` using libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() により `mid(x) < mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_lt_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_icc(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `mid(x) < mid(y)` using libis_cmp_icz().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icz()
 @else
 @brief libis_cmp_icz() により `mid(x) < mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icz()
 @endif
 */
int libis_lt_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_zis_nan(y0) && !libis_zis_nan(y1) && libis_cmp_icz(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `mid(x) < mid(y)` using libis_cmp_izc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izc()
 @else
 @brief libis_cmp_izc() により `mid(x) < mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izc()
 @endif
 */
int libis_lt_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1){ return (!libis_zis_nan(x0) && !libis_zis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_izc(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `mid(x) < mid(y)` using libis_cmp_icr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icr()
 @else
 @brief libis_cmp_icr() により `mid(x) < mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icr()
 @endif
 */
int libis_lt_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_icr(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `mid(x) < mid(y)` using libis_cmp_irc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irc()
 @else
 @brief libis_cmp_irc() により `mid(x) < mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irc()
 @endif
 */
int libis_lt_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_irc(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `mid(x) < mid(y)` using libis_cmp_icd().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icd()
 @else
 @brief libis_cmp_icd() により `mid(x) < mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icd()
 @endif
 */
int libis_lt_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_dis_nan(y0) && !libis_dis_nan(y1) && libis_cmp_icd(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `mid(x) < mid(y)` using libis_cmp_idc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idc()
 @else
 @brief libis_cmp_idc() により `mid(x) < mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idc()
 @endif
 */
int libis_lt_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1){ return (!libis_dis_nan(x0) && !libis_dis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_idc(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `mid(x) < mid(y)` using libis_cmp_irz().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irz()
 @else
 @brief libis_cmp_irz() により `mid(x) < mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irz()
 @endif
 */
int libis_lt_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_zis_nan(y0) && !libis_zis_nan(y1) && libis_cmp_irz(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `mid(x) < mid(y)` using libis_cmp_izr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izr()
 @else
 @brief libis_cmp_izr() により `mid(x) < mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izr()
 @endif
 */
int libis_lt_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1){ return (!libis_zis_nan(x0) && !libis_zis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_izr(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `mid(x) <= mid(y)` using libis_cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @else
 @brief libis_cmp_icc() により `mid(x) <= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_icc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icc()
 @endif
 */
int libis_le_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_icc(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `mid(x) <= mid(y)` using libis_cmp_icz().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icz()
 @else
 @brief libis_cmp_icz() により `mid(x) <= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_icz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icz()
 @endif
 */
int libis_le_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_zis_nan(y0) && !libis_zis_nan(y1) && libis_cmp_icz(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `mid(x) <= mid(y)` using libis_cmp_izc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izc()
 @else
 @brief libis_cmp_izc() により `mid(x) <= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_izc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izc()
 @endif
 */
int libis_le_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1){ return (!libis_zis_nan(x0) && !libis_zis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_izc(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `mid(x) <= mid(y)` using libis_cmp_icr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icr()
 @else
 @brief libis_cmp_icr() により `mid(x) <= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_icr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icr()
 @endif
 */
int libis_le_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_icr(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `mid(x) <= mid(y)` using libis_cmp_irc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irc()
 @else
 @brief libis_cmp_irc() により `mid(x) <= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_irc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irc()
 @endif
 */
int libis_le_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_irc(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `mid(x) <= mid(y)` using libis_cmp_icd().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icd()
 @else
 @brief libis_cmp_icd() により `mid(x) <= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_icd(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_icd()
 @endif
 */
int libis_le_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1){ return (!libis_cis_nan(x0) && !libis_cis_nan(x1) && !libis_dis_nan(y0) && !libis_dis_nan(y1) && libis_cmp_icd(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `mid(x) <= mid(y)` using libis_cmp_idc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idc()
 @else
 @brief libis_cmp_idc() により `mid(x) <= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_idc(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_idc()
 @endif
 */
int libis_le_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1){ return (!libis_dis_nan(x0) && !libis_dis_nan(x1) && !libis_cis_nan(y0) && !libis_cis_nan(y1) && libis_cmp_idc(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `mid(x) <= mid(y)` using libis_cmp_irz().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irz()
 @else
 @brief libis_cmp_irz() により `mid(x) <= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_irz(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_irz()
 @endif
 */
int libis_le_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1){ return (!libis_ris_nan(x0) && !libis_ris_nan(x1) && !libis_zis_nan(y0) && !libis_zis_nan(y1) && libis_cmp_irz(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `mid(x) <= mid(y)` using libis_cmp_izr().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izr()
 @else
 @brief libis_cmp_izr() により `mid(x) <= mid(y)` を判定する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_izr(x0, x1, y0, y1);
 @endcode
 @see libis_cmp_izr()
 @endif
 */
int libis_le_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1){ return (!libis_zis_nan(x0) && !libis_zis_nan(x1) && !libis_ris_nan(y0) && !libis_ris_nan(y1) && libis_cmp_izr(x0,x1,y0,y1)<=0); }

/** @} */


//////////////////////////////////////////////////////

/** @name */
/** @{ */
/** @} */

//EOF
