/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<isys.h>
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
 @file  icmulti.c
 @brief 多倍長精度実数型cmultiの機械区間演算に関する関数の定義.
 @details ベクトルに関しては @ref icvec.c を参照のこと.
 行列に関しては @ref icmat.c を参照のこと.
 */

#define RA(X,P) ((X)=rallocate_prec(P))
#define CA(X,P) ((X)=callocate_prec(P))
#define RF(X) ((X)=rmfree(X))
#define CF(X) ((X)=cmfree(X))
#define RAr(X,P) ((X)=rallocate_prec(rget_prec(P)))
#define CAr(X,P) ((X)=callocate_prec(rget_prec(P)))


/** @name icmulti型の値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icset_c(y0, y1, x0, x1);
 @endcode
 @see irset_r()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icset_c(y0, y1, x0, x1);
 @endcode
 @see irset_r()
 @endif
 */
void icset_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  irset_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  irset_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 icset_d(y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 icset_d(y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @endif
 */
void icset_d(cmulti *y0, cmulti *y1, double x0, double x1)
{
  irset_d(C_R(y0),C_R(y1),x0,x1);
  irset_d(C_I(y0),C_I(y1),0, 0);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 icset_z(y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 icset_z(y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @endif
 */
void icset_z(cmulti *y0, cmulti *y1, dcomplex x0, dcomplex x1)
{
  irset_d(C_R(y0),C_R(y1),Z_R(x0),Z_R(x1));
  irset_d(C_I(y0),C_I(y1),Z_I(x0),Z_I(x1));
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icset_r(y0, y1, x0, x1);
 @endcode
 @see irset_r(), irset_d()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icset_r(y0, y1, x0, x1);
 @endcode
 @see irset_r(), irset_d()
 @endif
 */
void icset_r(cmulti *y0, cmulti *y1, rmulti *x0, rmulti *x1)
{
  irset_r  (C_R(y0),C_R(y1),x0,x1);
  irset_d(C_I(y0),C_I(y1),0, 0);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0_r Lower endpoint of x.
 @param[in] x0_i Lower endpoint of x.
 @param[in] x1_r Upper endpoint of x.
 @param[in] x1_i Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 icset_dddd(y0, y1, x0_r, x0_i, x1_r, x1_i);
 @endcode
 @see irset_d()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0_r x の下端。
 @param[in] x0_i x の下端。
 @param[in] x1_r x の上端。
 @param[in] x1_i x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 icset_dddd(y0, y1, x0_r, x0_i, x1_r, x1_i);
 @endcode
 @see irset_d()
 @endif
 */
void icset_dddd(cmulti *y0, cmulti *y1, double x0_r, double x0_i, double x1_r, double x1_i)
{
  irset_d(C_R(y0),C_R(y1),x0_r,x1_r);
  irset_d(C_I(y0),C_I(y1),x0_i,x1_i);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 icset_zd(y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 icset_zd(y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @endif
 */
void icset_zd(cmulti *y0, cmulti *y1, dcomplex x0, double x1)
{
  irset_d(C_R(y0),C_R(y1),Z_R(x0),x1);
  irset_d(C_I(y0),C_I(y1),Z_I(x0),0);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 icset_dz(y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 icset_dz(y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @endif
 */
void icset_dz(cmulti *y0, cmulti *y1, double x0, dcomplex x1)
{
  irset_d(C_R(y0),C_R(y1),x0,Z_R(x1));
  irset_d(C_I(y0),C_I(y1),0, Z_I(x1));
}

/**
 @if en
 @brief Parse numeric text.
 @param[out] x0 Lower endpoint.
 @param[out] x1 Upper endpoint.
 @param[in] s NUL-terminated text.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Rounding: MPFR_RNDD, MPFR_RNDU. NULL_EXC checks the designated pointers.
 @code{.c}
 icset_s(x0, x1, s);
 @endcode
 @see cset_nan(), strings_split_str_to_irmulti(), strings_size(), strings_at(), mpfr_set_str()
 @else
 @brief 数値文字列の変換。
 @param[out] x0 下端。
 @param[out] x1 上端。
 @param[in] s NUL 終端文字列。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 丸めは MPFR_RNDD, MPFR_RNDU。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 icset_s(x0, x1, s);
 @endcode
 @see cset_nan(), strings_split_str_to_irmulti(), strings_size(), strings_at(), mpfr_set_str()
 @endif
 */
void icset_s(cmulti *x0, cmulti *x1, char *s)
{
  int ret;
  strings *a=NULL;
  NULL_EXC3(x0,x1,s);
  cset_nan(x0); cset_nan(x1);
  a=strings_split_str_to_irmulti(s);
  if(strings_size(a)!=4){ ERROR_AT; }
  if(strings_at(a,0)!=NULL){ ret=mpfr_set_str(C_R(x0),strings_at(a,0),10,MPFR_RNDD); if(ret){ rset_nan(C_R(x0)); } }
  if(strings_at(a,1)!=NULL){ ret=mpfr_set_str(C_I(x0),strings_at(a,1),10,MPFR_RNDD); if(ret){ rset_nan(C_I(x0)); } }
  if(strings_at(a,2)!=NULL){ ret=mpfr_set_str(C_R(x1),strings_at(a,2),10,MPFR_RNDU); if(ret){ rset_nan(C_R(x1)); } }
  if(strings_at(a,3)!=NULL){ ret=mpfr_set_str(C_I(x1),strings_at(a,3),10,MPFR_RNDU); if(ret){ rset_nan(C_I(x1)); } }
  if(cis_nan(x1)){ mpfr_set(C_R(x1),C_R(x0),MPFR_RNDU); mpfr_set(C_I(x1),C_I(x0),MPFR_RNDU); }
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0_r Lower endpoint of x.
 @param[in] x0_i Lower endpoint of x.
 @param[in] x1_r Upper endpoint of x.
 @param[in] x1_i Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icset_rrrr(y0, y1, x0_r, x0_i, x1_r, x1_i);
 @endcode
 @see irset_r()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0_r x の下端。
 @param[in] x0_i x の下端。
 @param[in] x1_r x の上端。
 @param[in] x1_i x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icset_rrrr(y0, y1, x0_r, x0_i, x1_r, x1_i);
 @endcode
 @see irset_r()
 @endif
 */
void icset_rrrr(cmulti *y0, cmulti *y1, rmulti *x0_r, rmulti *x0_i, rmulti *x1_r, rmulti *x1_i)
{
  irset_r(C_R(y0),C_R(y1),x0_r,x1_r);
  irset_r(C_I(y0),C_I(y1),x0_i,x1_i);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icset_rc(y0, y1, x0, x1);
 @endcode
 @see irset_r(), irset_dr()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icset_rc(y0, y1, x0, x1);
 @endcode
 @see irset_r(), irset_dr()
 @endif
 */
void icset_rc(cmulti *y0, cmulti *y1, rmulti *x0, cmulti *x1)
{
  irset_r  (C_R(y0),C_R(y1),x0,C_R(x1));
  irset_dr(C_I(y0),C_I(y1),.0,C_I(x1));
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icset_cr(y0, y1, x0, x1);
 @endcode
 @see irset_r(), irset_rd()
 @else
 @brief 代入・型変換。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icset_cr(y0, y1, x0, x1);
 @endcode
 @see irset_r(), irset_rd()
 @endif
 */
void icset_cr(cmulti *y0, cmulti *y1, cmulti *x0, rmulti *x1)
{
  irset_r  (C_R(y0),C_R(y1),C_R(x0),x1);
  irset_rd(C_I(y0),C_I(y1),C_I(x0),.0);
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
 int result = icget_prec(x0, x1);
 @endcode
 @see cget_prec()
 @else
 @brief 成分精度の最大値（ビット）。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 成分精度の最大値（ビット）（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = icget_prec(x0, x1);
 @endcode
 @see cget_prec()
 @endif
 */
int icget_prec(cmulti *x0, cmulti *x1)
{
  int p0,p1;
  p0=cget_prec(x0);
  p1=cget_prec(x1);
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
 int result = icget_sgn(x0, x1);
 @endcode
 @see callocate_prec(), cget_prec(), icmid_c(), rget_sgn()
 @else
 @brief 中点の実部の符号。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 中点の実部の符号（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = icget_sgn(x0, x1);
 @endcode
 @see callocate_prec(), cget_prec(), icmid_c(), rget_sgn()
 @endif
 */
int icget_sgn(cmulti *x0, cmulti *x1)
{
  int value;
  cmulti *mid=NULL;
  mid=callocate_prec(MAX2(cget_prec(x0),cget_prec(x1)));
  icmid_c(mid,x0,x1);
  value=rget_sgn(C_R(mid));
  CF(mid);
  return value;
}

/**
 @if en
 @brief Exponent of the midpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Exponent of the midpoint (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = icget_exp(x0, x1);
 @endcode
 @see callocate_prec(), cget_prec(), icmid_c(), cget_exp()
 @else
 @brief 中点の指数。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 中点の指数（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = icget_exp(x0, x1);
 @endcode
 @see callocate_prec(), cget_prec(), icmid_c(), cget_exp()
 @endif
 */
int icget_exp(cmulti *x0, cmulti *x1)
{
  int value;
  cmulti *mid=NULL;
  mid=callocate_prec(MAX2(cget_prec(x0),cget_prec(x1)));
  icmid_c(mid,x0,x1);
  value=cget_exp(mid);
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
 icconj_c(y0, y1, x0, x1);
 @endcode
 @see irset_r(), irneg_r()
 @else
 @brief 複素共役。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icconj_c(y0, y1, x0, x1);
 @endcode
 @see irset_r(), irneg_r()
 @endif
 */
void icconj_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  irset_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  irneg_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}

/**
 @if en
 @brief Round toward negative infinity.
 @param[in,out] y0 Value to update.
 @param[in,out] y1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @note Apply the real interval operation separately to both components.
 @code{.c}
 icintfloor_c(y0, y1, x0, x1);
 @endcode
 @see irintfloor_r()
 @else
 @brief 負の無限大方向への整数化。
 @param[in,out] y0 更新対象。
 @param[in,out] y1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @note 実部と虚部にそれぞれ実区間の演算を適用する。
 @code{.c}
 icintfloor_c(y0, y1, x0, x1);
 @endcode
 @see irintfloor_r()
 @endif
 */
void icintfloor_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  irintfloor_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  irintfloor_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}
/**
 @if en
 @brief Round toward positive infinity.
 @param[in,out] y0 Value to update.
 @param[in,out] y1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @note Apply the real interval operation separately to both components.
 @code{.c}
 icintceil_c(y0, y1, x0, x1);
 @endcode
 @see irintceil_r()
 @else
 @brief 正の無限大方向への整数化。
 @param[in,out] y0 更新対象。
 @param[in,out] y1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @note 実部と虚部にそれぞれ実区間の演算を適用する。
 @code{.c}
 icintceil_c(y0, y1, x0, x1);
 @endcode
 @see irintceil_r()
 @endif
 */
void icintceil_c (cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  irintceil_r (C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  irintceil_r (C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}
/**
 @if en
 @brief Round to an integer.
 @param[in,out] y0 Value to update.
 @param[in,out] y1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @note Apply the real interval operation separately to both components.
 @code{.c}
 icintround_c(y0, y1, x0, x1);
 @endcode
 @see irintround_r()
 @else
 @brief 整数への丸め。
 @param[in,out] y0 更新対象。
 @param[in,out] y1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @note 実部と虚部にそれぞれ実区間の演算を適用する。
 @code{.c}
 icintround_c(y0, y1, x0, x1);
 @endcode
 @see irintround_r()
 @endif
 */
void icintround_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  irintround_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  irintround_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}
/**
 @if en
 @brief Truncate toward zero.
 @param[in,out] y0 Value to update.
 @param[in,out] y1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @note Apply the real interval operation separately to both components.
 @code{.c}
 icinttrunc_c(y0, y1, x0, x1);
 @endcode
 @see irinttrunc_r()
 @else
 @brief ゼロ方向への整数化。
 @param[in,out] y0 更新対象。
 @param[in,out] y1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @note 実部と虚部にそれぞれ実区間の演算を適用する。
 @code{.c}
 icinttrunc_c(y0, y1, x0, x1);
 @endcode
 @see irinttrunc_r()
 @endif
 */
void icinttrunc_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  irinttrunc_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  irinttrunc_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}
/**
 @if en
 @brief Decimal digit adjustment.
 @param[in,out] y0 Value to update.
 @param[in,out] y1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] digits Digit count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @note Apply the real interval operation separately to both components.
 @code{.c}
 ictrunc10_c(y0, y1, x0, x1, digits);
 @endcode
 @see irtrunc10_r()
 @else
 @brief 十進桁数の調整。
 @param[in,out] y0 更新対象。
 @param[in,out] y1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] digits 桁数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @note 実部と虚部にそれぞれ実区間の演算を適用する。
 @code{.c}
 ictrunc10_c(y0, y1, x0, x1, digits);
 @endcode
 @see irtrunc10_r()
 @endif
 */
void ictrunc10_c (cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1, int digits)
{
  irtrunc10_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1),digits);
  irtrunc10_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1),digits);
}
/**
 @if en
 @brief Binary digit adjustment.
 @param[in,out] y0 Value to update.
 @param[in,out] y1 Value to update.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] digits Digit count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @note Apply the real interval operation separately to both components.
 @code{.c}
 ictrunc2_c(y0, y1, x0, x1, digits);
 @endcode
 @see irtrunc2_r()
 @else
 @brief 二進桁数の調整。
 @param[in,out] y0 更新対象。
 @param[in,out] y1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] digits 桁数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @note 実部と虚部にそれぞれ実区間の演算を適用する。
 @code{.c}
 ictrunc2_c(y0, y1, x0, x1, digits);
 @endcode
 @see irtrunc2_r()
 @endif
 */
void ictrunc2_c  (cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1, int digits)
{
  irtrunc2_r (C_R(y0),C_R(y1),C_R(x0),C_R(x1),digits);
  irtrunc2_r (C_I(y0),C_I(y1),C_I(x0),C_I(x1),digits);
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
 icneg_c(y0, y1, x0, x1);
 @endcode
 @see irneg_r()
 @else
 @brief 符号反転 `-x`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icneg_c(y0, y1, x0, x1);
 @endcode
 @see irneg_r()
 @endif
 */
void icneg_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  irneg_r(C_R(y0),C_R(y1),C_R(x0),C_R(x1));
  irneg_r(C_I(y0),C_I(y1),C_I(x0),C_I(x1));
}

/**
 @if en
 @brief Symmetric bounds around zero.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icpm(y0, y1, x);
 @endcode
 @see irpm()
 @else
 @brief ゼロを中心とする対称区間。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icpm(y0, y1, x);
 @endcode
 @see irpm()
 @endif
 */
void icpm(cmulti *y0, cmulti *y1, cmulti *x)
{
  irpm(C_R(y0),C_R(y1),C_R(x));
  irpm(C_I(y0),C_I(y1),C_I(x));
}

/**
 @if en
 @brief Interval midpoint `(x0+x1)/2`.
 @param[out] mid Midpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icmid_c(mid, x0, x1);
 @endcode
 @see irmid_r()
 @else
 @brief 区間の中点 `(x0+x1)/2`。
 @param[out] mid 中点。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icmid_c(mid, x0, x1);
 @endcode
 @see irmid_r()
 @endif
 */
void icmid_c(cmulti *mid, cmulti *x0, cmulti *x1)
{
  irmid_r(C_R(mid),C_R(x0),C_R(x1));
  irmid_r(C_I(mid),C_I(x0),C_I(x1));
}

/**
 @if en
 @brief Interval radius `(x1-x0)/2`.
 @param[out] rad Radius.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icrad_c(rad, x0, x1);
 @endcode
 @see irrad_r()
 @else
 @brief 区間の半径 `(x1-x0)/2`。
 @param[out] rad 半径。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icrad_c(rad, x0, x1);
 @endcode
 @see irrad_r()
 @endif
 */
void icrad_c(cmulti *rad, cmulti *x0, cmulti *x1)
{
  irrad_r(C_R(rad),C_R(x0),C_R(x1));
  irrad_r(C_I(rad),C_I(x0),C_I(x1));
}

/**
 @if en
 @brief Midpoint and radius.
 @param[out] mid Midpoint.
 @param[out] rad Radius.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icmr(mid, rad, x0, x1);
 @endcode
 @see irmr()
 @else
 @brief 中点と半径。
 @param[out] mid 中点。
 @param[out] rad 半径。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icmr(mid, rad, x0, x1);
 @endcode
 @see irmr()
 @endif
 */
void icmr(cmulti *mid, cmulti *rad, cmulti *x0, cmulti *x1)
{
  irmr(C_R(mid),C_R(rad),C_R(x0),C_R(x1));
  irmr(C_I(mid),C_I(rad),C_I(x0),C_I(x1));
}

/**
 @if en
 @brief Interval magnitude.
 @param[out] mag Result storage.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 irmag_c(mag, x0, x1);
 @endcode
 @see rallocate_prec(), cget_prec(), irabs_c()
 @else
 @brief 区間の絶対値の上限。
 @param[out] mag 結果の格納先。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irmag_c(mag, x0, x1);
 @endcode
 @see rallocate_prec(), cget_prec(), irabs_c()
 @endif
 */
void irmag_c(rmulti *mag, cmulti *x0, cmulti *x1)
{
  rmulti *mig=NULL;
  mig=rallocate_prec(cget_prec(x0));
  irabs_c(mig,mag,x0,x1);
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
 irmig_c(mig, x0, x1);
 @endcode
 @see rallocate_prec(), cget_prec(), irabs_c()
 @else
 @brief 区間の絶対値の下限。
 @param[out] mig 結果の格納先。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irmig_c(mig, x0, x1);
 @endcode
 @see rallocate_prec(), cget_prec(), irabs_c()
 @endif
 */
void irmig_c(rmulti *mig, cmulti *x0, cmulti *x1)
{
  rmulti *mag=NULL;
  mag=rallocate_prec(cget_prec(x1));
  irabs_c(mig,mag,x0,x1);
  RF(mag);
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icinv_c(z0, z1, x0, x1);
 @endcode
 @see cget_prec(), irabs2_c(), icconj_c(), icdiv_cr(), icset_c()
 @else
 @brief 逆数 `1/x`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icinv_c(z0, z1, x0, x1);
 @endcode
 @see cget_prec(), irabs2_c(), icconj_c(), icdiv_cr(), icset_c()
 @endif
 */
void icinv_c(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1)
{
  int prec;
  rmulti *den0=NULL,*den1=NULL;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  RA(den0,prec); RA(den1,prec); CA(a0,prec); CA(a1,prec);
  irabs2_c(den0,den1,x0,x1);         // den=|x|^2
  icconj_c(a0,a1,x0,x1);             // z=conj(x)
  icdiv_cr(a0,a1,a0,a1,den0,den1); // z/=den
  icset_c(z0,z1,a0,a1);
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
 irabs2_c(y0, y1, x0, x1);
 @endcode
 @see irmul_rr(), iradd_mul_rr()
 @else
 @brief 絶対値の二乗 `|x|²`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irabs2_c(y0, y1, x0, x1);
 @endcode
 @see irmul_rr(), iradd_mul_rr()
 @endif
 */
void irabs2_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1)
{
  irmul_rr    (y0,y1,C_R(x0),C_R(x1),C_R(x0),C_R(x1)); // y=x.r*x.r
  iradd_mul_rr(y0,y1,C_I(x0),C_I(x1),C_I(x0),C_I(x1)); // y+=x.i*x.i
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
 iradd_abs2_c(y0, y1, x0, x1);
 @endcode
 @see rget_prec(), irabs2_c(), iradd_rr()
 @else
 @brief 絶対値の二乗の加算 `y + |x|²`。
 @param[in,out] y0 更新対象。
 @param[in,out] y1 更新対象。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 iradd_abs2_c(y0, y1, x0, x1);
 @endcode
 @see rget_prec(), irabs2_c(), iradd_rr()
 @endif
 */
void iradd_abs2_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1)
{
  int prec;
  rmulti *a0=NULL,*a1=NULL;
  prec=MAX2(rget_prec(y0),rget_prec(y1));
  RA(a0,prec); RA(a1,prec);
  irabs2_c(a0,a1,x0,x1);       // a=abs(x)^2
  iradd_rr(y0,y1,y0,y1,a0,a1); // y=y+a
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
 irabs_c(y0, y1, x0, x1);
 @endcode
 @see cis_nan(), gt_rr(), rset_nan(), cget_prec(), irabs_r()
 @else
 @brief 絶対値 `|x|`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 irabs_c(y0, y1, x0, x1);
 @endcode
 @see cis_nan(), gt_rr(), rset_nan(), cget_prec(), irabs_r()
 @endif
 */
void irabs_c(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  if(cis_nan(x0) || cis_nan(x1) || gt_rr(C_R(x0),C_R(x1)) || gt_rr(C_I(x0),C_I(x1))){ rset_nan(y0); rset_nan(y1); return; }
  prec=MAX2(cget_prec(x0),cget_prec(x1));
  CA(a0,prec); CA(a1,prec);
  irabs_r(C_R(a0),C_R(a1),C_R(x0),C_R(x1));
  irabs_r(C_I(a0),C_I(a1),C_I(x0),C_I(x1));
  irabs2_c(y0,y1,a0,a1);
  irsqrt_r(y0,y1,y0,y1);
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
 irabs_c_ws(y0, y1, x0, x1, n_cws, cws);
 @endcode
 @see cis_nan(), rset_nan(), irabs_r(), irabs2_c(), irsqrt_r()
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
 irabs_c_ws(y0, y1, x0, x1, n_cws, cws);
 @endcode
 @see cis_nan(), rset_nan(), irabs_r(), irabs2_c(), irsqrt_r()
 @endif
 */
void irabs_c_ws(rmulti *y0, rmulti *y1, cmulti *x0, cmulti *x1, int n_cws, cmulti **cws)
{
  if(n_cws<2){ ERROR_EXIT("Error `n_cws=%d<2' in icabs_ws().\n",n_cws); }
  if(cis_nan(x0) || cis_nan(x1)){ rset_nan(y0); rset_nan(y1); return; }
  irabs_r(C_R(cws[0]),C_R(cws[1]),C_R(x0),C_R(x1));
  irabs_r(C_I(cws[0]),C_I(cws[1]),C_I(x0),C_I(x1));
  irabs2_c(y0,y1,cws[0],cws[1]);
  irsqrt_r(y0,y1,y0,y1);
}


/** @} */

//////////////////////////////////////////////////////////////

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate the predicate `(cis_nan(x0)||cis_nan(x1))`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = icis_nan(x0, x1);
 @endcode
 @see cis_nan()
 @else
 @brief 条件判定 `(cis_nan(x0)||cis_nan(x1))`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = icis_nan(x0, x1);
 @endcode
 @see cis_nan()
 @endif
 */
int icis_nan(cmulti *x0, cmulti *x1)
{
    return (cis_nan(x0) || cis_nan(x1));
}

/**
 @if en
 @brief Evaluate the predicate `(cis_inf(x0)||cis_inf(x1))`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = icis_inf(x0, x1);
 @endcode
 @see cis_inf()
 @else
 @brief 条件判定 `(cis_inf(x0)||cis_inf(x1))`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = icis_inf(x0, x1);
 @endcode
 @see cis_inf()
 @endif
 */
int icis_inf(cmulti *x0, cmulti *x1)
{
    return (cis_inf(x0) || cis_inf(x1));
}

/**
 @if en
 @brief Evaluate the predicate `(cis_number(x0)&&cis_number(x1))`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = icis_number(x0, x1);
 @endcode
 @see cis_number()
 @else
 @brief 条件判定 `(cis_number(x0)&&cis_number(x1))`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = icis_number(x0, x1);
 @endcode
 @see cis_number()
 @endif
 */
int icis_number(cmulti *x0, cmulti *x1)
{
    return (cis_number(x0) && cis_number(x1));
}

/**
 @if en
 @brief Evaluate the predicate `icis_number(x0,x1)`.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = icis_finite(x0, x1);
 @endcode
 @see icmulti.c
 @else
 @brief 条件判定 `icis_number(x0,x1)`。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = icis_finite(x0, x1);
 @endcode
 @see icmulti.c
 @endif
 */
int icis_finite(cmulti *x0, cmulti *x1)
{
  return icis_number(x0,x1);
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
 icadd_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rr()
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
 icadd_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rr()
 @endif
 */
void icadd_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  iradd_rr(C_R(z0),C_R(z1),C_R(x0),C_R(x1),C_R(y0),C_R(y1)); // z.r=x.r+y.r
  iradd_rr(C_I(z0),C_I(z1),C_I(x0),C_I(x1),C_I(y0),C_I(y1)); // z.i=x.i+y.i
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
 icadd_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rr(), irset_r()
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
 icadd_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rr(), irset_r()
 @endif
 */
void icadd_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1)
{
  iradd_rr(C_R(z0),C_R(z1),C_R(x0),C_R(x1),y0,y1); // z.r=x.r+y.r
  irset_r(C_I(z0),C_I(z1),C_I(x0),C_I(x1));       // z.i=x.i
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
 icadd_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rr(), irset_r()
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
 icadd_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rr(), irset_r()
 @endif
 */
void icadd_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1)
{
  iradd_rr(C_R(z0),C_R(z1),x0,x1,C_R(y0),C_R(y1)); // z.r=x.r+y.r
  irset_r(C_I(z0),C_I(z1),      C_I(y0),C_I(y1)); // z.i=    y.i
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
 icadd_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rd()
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
 icadd_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rd()
 @endif
 */
void icadd_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1)
{
  iradd_rd(C_R(z0),C_R(z1),C_R(x0),C_R(x1),Z_R(y0),Z_R(y1)); // z.r=x.r+y.r
  iradd_rd(C_I(z0),C_I(z1),C_I(x0),C_I(x1),Z_I(y0),Z_I(y1)); // z.i=x.i+y.i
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
 icadd_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_dr()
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
 icadd_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_dr()
 @endif
 */
void icadd_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1)
{
  iradd_dr(C_R(z0),C_R(z1),Z_R(x0),Z_R(x1),C_R(y0),C_R(y1)); // z.r=x.r+y.r
  iradd_dr(C_I(z0),C_I(z1),Z_I(x0),Z_I(x1),C_I(y0),C_I(y1)); // z.i=x.i+y.i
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
 icadd_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rd(), irset_r()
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
 icadd_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rd(), irset_r()
 @endif
 */
void icadd_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1)
{
  iradd_rd(C_R(z0),C_R(z1),C_R(x0),C_R(x1),y0,y1); // z.r=x.r+y.r
  irset_r(C_I(z0),C_I(z1),C_I(x0),C_I(x1));       // z.i=x.i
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
 icadd_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_dr(), irset_r()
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
 icadd_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_dr(), irset_r()
 @endif
 */
void icadd_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1)
{
  iradd_dr(C_R(z0),C_R(z1),x0,x1,C_R(y0),C_R(y1)); // z.r=x.r+y.r
  irset_r(C_I(z0),C_I(z1),      C_I(y0),C_I(y1)); // z.i=    y.i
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
 icadd_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rd(), irset_d()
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
 icadd_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rd(), irset_d()
 @endif
 */
void icadd_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1)
{
  iradd_rd(C_R(z0),C_R(z1),x0,x1,Z_R(y0),Z_R(y1)); // z.r=x+y.r
  irset_d(C_I(z0),C_I(z1),      Z_I(y0),Z_I(y1)); // z.i=  y.i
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
 icadd_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_dr(), irset_d()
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
 icadd_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_dr(), irset_d()
 @endif
 */
void icadd_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1)
{
  iradd_dr(C_R(z0),C_R(z1),Z_R(x0),Z_R(x1),y0,y1); // z.r=x.r+y
  irset_d(C_I(z0),C_I(z1),Z_I(x0),Z_I(x1));       // z.i=x.i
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
 icsub_cc_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see irsub_rr_ws()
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
 icsub_cc_ws(z0, z1, x0, x1, y0, y1, n_rws, rws);
 @endcode
 @see irsub_rr_ws()
 @endif
 */
void icsub_cc_ws(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1, int n_rws, rmulti **rws)
{
  if(n_rws<2){ ERROR_EXIT("Error `n_rws=%d<2' in icsub__ws().\n",n_rws); }
  irsub_rr_ws(C_R(z0),C_R(z1),C_R(x0),C_R(x1),C_R(y0),C_R(y1),n_rws,rws); // z.r=x.r-y.r
  irsub_rr_ws(C_I(z0),C_I(z1),C_I(x0),C_I(x1),C_I(y0),C_I(y1),n_rws,rws); // z.i=x.i-y.i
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
 icsub_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr()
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
 icsub_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr()
 @endif
 */
void icsub_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  irsub_rr(C_R(z0),C_R(z1),C_R(x0),C_R(x1),C_R(y0),C_R(y1)); // z.r=x.r-y.r
  irsub_rr(C_I(z0),C_I(z1),C_I(x0),C_I(x1),C_I(y0),C_I(y1)); // z.i=x.i-y.i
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
 icsub_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr(), irset_r()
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
 icsub_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr(), irset_r()
 @endif
 */
void icsub_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1)
{
  irsub_rr(C_R(z0),C_R(z1),C_R(x0),C_R(x1),y0,y1); // z.r=x.r-y.r
  irset_r(C_I(z0),C_I(z1),C_I(x0),C_I(x1));       // z.i=x.i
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
 icsub_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr(), irneg_r()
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
 icsub_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr(), irneg_r()
 @endif
 */
void icsub_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1)
{
  irsub_rr(C_R(z0),C_R(z1),x0,x1,C_R(y0),C_R(y1)); // z.r=x.r-y.r
  irneg_r  (C_I(z0),C_I(z1),      C_I(y0),C_I(y1)); // z.i=   -y.i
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
 icsub_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rd()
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
 icsub_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rd()
 @endif
 */
void icsub_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1)
{
  irsub_rd(C_R(z0),C_R(z1),C_R(x0),C_R(x1),Z_R(y0),Z_R(y1)); // z.r=x.r-y.r
  irsub_rd(C_I(z0),C_I(z1),C_I(x0),C_I(x1),Z_I(y0),Z_I(y1)); // z.i=x.i-y.i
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
 icsub_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_dr()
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
 icsub_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_dr()
 @endif
 */
void icsub_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1)
{
  irsub_dr(C_R(z0),C_R(z1),Z_R(x0),Z_R(x1),C_R(y0),C_R(y1)); // z.r=x.r-y.r
  irsub_dr(C_I(z0),C_I(z1),Z_I(x0),Z_I(x1),C_I(y0),C_I(y1)); // z.i=x.i-y.i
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
 icsub_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rd(), irset_r()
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
 icsub_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rd(), irset_r()
 @endif
 */
void icsub_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1)
{
  irsub_rd(C_R(z0),C_R(z1),C_R(x0),C_R(x1),y0,y1); // z.r=x.r-y
  irset_r(C_I(z0),C_I(z1),C_I(x0),C_I(x1));       // z.i=x.i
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
 icsub_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_dr(), irneg_r()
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
 icsub_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_dr(), irneg_r()
 @endif
 */
void icsub_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1)
{
  irsub_dr(C_R(z0),C_R(z1),x0,x1,C_R(y0),C_R(y1)); // z.r=x.r-y.r
  irneg_r  (C_I(z0),C_I(z1),      C_I(y0),C_I(y1)); // z.i=   -y.i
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
 icsub_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rd(), irset_d()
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
 icsub_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rd(), irset_d()
 @endif
 */
void icsub_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1)
{
  irsub_rd(C_R(z0),C_R(z1),x0,x1, Z_R(y0), Z_R(y1)); // z.r=x-y.r
  irset_d(C_I(z0),C_I(z1),      -Z_I(y0),-Z_I(y1)); // z.i= -y.i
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
 icsub_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_dr(), irset_d()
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
 icsub_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_dr(), irset_d()
 @endif
 */
void icsub_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1)
{
  irsub_dr(C_R(z0),C_R(z1),Z_R(x0),Z_R(x1),y0,y1); // z.r=x.r-y
  irset_d(C_I(z0),C_I(z1),Z_I(x0),Z_I(x1));       // z.i=x.i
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
 icmul_cc_ws(z0, z1, x0, x1, y0, y1, n_rws, rws, n_cws, cws);
 @endcode
 @see irmul_rr_ws(), irsub_mul_rr_ws(), iradd_mul_rr_ws(), icset_c()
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
 icmul_cc_ws(z0, z1, x0, x1, y0, y1, n_rws, rws, n_cws, cws);
 @endcode
 @see irmul_rr_ws(), irsub_mul_rr_ws(), iradd_mul_rr_ws(), icset_c()
 @endif
 */
void icmul_cc_ws(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1, int n_rws, rmulti **rws, int n_cws, cmulti **cws)
{
  if(n_rws<8){ ERROR_EXIT("Error `n_rws=%d<8' in icmul_ws().\n",n_rws); }
  if(n_cws<2){ ERROR_EXIT("Error `n_cws=%d<2' in icmul_ws().\n",n_cws); }
  irmul_rr_ws  (C_R(cws[0]),C_R(cws[1]),C_R(x0),C_R(x1),C_R(y0),C_R(y1),n_rws-2,rws+2); // z.r =x.r*y.r
  irsub_mul_rr_ws(C_R(cws[0]),C_R(cws[1]),C_I(x0),C_I(x1),C_I(y0),C_I(y1),n_rws-2,rws+2); // z.r-=x.i*y.i
  irmul_rr_ws  (C_I(cws[0]),C_I(cws[1]),C_I(x0),C_I(x1),C_R(y0),C_R(y1),n_rws-2,rws+2); // z.i =x.i*y.r
  iradd_mul_rr_ws(C_I(cws[0]),C_I(cws[1]),C_R(x0),C_R(x1),C_I(y0),C_I(y1),n_rws-2,rws+2); // z.i+=x.r*y.i
  icset_c(z0,z1,cws[0],cws[1]);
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
 icmul_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irmul_rr(), irsub_mul_rr(), iradd_mul_rr(), icset_c()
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
 icmul_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irmul_rr(), irsub_mul_rr(), iradd_mul_rr(), icset_c()
 @endif
 */
void icmul_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  irmul_rr  (C_R(a0),C_R(a1),C_R(x0),C_R(x1),C_R(y0),C_R(y1)); // z.r =x.r*y.r
  irsub_mul_rr(C_R(a0),C_R(a1),C_I(x0),C_I(x1),C_I(y0),C_I(y1)); // z.r-=x.i*y.i
  irmul_rr  (C_I(a0),C_I(a1),C_I(x0),C_I(x1),C_R(y0),C_R(y1)); // z.i =x.i*y.r
  iradd_mul_rr(C_I(a0),C_I(a1),C_R(x0),C_R(x1),C_I(y0),C_I(y1)); // z.i+=x.r*y.i
  icset_c(z0,z1,a0,a1);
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
 icmul_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irmul_rr(), icset_c()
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
 icmul_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irmul_rr(), icset_c()
 @endif
 */
void icmul_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  irmul_rr(C_R(a0),C_R(a1),C_R(x0),C_R(x1),y0,y1); // z.r =x.r*y.r
  irmul_rr(C_I(a0),C_I(a1),C_I(x0),C_I(x1),y0,y1); // z.i =x.i*y.r
  icset_c(z0,z1,a0,a1);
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
 icmul_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irmul_rr(), icset_c()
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
 icmul_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irmul_rr(), icset_c()
 @endif
 */
void icmul_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  irmul_rr(C_R(a0),C_R(a1),x0,x1,C_R(y0),C_R(y1)); // z.r =x.r*y.r
  irmul_rr(C_I(a0),C_I(a1),x0,x1,C_I(y0),C_I(y1)); // z.i =x.r*y.i
  icset_c(z0,z1,a0,a1);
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
 icmul_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icmul_cc()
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
 icmul_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icmul_cc()
 @endif
 */
void icmul_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icset_z(a0,a1,y0,y1);
  icmul_cc(z0,z1,x0,x1,a0,a1);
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
 icmul_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icmul_cc()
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
 icmul_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icmul_cc()
 @endif
 */
void icmul_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icset_z(a0,a1,x0,x1);
  icmul_cc(z0,z1,a0,a1,y0,y1);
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
 icmul_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irset_d(), icmul_cr()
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
 icmul_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irset_d(), icmul_cr()
 @endif
 */
void icmul_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1)
{
  int prec;
  rmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  RA(a0,prec); RA(a1,prec);
  irset_d(a0,a1,y0,y1);
  icmul_cr(z0,z1,x0,x1,a0,a1);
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
 icmul_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irset_d(), icmul_rc()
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
 icmul_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irset_d(), icmul_rc()
 @endif
 */
void icmul_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1)
{
  int prec;
  rmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  RA(a0,prec); RA(a1,prec);
  irset_d(a0,a1,x0,x1);
  icmul_rc(z0,z1,a0,a1,y0,y1);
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
 icmul_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icmul_rc()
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
 icmul_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icmul_rc()
 @endif
 */
void icmul_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icset_z(a0,a1,y0,y1);
  icmul_rc(z0,z1,x0,x1,a0,a1);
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
 icmul_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icmul_cr()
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
 icmul_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icmul_cr()
 @endif
 */
void icmul_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icset_z(a0,a1,x0,x1);
  icmul_cr(z0,z1,a0,a1,y0,y1);
  CF(a0); CF(a1);
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icdiv_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irabs2_c(), icdot_cc(), icdiv_cr(), icset_c()
 @else
 @brief 商 `x / y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icdiv_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irabs2_c(), icdot_cc(), icdiv_cr(), icset_c()
 @endif
 */
void icdiv_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  rmulti *den0=NULL,*den1=NULL;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  RA(den0,prec); RA(den1,prec); CA(a0,prec); CA(a1,prec);
  irabs2_c(den0,den1,y0,y1);        // den=|y|^2
  icdot_cc(a0,a1,y0,y1,x0,x1);       // z=conj(y)*x
  icdiv_cr(a0,a1,a0,a1,den0,den1); // z/=den
  icset_c(z0,z1,a0,a1);
  RF(den0); RF(den1); CF(a0); CF(a1);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icdiv_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rr()
 @else
 @brief 商 `x / y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icdiv_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rr()
 @endif
 */
void icdiv_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1)
{
  irdiv_rr(C_R(z0),C_R(z1),C_R(x0),C_R(x1),y0,y1);
  irdiv_rr(C_I(z0),C_I(z1),C_I(x0),C_I(x1),y0,y1);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icdiv_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irabs2_c(), irmul_rr(), icconj_c(), icdiv_cr()
 @else
 @brief 商 `x / y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icdiv_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irabs2_c(), irmul_rr(), icconj_c(), icdiv_cr()
 @endif
 */
void icdiv_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  rmulti *den0=NULL,*den1=NULL;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  RA(den0,prec); RA(den1,prec); CA(a0,prec); CA(a1,prec);
  irabs2_c(den0,den1,y0,y1);                         // den=|y|^2
  irmul_rr(C_R(a0),C_R(a1),C_R(y0),C_R(y1),x0,x1);  // z.r =x.r*y.r
  irmul_rr(C_I(a0),C_I(a1),C_I(y0),C_I(y1),x0,x1);  // z.i =x.i*y.r
  icconj_c(a0,a1,a0,a1);                             // z=-(x.r*y.r+i*x.i*y.r)
  icdiv_cr(a0,a1,a0,a1,den0,den1);                  // z=-(x.r*y.r+i*x.i*y.r)/den
  icset_c(z0,z1,a0,a1);
  RF(den0); RF(den1); CF(a0); CF(a1);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 icdiv_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icdiv_cc()
 @else
 @brief 商 `x / y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 icdiv_cz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icdiv_cc()
 @endif
 */
void icdiv_cz(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icset_z(a0,a1,y0,y1);
  icdiv_cc(z0,z1,x0,x1,a0,a1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 icdiv_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icdiv_cc()
 @else
 @brief 商 `x / y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 icdiv_zc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icdiv_cc()
 @endif
 */
void icdiv_zc(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icset_z(a0,a1,x0,x1);
  icdiv_cc(z0,z1,a0,a1,y0,y1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 icdiv_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irset_d(), icdiv_cr()
 @else
 @brief 商 `x / y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 icdiv_cd(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irset_d(), icdiv_cr()
 @endif
 */
void icdiv_cd(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, double y0, double y1)
{
  int prec;
  rmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  RA(a0,prec); RA(a1,prec);
  irset_d(a0,a1,y0,y1);
  icdiv_cr(z0,z1,x0,x1,a0,a1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 icdiv_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irset_d(), icdiv_rc()
 @else
 @brief 商 `x / y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 icdiv_dc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irset_d(), icdiv_rc()
 @endif
 */
void icdiv_dc(cmulti *z0, cmulti *z1, double x0, double x1, cmulti *y0, cmulti *y1)
{
  int prec;
  rmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  RA(a0,prec); RA(a1,prec);
  irset_d(a0,a1,x0,x1);
  icdiv_rc(z0,z1,a0,a1,y0,y1);
  RF(a0); RF(a1);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 icdiv_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icdiv_rc()
 @else
 @brief 商 `x / y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 icdiv_rz(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icdiv_rc()
 @endif
 */
void icdiv_rz(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icset_z(a0,a1,y0,y1);
  icdiv_rc(z0,z1,x0,x1,a0,a1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 icdiv_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icdiv_cr()
 @else
 @brief 商 `x / y`。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 icdiv_zr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icset_z(), icdiv_cr()
 @endif
 */
void icdiv_zr(cmulti *z0, cmulti *z1, dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icset_z(a0,a1,x0,x1);
  icdiv_cr(z0,z1,a0,a1,y0,y1);
  CF(a0); CF(a1);
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Select the larger operand.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icmax2_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see ge_icc(), icset_c()
 @else
 @brief 大きい方の選択。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icmax2_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see ge_icc(), icset_c()
 @endif
 */
void icmax2_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  if(ge_icc(x0,x1,y0,y1)){ icset_c(z0,z1,x0,x1); }
  else                   { icset_c(z0,z1,y0,y1); }
}

/**
 @if en
 @brief Select the smaller operand.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icmin2_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see le_icc(), icset_c()
 @else
 @brief 小さい方の選択。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icmin2_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see le_icc(), icset_c()
 @endif
 */
void icmin2_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  if(le_icc(x0,x1,y0,y1)){ icset_c(z0,z1,x0,x1); }
  else                   { icset_c(z0,z1,y0,y1); }
}

////////////////////////////////////////////////////////////

/**
 @if en
 @brief Expand bounds by y.
 @param[out] z0 Lower endpoint.
 @param[out] z1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icadd_pm_cc(z0, z1, x0, x1, y);
 @endcode
 @see iradd_pm_rr()
 @else
 @brief y による両端の拡張。
 @param[out] z0 下端。
 @param[out] z1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icadd_pm_cc(z0, z1, x0, x1, y);
 @endcode
 @see iradd_pm_rr()
 @endif
 */
void icadd_pm_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y)
{
  iradd_pm_rr(C_R(z0),C_R(z1),C_R(x0),C_R(x1),C_R(y)); // z.r=x.r+y.r
  iradd_pm_rr(C_I(z0),C_I(z1),C_I(x0),C_I(x1),C_I(y)); // z.i=x.i+y.i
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
 icadd_mul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icmul_cc(), icadd_cc()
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
 icadd_mul_rr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icmul_cc(), icadd_cc()
 @endif
 */
void icadd_mul_rr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icmul_cc(a0,a1,x0,x1,y0,y1); // a=x*y
  icadd_cc(z0,z1,z0,z1,a0,a1); // z=z+x*y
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
 icadd_mul_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icmul_rc(), icadd_cc()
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
 icadd_mul_rc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icmul_rc(), icadd_cc()
 @endif
 */
void icadd_mul_rc(cmulti *z0, cmulti *z1, rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icmul_rc(a0,a1,x0,x1,y0,y1); // a=x*y
  icadd_cc(z0,z1,z0,z1,a0,a1);    // z=z+x*y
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
 icadd_mul_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icmul_cr(), icadd_cc()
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
 icadd_mul_cr(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icmul_cr(), icadd_cc()
 @endif
 */
void icadd_mul_cr(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icmul_cr(a0,a1,x0,x1,y0,y1); // a=x*y
  icadd_cc(z0,z1,z0,z1,a0,a1);    // z=z+x*y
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
 icsub_mul_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icmul_cc(), icsub_cc()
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
 icsub_mul_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icmul_cc(), icsub_cc()
 @endif
 */
void icsub_mul_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icmul_cc(a0,a1,x0,x1,y0,y1); // a=x*y
  icsub_cc(z0,z1,z0,z1,a0,a1); // z=z-x*y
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
 icsub_mul_cc_ws(z0, z1, x0, x1, y0, y1, n_rws, rws, n_cws, cws);
 @endcode
 @see icmul_cc_ws(), icsub_cc_ws()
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
 icsub_mul_cc_ws(z0, z1, x0, x1, y0, y1, n_rws, rws, n_cws, cws);
 @endcode
 @see icmul_cc_ws(), icsub_cc_ws()
 @endif
 */
void icsub_mul_cc_ws(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1, int n_rws, rmulti **rws, int n_cws, cmulti **cws)
{
  if(n_rws<8){ ERROR_EXIT("Error `n_rws=%d<8' in icsub_mul_ws().\n",n_rws); }
  if(n_cws<4){ ERROR_EXIT("Error `n_cws=%d<4' in icsub_mul_ws().\n",n_cws); }
  icmul_cc_ws(cws[0],cws[1],x0,x1,y0,y1,n_rws,rws,n_cws-2,cws+2); // a=x*y
  icsub_cc_ws(z0,z1,z0,z1,cws[0],cws[1],n_rws,rws);               // z=z-x*y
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
 icdot_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irmul_rr(), iradd_mul_rr(), irsub_mul_rr(), icset_c()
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
 icdot_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), irmul_rr(), iradd_mul_rr(), irsub_mul_rr(), icset_c()
 @endif
 */
void icdot_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  irmul_rr    (C_R(a0),C_R(a1),C_R(x0),C_R(x1),C_R(y0),C_R(y1));  // z.r =x.r*y.r
  iradd_mul_rr(C_R(a0),C_R(a1),C_I(x0),C_I(x1),C_I(y0),C_I(y1));  // z.r+=x.i*y.i
  irmul_rr    (C_I(a0),C_I(a1),C_R(x0),C_R(x1),C_I(y0),C_I(y1));  // z.i =x.r*y.i
  irsub_mul_rr(C_I(a0),C_I(a1),C_I(x0),C_I(x1),C_R(y0),C_R(y1));  // z.i-=x.i*y.r
  icset_c(z0,z1,a0,a1);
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
 icadd_dot_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icdot_cc(), icadd_cc()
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
 icadd_dot_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icdot_cc(), icadd_cc()
 @endif
 */
void icadd_dot_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icdot_cc(a0,a1,x0,x1,y0,y1); // a=conj(x)*y
  icadd_cc(z0,z1,z0,z1,a0,a1); // z=z+x*y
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
 icsub_dot_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icdot_cc(), icsub_cc()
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
 icsub_dot_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see cget_prec(), icdot_cc(), icsub_cc()
 @endif
 */
void icsub_dot_cc(cmulti *z0, cmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=MAX2(cget_prec(z0),cget_prec(z1));
  CA(a0,prec); CA(a1,prec);
  icdot_cc(a0,a1,x0,x1,y0,y1); // a=conj(x)*y
  icsub_cc(z0,z1,z0,z1,a0,a1); // z=z-x*y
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
 irabs_sub_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cc(), irabs_c()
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
 irabs_sub_cc(z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cc(), irabs_c()
 @endif
 */
void irabs_sub_cc(rmulti *z0, rmulti *z1, cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  cmulti *a0=NULL,*a1=NULL;
  CAr(a0,z0); CAr(a1,z1);
  icsub_cc(a0,a1,x0,x1,y0,y1);
  irabs_c(z0,z1,a0,a1);
  CF(a0); CF(a1);
}

/**
 @if en
 @brief Power `x^n`.
 @param[out] y0 Lower endpoint.
 @param[out] y1 Upper endpoint.
 @param[in] x0 Lower endpoint of x.
 @param[in] x1 Upper endpoint of x.
 @param[in] n Integer exponent or shift count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 icpow_c(y0, y1, x0, x1, n);
 @endcode
 @see cget_prec(), icset_d(), icset_c(), icmul_cc(), icinv_c()
 @else
 @brief べき乗 `x^n`。
 @param[out] y0 下端。
 @param[out] y1 上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @param[in] n 整数指数またはシフト数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 icpow_c(y0, y1, x0, x1, n);
 @endcode
 @see cget_prec(), icset_d(), icset_c(), icmul_cc(), icinv_c()
 @endif
 */
void icpow_c(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1, int n)
{
  cmulti *a0=NULL,*a1=NULL;
  int prec;
  long i;
  prec=MAX2(cget_prec(y0),cget_prec(y1));
  CA(a0,prec); CA(a1,prec);
  if(n==0){ icset_d(a0,a1,1,1); }
  else if(n>0){
    icset_c(a0,a1,x0,x1);
    for(i=1; i<n; i++){ icmul_cc(a0,a1,a0,a1,x0,x1); }
  }else if(n<0){
    icset_c(a0,a1,x0,x1);
    for(i=1; i<(-n); i++){ icmul_cc(a0,a1,a0,a1,x0,x1); }
    icinv_c(a0,a1,a0,a1);
  }
  icset_c(y0,y1,a0,a1);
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
 @return Test rectangular containment of Y in X (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = ic_in_ic(y0, y1, x0, x1);
 @endcode
 @see ir_in_ir()
 @else
 @brief 複素長方形 Y の X への包含判定。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] x0 x の下端。
 @param[in] x1 x の上端。
 @return 複素長方形 Y の X への包含判定（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = ic_in_ic(y0, y1, x0, x1);
 @endcode
 @see ir_in_ir()
 @endif
 */
int ic_in_ic(cmulti *y0, cmulti *y1, cmulti *x0, cmulti *x1)
{
  return (ir_in_ir(C_R(y0),C_R(y1),C_R(x0),C_R(x1)) && ir_in_ir(C_I(y0),C_I(y1),C_I(x0),C_I(x1)));
}

/**
 @if en
 @brief Test containment in the symmetric rectangle of x.
 @param[in] y0 Lower endpoint of y.
 @param[in] y1 Upper endpoint of y.
 @param[in] x Input value.
 @return Test containment in the symmetric rectangle of x (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Supply ordered bounds in each component.
 @code{.c}
 int result = ic_in_icpm(y0, y1, x);
 @endcode
 @see ir_in_irpm()
 @else
 @brief x の対称長方形への包含判定。
 @param[in] y0 y の下端。
 @param[in] y1 y の上端。
 @param[in] x 入力値。
 @return x の対称長方形への包含判定（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 各成分の入力は下端を上端以下にする。
 @code{.c}
 int result = ic_in_icpm(y0, y1, x);
 @endcode
 @see ir_in_irpm()
 @endif
 */
int ic_in_icpm(cmulti *y0, cmulti *y1, cmulti *x)
{
  return (ir_in_irpm(C_R(y0),C_R(y1),C_R(x)) && ir_in_irpm(C_I(y0),C_I(y1),C_I(x)));
}

/**
 @if en
 @brief Compare interval operands via cmp_cc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return The integer returned by cmp_cc().
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 cmp_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_cc()
 @else
 @brief cmp_cc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return cmp_cc() が返した整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 cmp_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_cc()
 @endif
 */
int cmp_icc(cmulti *x0, cmulti *x1, cmulti *y0, cmulti *y1)
{
  int p0,p1,p,value;
  cmulti *mx=NULL,*my=NULL;
  p0=cget_prec(x0); p1=cget_prec(x1); p=MAX2(p0,p1); CA(mx,p);
  p0=cget_prec(y0); p1=cget_prec(y1); p=MAX2(p0,p1); CA(my,p);
  icmid_c(mx,x0,x1);
  icmid_c(my,y0,y1);
  value=cmp_cc(mx,my);
  CF(mx); CF(my);
  return value;
}

/**
 @if en
 @brief Compare interval operands via cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return The integer returned by cmp_icc().
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 cmp_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return cmp_icc() が返した整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 cmp_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int cmp_icz(cmulti *x0, cmulti *x1, dcomplex y0, dcomplex y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL;
  CA(a0,cget_prec(x0)); CA(a1,cget_prec(x1));
  icset_z(a0,a1,y0,y1);
  value=cmp_icc(x0,x1,a0,a1);
  CF(a0); CF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return The integer returned by cmp_icc().
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 cmp_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return cmp_icc() が返した整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 cmp_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int cmp_izc(dcomplex x0, dcomplex x1, cmulti *y0, cmulti *y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL;
  CA(a0,cget_prec(y0)); CA(a1,cget_prec(y1));
  icset_z(a0,a1,x0,x1);
  value=cmp_icc(a0,a1,y0,y1);
  CF(a0); CF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return The integer returned by cmp_icc().
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 cmp_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return cmp_icc() が返した整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 cmp_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int cmp_icd(cmulti *x0, cmulti *x1, double y0, double y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL;
  CA(a0,cget_prec(x0)); CA(a1,cget_prec(x1));
  icset_d(a0,a1,y0,y1);
  value=cmp_icc(x0,x1,a0,a1);
  CF(a0); CF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return The integer returned by cmp_icc().
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 cmp_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return cmp_icc() が返した整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 cmp_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int cmp_idc(double x0, double x1, cmulti *y0, cmulti *y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL;
  CA(a0,cget_prec(y0)); CA(a1,cget_prec(y1));
  icset_d(a0,a1,x0,x1);
  value=cmp_icc(a0,a1,y0,y1);
  CF(a0); CF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return The integer returned by cmp_icc().
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 cmp_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return cmp_icc() が返した整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 cmp_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int cmp_icr(cmulti *x0, cmulti *x1, rmulti *y0, rmulti *y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL;
  CA(a0,cget_prec(x0)); CA(a1,cget_prec(x1));
  icset_r(a0,a1,y0,y1);
  value=cmp_icc(x0,x1,a0,a1);
  CF(a0); CF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return The integer returned by cmp_icc().
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 cmp_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return cmp_icc() が返した整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 cmp_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int cmp_irc(rmulti *x0, rmulti *x1, cmulti *y0, cmulti *y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL;
  CA(a0,cget_prec(y0)); CA(a1,cget_prec(y1));
  icset_r(a0,a1,x0,x1);
  value=cmp_icc(a0,a1,y0,y1);
  CF(a0); CF(a1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return The integer returned by cmp_icc().
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 cmp_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return cmp_icc() が返した整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 cmp_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int cmp_irz(rmulti *x0, rmulti *x1, dcomplex y0, dcomplex y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL,*b0=NULL,*b1=NULL;
  CA(a0,rget_prec(x0)); CA(a1,rget_prec(x1)); CA(b0,rget_prec(x0)); CA(b1,rget_prec(x1));
  icset_r(a0,a1,x0,x1); icset_z(b0,b1,y0,y1);
  value=cmp_icc(a0,a1,b0,b1);
  CF(a0); CF(a1); CF(b0); CF(b1);
  return value;
}

/**
 @if en
 @brief Compare interval operands via cmp_icc().
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return The integer returned by cmp_icc().
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 cmp_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief cmp_icc() を使って区間を比較する。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return cmp_icc() が返した整数。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 cmp_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int cmp_izr(dcomplex x0, dcomplex x1, rmulti *y0, rmulti *y1)
{
  int value;
  cmulti *a0=NULL,*a1=NULL,*b0=NULL,*b1=NULL;
  CA(a0,rget_prec(y0)); CA(a1,rget_prec(y1)); CA(b0,rget_prec(y0)); CA(b1,rget_prec(y1));
  icset_z(a0,a1,x0,x1); icset_r(b0,b1,y0,y1);
  value=cmp_icc(a0,a1,b0,b1);
  CF(a0); CF(a1); CF(b0); CF(b1);
  return value;
}

/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_icc(x0,x1,y0,y1)==0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_icc(x0,x1,y0,y1)==0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int eq_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!cis_nan(x0) && !cis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_icc(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_icz(x0,x1,y0,y1)==0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icz()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_icz(x0,x1,y0,y1)==0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icz()
 @endif
 */
int eq_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1){ return (!cis_nan(x0) && !cis_nan(x1) && !zis_nan(y0) && !zis_nan(y1) && cmp_icz(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `(!zis_nan(x0)&&!zis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_izc(x0,x1,y0,y1)==0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_izc()
 @else
 @brief 判定式は `(!zis_nan(x0)&&!zis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_izc(x0,x1,y0,y1)==0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_izc()
 @endif
 */
int eq_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1){ return (!zis_nan(x0) && !zis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_izc(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_icr(x0,x1,y0,y1)==0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icr()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_icr(x0,x1,y0,y1)==0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icr()
 @endif
 */
int eq_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!cis_nan(x0) && !cis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_icr(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_irc(x0,x1,y0,y1)==0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_irc()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_irc(x0,x1,y0,y1)==0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_irc()
 @endif
 */
int eq_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!ris_nan(x0) && !ris_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_irc(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_icd(x0,x1,y0,y1)==0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icd()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_icd(x0,x1,y0,y1)==0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icd()
 @endif
 */
int eq_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1){ return (!cis_nan(x0) && !cis_nan(x1) && !dis_nan(y0) && !dis_nan(y1) && cmp_icd(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `(!dis_nan(x0)&&!dis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_idc(x0,x1,y0,y1)==0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_idc()
 @else
 @brief 判定式は `(!dis_nan(x0)&&!dis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_idc(x0,x1,y0,y1)==0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_idc()
 @endif
 */
int eq_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1){ return (!dis_nan(x0) && !dis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_idc(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_irz(x0,x1,y0,y1)==0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_irz()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_irz(x0,x1,y0,y1)==0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_irz()
 @endif
 */
int eq_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1){ return (!ris_nan(x0) && !ris_nan(x1) && !zis_nan(y0) && !zis_nan(y1) && cmp_irz(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `(!zis_nan(x0)&&!zis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_izr(x0,x1,y0,y1)==0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_izr()
 @else
 @brief 判定式は `(!zis_nan(x0)&&!zis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_izr(x0,x1,y0,y1)==0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_izr()
 @endif
 */
int eq_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1){ return (!zis_nan(x0) && !zis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_izr(x0,x1,y0,y1)==0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_icc(x0,x1,y0,y1)!=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_icc(x0,x1,y0,y1)!=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int ne_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!cis_nan(x0) && !cis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_icc(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_icz(x0,x1,y0,y1)!=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icz()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_icz(x0,x1,y0,y1)!=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icz()
 @endif
 */
int ne_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1){ return (!cis_nan(x0) && !cis_nan(x1) && !zis_nan(y0) && !zis_nan(y1) && cmp_icz(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `(!zis_nan(x0)&&!zis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_izc(x0,x1,y0,y1)!=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_izc()
 @else
 @brief 判定式は `(!zis_nan(x0)&&!zis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_izc(x0,x1,y0,y1)!=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_izc()
 @endif
 */
int ne_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1){ return (!zis_nan(x0) && !zis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_izc(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_icr(x0,x1,y0,y1)!=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icr()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_icr(x0,x1,y0,y1)!=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icr()
 @endif
 */
int ne_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!cis_nan(x0) && !cis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_icr(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_irc(x0,x1,y0,y1)!=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_irc()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_irc(x0,x1,y0,y1)!=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_irc()
 @endif
 */
int ne_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!ris_nan(x0) && !ris_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_irc(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_icd(x0,x1,y0,y1)!=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icd()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_icd(x0,x1,y0,y1)!=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icd()
 @endif
 */
int ne_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1){ return (!cis_nan(x0) && !cis_nan(x1) && !dis_nan(y0) && !dis_nan(y1) && cmp_icd(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `(!dis_nan(x0)&&!dis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_idc(x0,x1,y0,y1)!=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_idc()
 @else
 @brief 判定式は `(!dis_nan(x0)&&!dis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_idc(x0,x1,y0,y1)!=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_idc()
 @endif
 */
int ne_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1){ return (!dis_nan(x0) && !dis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_idc(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_irz(x0,x1,y0,y1)!=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_irz()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_irz(x0,x1,y0,y1)!=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_irz()
 @endif
 */
int ne_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1){ return (!ris_nan(x0) && !ris_nan(x1) && !zis_nan(y0) && !zis_nan(y1) && cmp_irz(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `(!zis_nan(x0)&&!zis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_izr(x0,x1,y0,y1)!=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_izr()
 @else
 @brief 判定式は `(!zis_nan(x0)&&!zis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_izr(x0,x1,y0,y1)!=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_izr()
 @endif
 */
int ne_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1){ return (!zis_nan(x0) && !zis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_izr(x0,x1,y0,y1)!=0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_icc(x0,x1,y0,y1)>0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_icc(x0,x1,y0,y1)>0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int gt_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!cis_nan(x0) && !cis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_icc(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_icz(x0,x1,y0,y1)>0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icz()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_icz(x0,x1,y0,y1)>0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icz()
 @endif
 */
int gt_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1){ return (!cis_nan(x0) && !cis_nan(x1) && !zis_nan(y0) && !zis_nan(y1) && cmp_icz(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `(!zis_nan(x0)&&!zis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_izc(x0,x1,y0,y1)>0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_izc()
 @else
 @brief 判定式は `(!zis_nan(x0)&&!zis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_izc(x0,x1,y0,y1)>0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_izc()
 @endif
 */
int gt_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1){ return (!zis_nan(x0) && !zis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_izc(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_icr(x0,x1,y0,y1)>0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icr()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_icr(x0,x1,y0,y1)>0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icr()
 @endif
 */
int gt_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!cis_nan(x0) && !cis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_icr(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_irc(x0,x1,y0,y1)>0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_irc()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_irc(x0,x1,y0,y1)>0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_irc()
 @endif
 */
int gt_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!ris_nan(x0) && !ris_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_irc(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_icd(x0,x1,y0,y1)>0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icd()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_icd(x0,x1,y0,y1)>0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icd()
 @endif
 */
int gt_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1){ return (!cis_nan(x0) && !cis_nan(x1) && !dis_nan(y0) && !dis_nan(y1) && cmp_icd(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `(!dis_nan(x0)&&!dis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_idc(x0,x1,y0,y1)>0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_idc()
 @else
 @brief 判定式は `(!dis_nan(x0)&&!dis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_idc(x0,x1,y0,y1)>0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_idc()
 @endif
 */
int gt_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1){ return (!dis_nan(x0) && !dis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_idc(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_irz(x0,x1,y0,y1)>0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_irz()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_irz(x0,x1,y0,y1)>0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_irz()
 @endif
 */
int gt_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1){ return (!ris_nan(x0) && !ris_nan(x1) && !zis_nan(y0) && !zis_nan(y1) && cmp_irz(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `(!zis_nan(x0)&&!zis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_izr(x0,x1,y0,y1)>0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_izr()
 @else
 @brief 判定式は `(!zis_nan(x0)&&!zis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_izr(x0,x1,y0,y1)>0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_izr()
 @endif
 */
int gt_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1){ return (!zis_nan(x0) && !zis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_izr(x0,x1,y0,y1)>0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_icc(x0,x1,y0,y1)>=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_icc(x0,x1,y0,y1)>=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int ge_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!cis_nan(x0) && !cis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_icc(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_icz(x0,x1,y0,y1)>=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icz()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_icz(x0,x1,y0,y1)>=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icz()
 @endif
 */
int ge_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1){ return (!cis_nan(x0) && !cis_nan(x1) && !zis_nan(y0) && !zis_nan(y1) && cmp_icz(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `(!zis_nan(x0)&&!zis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_izc(x0,x1,y0,y1)>=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_izc()
 @else
 @brief 判定式は `(!zis_nan(x0)&&!zis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_izc(x0,x1,y0,y1)>=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_izc()
 @endif
 */
int ge_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1){ return (!zis_nan(x0) && !zis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_izc(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_icr(x0,x1,y0,y1)>=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icr()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_icr(x0,x1,y0,y1)>=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icr()
 @endif
 */
int ge_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!cis_nan(x0) && !cis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_icr(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_irc(x0,x1,y0,y1)>=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_irc()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_irc(x0,x1,y0,y1)>=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_irc()
 @endif
 */
int ge_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!ris_nan(x0) && !ris_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_irc(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_icd(x0,x1,y0,y1)>=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icd()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_icd(x0,x1,y0,y1)>=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icd()
 @endif
 */
int ge_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1){ return (!cis_nan(x0) && !cis_nan(x1) && !dis_nan(y0) && !dis_nan(y1) && cmp_icd(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `(!dis_nan(x0)&&!dis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_idc(x0,x1,y0,y1)>=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_idc()
 @else
 @brief 判定式は `(!dis_nan(x0)&&!dis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_idc(x0,x1,y0,y1)>=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_idc()
 @endif
 */
int ge_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1){ return (!dis_nan(x0) && !dis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_idc(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_irz(x0,x1,y0,y1)>=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_irz()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_irz(x0,x1,y0,y1)>=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_irz()
 @endif
 */
int ge_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1){ return (!ris_nan(x0) && !ris_nan(x1) && !zis_nan(y0) && !zis_nan(y1) && cmp_irz(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `(!zis_nan(x0)&&!zis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_izr(x0,x1,y0,y1)>=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_izr()
 @else
 @brief 判定式は `(!zis_nan(x0)&&!zis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_izr(x0,x1,y0,y1)>=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_izr()
 @endif
 */
int ge_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1){ return (!zis_nan(x0) && !zis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_izr(x0,x1,y0,y1)>=0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_icc(x0,x1,y0,y1)<0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_icc(x0,x1,y0,y1)<0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int lt_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!cis_nan(x0) && !cis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_icc(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_icz(x0,x1,y0,y1)<0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icz()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_icz(x0,x1,y0,y1)<0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icz()
 @endif
 */
int lt_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1){ return (!cis_nan(x0) && !cis_nan(x1) && !zis_nan(y0) && !zis_nan(y1) && cmp_icz(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `(!zis_nan(x0)&&!zis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_izc(x0,x1,y0,y1)<0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_izc()
 @else
 @brief 判定式は `(!zis_nan(x0)&&!zis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_izc(x0,x1,y0,y1)<0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_izc()
 @endif
 */
int lt_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1){ return (!zis_nan(x0) && !zis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_izc(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_icr(x0,x1,y0,y1)<0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icr()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_icr(x0,x1,y0,y1)<0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icr()
 @endif
 */
int lt_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!cis_nan(x0) && !cis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_icr(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_irc(x0,x1,y0,y1)<0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_irc()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_irc(x0,x1,y0,y1)<0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_irc()
 @endif
 */
int lt_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!ris_nan(x0) && !ris_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_irc(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_icd(x0,x1,y0,y1)<0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icd()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_icd(x0,x1,y0,y1)<0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icd()
 @endif
 */
int lt_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1){ return (!cis_nan(x0) && !cis_nan(x1) && !dis_nan(y0) && !dis_nan(y1) && cmp_icd(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `(!dis_nan(x0)&&!dis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_idc(x0,x1,y0,y1)<0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_idc()
 @else
 @brief 判定式は `(!dis_nan(x0)&&!dis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_idc(x0,x1,y0,y1)<0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_idc()
 @endif
 */
int lt_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1){ return (!dis_nan(x0) && !dis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_idc(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_irz(x0,x1,y0,y1)<0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_irz()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_irz(x0,x1,y0,y1)<0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_irz()
 @endif
 */
int lt_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1){ return (!ris_nan(x0) && !ris_nan(x1) && !zis_nan(y0) && !zis_nan(y1) && cmp_irz(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `(!zis_nan(x0)&&!zis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_izr(x0,x1,y0,y1)<0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_izr()
 @else
 @brief 判定式は `(!zis_nan(x0)&&!zis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_izr(x0,x1,y0,y1)<0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_izr()
 @endif
 */
int lt_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1){ return (!zis_nan(x0) && !zis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_izr(x0,x1,y0,y1)<0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_icc(x0,x1,y0,y1)<=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_icc(x0,x1,y0,y1)<=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_icc(x0, x1, y0, y1);
 @endcode
 @see cmp_icc()
 @endif
 */
int le_icc(cmulti  *x0, cmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!cis_nan(x0) && !cis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_icc(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_icz(x0,x1,y0,y1)<=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icz()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_icz(x0,x1,y0,y1)<=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_icz(x0, x1, y0, y1);
 @endcode
 @see cmp_icz()
 @endif
 */
int le_icz(cmulti  *x0, cmulti  *x1, dcomplex y0, dcomplex y1){ return (!cis_nan(x0) && !cis_nan(x1) && !zis_nan(y0) && !zis_nan(y1) && cmp_icz(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `(!zis_nan(x0)&&!zis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_izc(x0,x1,y0,y1)<=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_izc()
 @else
 @brief 判定式は `(!zis_nan(x0)&&!zis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_izc(x0,x1,y0,y1)<=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_izc(x0, x1, y0, y1);
 @endcode
 @see cmp_izc()
 @endif
 */
int le_izc(dcomplex x0, dcomplex x1, cmulti  *y0, cmulti  *y1){ return (!zis_nan(x0) && !zis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_izc(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_icr(x0,x1,y0,y1)<=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icr()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_icr(x0,x1,y0,y1)<=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_icr(x0, x1, y0, y1);
 @endcode
 @see cmp_icr()
 @endif
 */
int le_icr(cmulti  *x0, cmulti  *x1, rmulti  *y0, rmulti  *y1){ return (!cis_nan(x0) && !cis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_icr(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_irc(x0,x1,y0,y1)<=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_irc()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_irc(x0,x1,y0,y1)<=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_irc(x0, x1, y0, y1);
 @endcode
 @see cmp_irc()
 @endif
 */
int le_irc(rmulti  *x0, rmulti  *x1, cmulti  *y0, cmulti  *y1){ return (!ris_nan(x0) && !ris_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_irc(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `(!cis_nan(x0)&&!cis_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_icd(x0,x1,y0,y1)<=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icd()
 @else
 @brief 判定式は `(!cis_nan(x0)&&!cis_nan(x1)&&!dis_nan(y0)&&!dis_nan(y1)&&cmp_icd(x0,x1,y0,y1)<=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_icd(x0, x1, y0, y1);
 @endcode
 @see cmp_icd()
 @endif
 */
int le_icd(cmulti  *x0, cmulti  *x1, double   y0, double   y1){ return (!cis_nan(x0) && !cis_nan(x1) && !dis_nan(y0) && !dis_nan(y1) && cmp_icd(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `(!dis_nan(x0)&&!dis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_idc(x0,x1,y0,y1)<=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_idc()
 @else
 @brief 判定式は `(!dis_nan(x0)&&!dis_nan(x1)&&!cis_nan(y0)&&!cis_nan(y1)&&cmp_idc(x0,x1,y0,y1)<=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_idc(x0, x1, y0, y1);
 @endcode
 @see cmp_idc()
 @endif
 */
int le_idc(double   x0, double   x1, cmulti  *y0, cmulti  *y1){ return (!dis_nan(x0) && !dis_nan(x1) && !cis_nan(y0) && !cis_nan(y1) && cmp_idc(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `(!ris_nan(x0)&&!ris_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_irz(x0,x1,y0,y1)<=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_irz()
 @else
 @brief 判定式は `(!ris_nan(x0)&&!ris_nan(x1)&&!zis_nan(y0)&&!zis_nan(y1)&&cmp_irz(x0,x1,y0,y1)<=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_irz(x0, x1, y0, y1);
 @endcode
 @see cmp_irz()
 @endif
 */
int le_irz(rmulti  *x0, rmulti  *x1, dcomplex y0, dcomplex y1){ return (!ris_nan(x0) && !ris_nan(x1) && !zis_nan(y0) && !zis_nan(y1) && cmp_irz(x0,x1,y0,y1)<=0); }
/**
 @if en
 @brief Test `(!zis_nan(x0)&&!zis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_izr(x0,x1,y0,y1)<=0)`.
 @param[in] x0 Left operand lower endpoint.
 @param[in] x1 Left operand upper endpoint.
 @param[in] y0 Right operand lower endpoint.
 @param[in] y1 Right operand upper endpoint.
 @return 1 when true, 0 otherwise.
 @details Endpoint precisions determine the temporary precision. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_izr()
 @else
 @brief 判定式は `(!zis_nan(x0)&&!zis_nan(x1)&&!ris_nan(y0)&&!ris_nan(y1)&&cmp_izr(x0,x1,y0,y1)<=0)`。
 @param[in] x0 左辺の下端。
 @param[in] x1 左辺の上端。
 @param[in] y0 右辺の下端。
 @param[in] y1 右辺の上端。
 @return 真なら 1、偽なら 0。
 @details 一時変数の精度は端点の精度に依存する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_izr(x0, x1, y0, y1);
 @endcode
 @see cmp_izr()
 @endif
 */
int le_izr(dcomplex x0, dcomplex x1, rmulti  *y0, rmulti  *y1){ return (!zis_nan(x0) && !zis_nan(x1) && !ris_nan(y0) && !ris_nan(y1) && cmp_izr(x0,x1,y0,y1)<=0); }

/** @} */


//////////////////////////////////////////////////////

/** @name */
/** @{ */
/** @} */

//EOF
