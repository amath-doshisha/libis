/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_strings.h"

#include "libis_storage.h"

/**
 @file  cmulti.c
 @brief 多倍長精度複素数cmulti型に関する関数の定義.
 @details 多倍長精度複素数cmulti型のベクトルに関しては @ref cvec.c  を参照.
          多倍長精度複素数cmulti型の行列に関しては @ref cmat.c  を参照.
 */

/////////////////////////////////////////////////////////

/*
 マクロ
 */

#define RAr(X,P) ((X)=rallocate_prec(rget_prec(P)))
#define RAc(X,P) ((X)=rallocate_prec(cget_prec(P)))
#define RF(X) ((X)=rmfree(X))
#define CAr(X,P) ((X)=callocate_prec(rget_prec(P)))
#define CAc(X,P) ((X)=callocate_prec(cget_prec(P)))
#define CF(X) ((X)=cmfree(X))

/////////////////////////////////////////////////////////

/** @name cmulti型の初期化に関する関数 */
/** @{ */

/**
 @if en
 @brief Allocate a scalar.
 @return Owned value. Release once with cmfree().
 @details No arguments. Failure path: LIBIS_FAIL.
 @code{.c}
 cmulti * result = callocate();
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief スカラーの確保。
 @return 呼出側所有。cmfree() で一度だけ解放する。
 @details 引数なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti * result = callocate();
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
cmulti *callocate()
{
  cmulti *x=libis_try_complex(mpfr_get_default_prec(),NULL,NULL);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate a scalar.
 @param[in] prec Valid significand precision in bits.
 @return Owned value. Release once with cmfree().
 @details Arguments are passed by value. Failure path: LIBIS_FAIL.
 @code{.c}
 cmulti * result = callocate_prec(prec);
 @endcode
 @see cmulti.c
 @else
 @brief スカラーの確保。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側所有。cmfree() で一度だけ解放する。
 @details 引数は値渡し。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti * result = callocate_prec(prec);
 @endcode
 @see cmulti.c
 @endif
 */
cmulti *callocate_prec(int prec)
{
  cmulti *x=libis_try_complex(prec,NULL,NULL);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate a copy of y.
 @param[in] y Operand y.
 @return Owned value. Release once with cmfree().
 @details Use caller-owned initialized objects. Keep writable storage distinct. Failure path: LIBIS_FAIL.
 @code{.c}
 cmulti * result = callocate_clone(y);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief y の複製を確保。
 @param[in] y 被演算数 y。
 @return 呼出側所有。cmfree() で一度だけ解放する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti * result = callocate_clone(y);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
cmulti *callocate_clone(cmulti *y)
{
  if(!y) LIBIS_FAIL();
  cmulti *x=libis_try_complex(mpfr_get_default_prec(),y,NULL);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate a copy of y.
 @param[in] y Operand y.
 @return Owned value. Release once with cmfree().
 @details Use caller-owned initialized objects. Keep writable storage distinct. Failure path: LIBIS_FAIL.
 @code{.c}
 cmulti * result = callocate_clone_r(y);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief y の複製を確保。
 @param[in] y 被演算数 y。
 @return 呼出側所有。cmfree() で一度だけ解放する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti * result = callocate_clone_r(y);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
cmulti *callocate_clone_r(rmulti *y)
{
  if(!y) LIBIS_FAIL();
  cmulti *x=libis_try_complex(mpfr_get_default_prec(),NULL,y);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Release both components and their container.
 @param[in,out] x Owned scalar or NULL.
 @return NULL. All aliases become invalid.
 @details No rounding.
 @code{.c}
 cmfree(x);
 @endcode
 @see rmfree()
 @else
 @brief 両成分とその格納領域を解放。
 @param[in,out] x 所有する値または NULL。
 @return NULL。別名参照も無効になる。
 @details 丸めなし。
 @code{.c}
 cmfree(x);
 @endcode
 @see rmfree()
 @endif
 */
cmulti *cmfree(cmulti *x)
{
  if(x==NULL) return NULL; 
  C_R(x)=rmfree(C_R(x));
  C_I(x)=rmfree(C_I(x));
  free(x);
  x=NULL;
  return x;
}

/**
 @if en
 @brief Change precision while rounding the value.
 @param[in,out] x Value to update.
 @param[in] prec Valid significand precision in bits.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value.
 @code{.c}
 cround(x, prec);
 @endcode
 @see rround()
 @else
 @brief 丸めを伴う精度変更。
 @param[in,out] x 更新対象。
 @param[in] prec 有効な仮数精度（ビット）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。
 @code{.c}
 cround(x, prec);
 @endcode
 @see rround()
 @endif
 */
void cround(cmulti *x, int prec)
{
  rround(C_R(x),prec);
  rround(C_I(x),prec);
}

/**
 @if en
 @brief Copy value and precision.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value.
 @code{.c}
 cclone_c(y, x);
 @endcode
 @see rclone_r()
 @else
 @brief 値と精度の複製。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。
 @code{.c}
 cclone_c(y, x);
 @endcode
 @see rclone_r()
 @endif
 */
void cclone_c(cmulti *y, cmulti *x)
{
  rclone_r(C_R(y),C_R(x));
  rclone_r(C_I(y),C_I(x));
}

/**
 @if en
 @brief Copy value and precision.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value.
 @code{.c}
 cclone_r(y, x);
 @endcode
 @see rclone_r(), rset_zero()
 @else
 @brief 値と精度の複製。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。
 @code{.c}
 cclone_r(y, x);
 @endcode
 @see rclone_r(), rset_zero()
 @endif
 */
void cclone_r(cmulti *y, rmulti *x)
{
  rclone_r(C_R(y),x);
  rset_zero(C_I(y));
}

/**
 @if en
 @brief Copy value and precision.
 @param[out] y Result storage.
 @param[in] x_r Real part.
 @param[in] x_i Imaginary part.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value.
 @code{.c}
 cclone_rr(y, x_r, x_i);
 @endcode
 @see rclone_r()
 @else
 @brief 値と精度の複製。
 @param[out] y 結果の格納先。
 @param[in] x_r 実部。
 @param[in] x_i 虚部。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。
 @code{.c}
 cclone_rr(y, x_r, x_i);
 @endcode
 @see rclone_r()
 @endif
 */
void cclone_rr(cmulti *y, rmulti *x_r, rmulti *x_i)
{
  rclone_r(C_R(y),x_r);
  rclone_r(C_I(y),x_i);
}

/**
 @if en
 @brief Exchange operands.
 @param[in,out] x Value to update.
 @param[in,out] y Value to update.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cswap(x, y);
 @endcode
 @see rswap()
 @else
 @brief 値の交換。
 @param[in,out] x 更新対象。
 @param[in,out] y 更新対象。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cswap(x, y);
 @endcode
 @see rswap()
 @endif
 */
void cswap(cmulti *x, cmulti *y)
{
  rswap(C_R(x),C_R(y));
  rswap(C_I(x),C_I(y));
}


/** @} */

/////////////////////////////////////////////////////////////

/** @name cmulti型のメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief Maximum component precision in bits.
 @param[in] x Input value.
 @return Maximum component precision in bits (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cget_prec(x);
 @endcode
 @see rget_prec()
 @else
 @brief 成分精度の最大値（ビット）。
 @param[in] x 入力値。
 @return 成分精度の最大値（ビット）（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cget_prec(x);
 @endcode
 @see rget_prec()
 @endif
 */
int cget_prec(cmulti *x)
{
  int pr,pi;
  pr=rget_prec(C_R(x));
  pi=rget_prec(C_I(x));
  return pr>=pi?pr:pi;
}

/**
 @if en
 @brief Binary exponent.
 @param[in] x Input value.
 @return Binary exponent (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cget_exp(x);
 @endcode
 @see rget_exp()
 @else
 @brief 二進指数。
 @param[in] x 入力値。
 @return 二進指数（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cget_exp(x);
 @endcode
 @see rget_exp()
 @endif
 */
int cget_exp(cmulti *x)
{
  int pr,pi;
  pr=rget_exp(C_R(x));
  pi=rget_exp(C_I(x));
  return pr>=pi?pr:pi;
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name cmulti型のメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief Evaluate the predicate `(ris_nan(C_R(x))||ris_nan(C_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cis_nan(x);
 @endcode
 @see ris_nan()
 @else
 @brief 条件判定 `(ris_nan(C_R(x))||ris_nan(C_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cis_nan(x);
 @endcode
 @see ris_nan()
 @endif
 */
int cis_nan(cmulti *x){
  return (ris_nan(C_R(x)) || ris_nan(C_I(x)));
}

/**
 @if en
 @brief Evaluate the predicate `(ris_inf(C_R(x))||ris_inf(C_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cis_inf(x);
 @endcode
 @see ris_inf()
 @else
 @brief 条件判定 `(ris_inf(C_R(x))||ris_inf(C_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cis_inf(x);
 @endcode
 @see ris_inf()
 @endif
 */
int cis_inf(cmulti *x){
  return (ris_inf(C_R(x)) || ris_inf(C_I(x)));
}

/**
 @if en
 @brief Evaluate the predicate `(ris_number(C_R(x))&&ris_number(C_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cis_number(x);
 @endcode
 @see ris_number()
 @else
 @brief 条件判定 `(ris_number(C_R(x))&&ris_number(C_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cis_number(x);
 @endcode
 @see ris_number()
 @endif
 */
int cis_number(cmulti *x){
  return (ris_number(C_R(x)) && ris_number(C_I(x)));
}

/**
 @if en
 @brief Evaluate the predicate `cis_number(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cis_finite(x);
 @endcode
 @see cmulti.c
 @else
 @brief 条件判定 `cis_number(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cis_finite(x);
 @endcode
 @see cmulti.c
 @endif
 */
int cis_finite(cmulti *x){
  return cis_number(x);
}

/**
 @if en
 @brief Evaluate the predicate `(cis_number(x)&&ris_zero(C_R(x))&&ris_zero(C_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cis_zero(x);
 @endcode
 @see cis_number(), ris_zero()
 @else
 @brief 条件判定 `(cis_number(x)&&ris_zero(C_R(x))&&ris_zero(C_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cis_zero(x);
 @endcode
 @see cis_number(), ris_zero()
 @endif
 */
int cis_zero(cmulti *x){
  return (cis_number(x) && ris_zero(C_R(x)) && ris_zero(C_I(x)));
}

/**
 @if en
 @brief Evaluate the predicate `cis_number(x)&&ris_zero(C_I(x))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cis_real(x);
 @endcode
 @see ris_zero()
 @else
 @brief 条件判定 `cis_number(x)&&ris_zero(C_I(x))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cis_real(x);
 @endcode
 @see ris_zero()
 @endif
 */
int cis_real(cmulti *x){
  return cis_number(x) && ris_zero(C_I(x));
}

/**
 @if en
 @brief Evaluate the predicate `cis_number(x)&&ris_zero(C_R(x))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cis_pure_imaginary(x);
 @endcode
 @see ris_zero()
 @else
 @brief 条件判定 `cis_number(x)&&ris_zero(C_R(x))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cis_pure_imaginary(x);
 @endcode
 @see ris_zero()
 @endif
 */
int cis_pure_imaginary(cmulti *x){
  return cis_number(x) && ris_zero(C_R(x));
}

/**
 @if en
 @brief Evaluate the predicate `cis_number(x)&&!ris_zero(C_I(x))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cis_imaginary(x);
 @endcode
 @see ris_zero()
 @else
 @brief 条件判定 `cis_number(x)&&!ris_zero(C_I(x))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cis_imaginary(x);
 @endcode
 @see ris_zero()
 @endif
 */
int cis_imaginary(cmulti *x){
  return cis_number(x) && !ris_zero(C_I(x));
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name cmulti型の入出力に関する関数 */
/** @{ */

/**
 @if en
 @brief Write a binary scalar record.
 @param[in] x Input value.
 @param[in] fid Open binary stream retained by caller.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value.
 @code{.c}
 cbin_save(x, fid);
 @endcode
 @see rbin_save()
 @else
 @brief スカラーのバイナリ保存。
 @param[in] x 入力値。
 @param[in] fid 呼出側で管理する開いたバイナリストリーム。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。
 @code{.c}
 cbin_save(x, fid);
 @endcode
 @see rbin_save()
 @endif
 */
void cbin_save(cmulti *x, FILE *fid)
{
  rbin_save(C_R(x),fid);
  rbin_save(C_I(x),fid);
}

/**
 @if en
 @brief Read a binary scalar record.
 @param[in] fid Open binary stream retained by caller.
 @return Owned value. Release once with cmfree().
 @details Use caller-owned initialized objects. Keep writable storage distinct. Failure path: LIBIS_FAIL.
 @code{.c}
 cmulti * result = cbin_load(fid);
 @endcode
 @see libis_complex_read_record()
 @else
 @brief スカラーのバイナリ読込。
 @param[in] fid 呼出側で管理する開いたバイナリストリーム。
 @return 呼出側所有。cmfree() で一度だけ解放する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti * result = cbin_load(fid);
 @endcode
 @see libis_complex_read_record()
 @endif
 */
cmulti *cbin_load(FILE *fid)
{
  cmulti *x=libis_complex_read_record(fid);
  if(!x) LIBIS_FAIL();
  return x;
}

/** @} */
/////////////////////////////////////////////////////////////

/** @name cmulti型の値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cset_c(y, x);
 @endcode
 @see rset_r()
 @else
 @brief 代入・型変換。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cset_c(y, x);
 @endcode
 @see rset_r()
 @endif
 */
void cset_c(cmulti *y, cmulti *x)
{
  if(y==x){ return; }
  rset_r(C_R(y),C_R(x));
  rset_r(C_I(y),C_I(x));
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] x Result storage.
 @param[in] real Real part.
 @param[in] imag Imaginary part.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cset_dd(x, real, imag);
 @endcode
 @see rset_d()
 @else
 @brief 代入・型変換。
 @param[out] x 結果の格納先。
 @param[in] real 実部。
 @param[in] imag 虚部。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cset_dd(x, real, imag);
 @endcode
 @see rset_d()
 @endif
 */
void cset_dd(cmulti *x, double real, double imag)
{
  rset_d(C_R(x),real);
  rset_d(C_I(x),imag);
}

/**
 @if en
 @brief Assign signed infinity.
 @param[out] x Result storage.
 @param[in] sgn_r Sign for the real component.
 @param[in] sgn_i Sign for the imaginary component.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cset_inf(x, sgn_r, sgn_i);
 @endcode
 @see rset_inf()
 @else
 @brief 符号付き無限大の設定。
 @param[out] x 結果の格納先。
 @param[in] sgn_r 実部の符号。
 @param[in] sgn_i 虚部の符号。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cset_inf(x, sgn_r, sgn_i);
 @endcode
 @see rset_inf()
 @endif
 */
void cset_inf(cmulti *x, int sgn_r, int sgn_i)
{
  rset_inf(C_R(x),sgn_r);
  rset_inf(C_I(x),sgn_i);
}

/**
 @if en
 @brief Assign NaN.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cset_nan(x);
 @endcode
 @see rset_nan()
 @else
 @brief NaN の設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cset_nan(x);
 @endcode
 @see rset_nan()
 @endif
 */
void cset_nan(cmulti *x)
{
  rset_nan(C_R(x));
  rset_nan(C_I(x));
}

/**
 @if en
 @brief Assign zero.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cset_zero(x);
 @endcode
 @see rset_zero()
 @else
 @brief ゼロの設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cset_zero(x);
 @endcode
 @see rset_zero()
 @endif
 */
void cset_zero(cmulti *x)
{
  rset_zero(C_R(x));
  rset_zero(C_I(x));
}

/**
 @if en
 @brief Assign one.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cset_one(x);
 @endcode
 @see rset_one(), rset_zero()
 @else
 @brief 1 の設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cset_one(x);
 @endcode
 @see rset_one(), rset_zero()
 @endif
 */
void cset_one(cmulti *x)
{
  rset_one(C_R(x));
  rset_zero(C_I(x));
}

/**
 @if en
 @brief Assign −1.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cset_one_neg(x);
 @endcode
 @see rset_one_neg(), rset_zero()
 @else
 @brief −1 の設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cset_one_neg(x);
 @endcode
 @see rset_one_neg(), rset_zero()
 @endif
 */
void cset_one_neg(cmulti *x)
{
  rset_one_neg(C_R(x));
  rset_zero(C_I(x));
}

/**
 @if en
 @brief Generate a pseudorandom value.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cset_rand(x);
 @endcode
 @see rset_rand()
 @else
 @brief 疑似乱数の生成。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cset_rand(x);
 @endcode
 @see rset_rand()
 @endif
 */
void cset_rand(cmulti *x)
{
  rset_rand(C_R(x));
  rset_rand(C_I(x));
}

/**
 @if en
 @brief Convert to radius and angle `r = |z|, theta = arg(z)`.
 @param[out] r Radius.
 @param[out] theta Angle in radians.
 @param[in] z Operand z.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cget_polar(r, theta, z);
 @endcode
 @see rabs_c(), ratan2_rr()
 @else
 @brief 極座標への変換 `r = |z|, theta = arg(z)`。
 @param[out] r 動径。
 @param[out] theta 偏角（ラジアン）。
 @param[in] z 被演算数 z。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cget_polar(r, theta, z);
 @endcode
 @see rabs_c(), ratan2_rr()
 @endif
 */
void cget_polar(rmulti *r, rmulti *theta, cmulti *z)
{
  rabs_c(r,z);
  ratan2_rr(theta,C_I(z),C_R(z));
}

/**
 @if en
 @brief Convert polar coordinates to Cartesian form `r * exp(i theta)`.
 @param[out] z Result storage.
 @param[in] r Polar radius.
 @param[in] theta Angle in radians.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cset_polar(z, r, theta);
 @endcode
 @see rcos_r(), rmul_rr(), rsin_r()
 @else
 @brief 極座標から直交座標への変換 `r * exp(i theta)`。
 @param[out] z 結果の格納先。
 @param[in] r 極座標の動径。
 @param[in] theta 偏角（ラジアン）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cset_polar(z, r, theta);
 @endcode
 @see rcos_r(), rmul_rr(), rsin_r()
 @endif
 */
void cset_polar(cmulti *z, rmulti *r, rmulti *theta)
{
  rmulti *s=NULL,*c=NULL;
  RAc(s,z); RAc(c,z);
  rcos_r(c,theta); rmul_rr(C_R(z),r,c); // z.r=r*cos(theta)
  rsin_r(s,theta); rmul_rr(C_I(z),r,s); // z.i=r*sin(theta)
  RF(s); RF(c);
}

/** @} */

/////////////////////////////////////////////////////////

/** @name cmulti型の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief Parse numeric text.
 @param[out] x Result storage.
 @param[in] s NUL-terminated text.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cset_s(x, s);
 @endcode
 @see cget_prec(), callocate_prec(), icset_s(), irmid_r()
 @else
 @brief 数値文字列の変換。
 @param[out] x 結果の格納先。
 @param[in] s NUL 終端文字列。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cset_s(x, s);
 @endcode
 @see cget_prec(), callocate_prec(), icset_s(), irmid_r()
 @endif
 */
void cset_s(cmulti *x, char *s)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  prec=cget_prec(x);
  a0=callocate_prec(prec);
  a1=callocate_prec(prec);
  icset_s(a0,a1,s);
  irmid_r(C_R(x),C_R(a0),C_R(a1));
  irmid_r(C_I(x),C_I(a0),C_I(a1));
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] x Result storage.
 @param[in] real Real part.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cset_i(x, real);
 @endcode
 @see rset_i()
 @else
 @brief 代入・型変換。
 @param[out] x 結果の格納先。
 @param[in] real 実部。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cset_i(x, real);
 @endcode
 @see rset_i()
 @endif
 */
void cset_i(cmulti *x, int real)
{
  rset_i(C_R(x),real);
  rset_i(C_I(x),0);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] x Result storage.
 @param[in] real Real part.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cset_d(x, real);
 @endcode
 @see rset_d()
 @else
 @brief 代入・型変換。
 @param[out] x 結果の格納先。
 @param[in] real 実部。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cset_d(x, real);
 @endcode
 @see rset_d()
 @endif
 */
void cset_d(cmulti *x, double real)
{
  rset_d(C_R(x),real);
  rset_d(C_I(x),0);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y Result storage.
 @param[in] x_r Real part.
 @param[in] x_i Imaginary part.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cset_rr(y, x_r, x_i);
 @endcode
 @see rset_r()
 @else
 @brief 代入・型変換。
 @param[out] y 結果の格納先。
 @param[in] x_r 実部。
 @param[in] x_i 虚部。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cset_rr(y, x_r, x_i);
 @endcode
 @see rset_r()
 @endif
 */
void cset_rr(cmulti *y, rmulti *x_r, rmulti *x_i)
{
  rset_r(C_R(y),x_r);
  rset_r(C_I(y),x_i);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cset_r(y, x);
 @endcode
 @see rset_r(), rset_d()
 @else
 @brief 代入・型変換。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cset_r(y, x);
 @endcode
 @see rset_r(), rset_d()
 @endif
 */
void cset_r(cmulti *y, rmulti *x)
{
  rset_r  (C_R(y),x);
  rset_d(C_I(y),0);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] x Result storage.
 @param[in] value Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cset_z(x, value);
 @endcode
 @see rset_d()
 @else
 @brief 代入・型変換。
 @param[out] x 結果の格納先。
 @param[in] value 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cset_z(x, value);
 @endcode
 @see rset_d()
 @endif
 */
void cset_z(cmulti *x, dcomplex value)
{
  rset_d(C_R(x),Z_R(value));
  rset_d(C_I(x),Z_I(value));
}


/**
 @if en
 @brief Double complex conversion.
 @param[in] x Input value.
 @return Double complex conversion (dcomplex).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double.
 @code{.c}
 dcomplex result = cget_z(x);
 @endcode
 @see rget_d()
 @else
 @brief 倍精度複素数への変換。
 @param[in] x 入力値。
 @return 倍精度複素数への変換（dcomplex）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = cget_z(x);
 @endcode
 @see rget_d()
 @endif
 */
dcomplex cget_z(cmulti *x)
{
  dcomplex z;
  Z_R(z)=rget_d(C_R(x));
  Z_I(z)=rget_d(C_I(x));
  return z;
}

/**
 @if en
 @brief Real double conversion `Re(x)`.
 @param[in] x Input value.
 @return Real double conversion (double).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double.
 @code{.c}
 double result = cget_d(x);
 @endcode
 @see cmulti.c
 @else
 @brief 倍精度実数への変換 `Re(x)`。
 @param[in] x 入力値。
 @return 倍精度実数への変換（double）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = cget_d(x);
 @endcode
 @see cmulti.c
 @endif
 */
double cget_d(cmulti *x)
{
  return rget_d(C_R(x));
}

/**
 @if en
 @brief Integer conversion `Re(x)`.
 @param[in] x Input value.
 @return Integer conversion (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cget_i(x);
 @endcode
 @see cmulti.c
 @else
 @brief 整数への変換 `Re(x)`。
 @param[in] x 入力値。
 @return 整数への変換（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cget_i(x);
 @endcode
 @see cmulti.c
 @endif
 */
int cget_i(cmulti *x)
{
  return rget_i(C_R(x));
}


/** @} */

/////////////////////////////////////////////////////////

/** @name cmulti型の関数 y=f(x) */
/** @{ */

/**
 @if en
 @brief Round toward negative infinity.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cintfloor_c(y, x);
 @endcode
 @see rintfloor_r()
 @else
 @brief 負の無限大方向への整数化。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cintfloor_c(y, x);
 @endcode
 @see rintfloor_r()
 @endif
 */
void cintfloor_c(cmulti *y, cmulti *x){ rintfloor_r(C_R(y),C_R(x)); rintfloor_r(C_I(y),C_I(x)); }
/**
 @if en
 @brief Round toward positive infinity.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cintceil_c(y, x);
 @endcode
 @see rintceil_r()
 @else
 @brief 正の無限大方向への整数化。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cintceil_c(y, x);
 @endcode
 @see rintceil_r()
 @endif
 */
void cintceil_c (cmulti *y, cmulti *x){ rintceil_r (C_R(y),C_R(x)); rintceil_r (C_I(y),C_I(x)); }
/**
 @if en
 @brief Round to an integer.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cintround_c(y, x);
 @endcode
 @see rintround_r()
 @else
 @brief 整数への丸め。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cintround_c(y, x);
 @endcode
 @see rintround_r()
 @endif
 */
void cintround_c(cmulti *y, cmulti *x){ rintround_r(C_R(y),C_R(x)); rintround_r(C_I(y),C_I(x)); }
/**
 @if en
 @brief Truncate toward zero.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cinttrunc_c(y, x);
 @endcode
 @see rinttrunc_r()
 @else
 @brief ゼロ方向への整数化。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cinttrunc_c(y, x);
 @endcode
 @see rinttrunc_r()
 @endif
 */
void cinttrunc_c(cmulti *y, cmulti *x){ rinttrunc_r(C_R(y),C_R(x)); rinttrunc_r(C_I(y),C_I(x)); }
/**
 @if en
 @brief Decimal digit adjustment.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] digits Digit count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 ctrunc10_c(y, x, digits);
 @endcode
 @see rtrunc10_r()
 @else
 @brief 十進桁数の調整。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] digits 桁数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 ctrunc10_c(y, x, digits);
 @endcode
 @see rtrunc10_r()
 @endif
 */
void ctrunc10_c(cmulti *y, cmulti *x, int digits){ rtrunc10_r(C_R(y),C_R(x),digits); rtrunc10_r(C_I(y),C_I(x),digits); }
/**
 @if en
 @brief Binary digit adjustment.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] digits Digit count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 ctrunc2_c(y, x, digits);
 @endcode
 @see rtrunc2_r()
 @else
 @brief 二進桁数の調整。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] digits 桁数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 ctrunc2_c(y, x, digits);
 @endcode
 @see rtrunc2_r()
 @endif
 */
void ctrunc2_c (cmulti *y, cmulti *x, int digits){ rtrunc2_r (C_R(y),C_R(x),digits); rtrunc2_r (C_I(y),C_I(x),digits); }

/**
 @if en
 @brief Negate `-x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cneg_c(y, x);
 @endcode
 @see rneg_r()
 @else
 @brief 符号反転 `-x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cneg_c(y, x);
 @endcode
 @see rneg_r()
 @endif
 */
void cneg_c(cmulti *y, cmulti *x)
{
  rneg_r(C_R(y),C_R(x));
  rneg_r(C_I(y),C_I(x));
}

/**
 @if en
 @brief Negate `-x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cneg_r(y, x);
 @endcode
 @see rneg_r(), rset_d()
 @else
 @brief 符号反転 `-x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cneg_r(y, x);
 @endcode
 @see rneg_r(), rset_d()
 @endif
 */
void cneg_r(cmulti *y, rmulti *x)
{
  rneg_r(C_R(y),x);
  rset_d(C_I(y),0);
}

/**
 @if en
 @brief Negate `-x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cneg_z(y, x);
 @endcode
 @see rneg_d()
 @else
 @brief 符号反転 `-x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cneg_z(y, x);
 @endcode
 @see rneg_d()
 @endif
 */
void cneg_z(cmulti *y, dcomplex x)
{
  rneg_d(C_R(y),Z_R(x));
  rneg_d(C_I(y),Z_I(x));
}

/**
 @if en
 @brief Negate `-x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cneg_d(y, x);
 @endcode
 @see rneg_d()
 @else
 @brief 符号反転 `-x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cneg_d(y, x);
 @endcode
 @see rneg_d()
 @endif
 */
void cneg_d(cmulti *y, double x)
{
  rneg_d(C_R(y),x);
  rneg_d(C_I(y),0);
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 2.
 @param[in] n_cws Number of complex scratch values.
 @param[in,out] cws Initialized scratch space, n_cws >= 1.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Failure path: LIBIS_FAIL.
 @code{.c}
 cinv_c_ws(z, x, n_rws, rws, n_cws, cws);
 @endcode
 @see rabs2_c_ws(), cconj_c(), cdiv_cr(), cset_c()
 @else
 @brief 逆数 `1/x`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 2。
 @param[in] n_cws 複素作業領域の要素数。
 @param[in,out] cws 初期化済み作業領域。n_cws >= 1。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cinv_c_ws(z, x, n_rws, rws, n_cws, cws);
 @endcode
 @see rabs2_c_ws(), cconj_c(), cdiv_cr(), cset_c()
 @endif
 */
void cinv_c_ws(cmulti *z, cmulti *x, int n_rws, rmulti **rws, int n_cws, cmulti **cws)
{
  if(n_rws<2){ ERROR_EXIT("Error `n_rws=%d<1' in cinv_ws().\n",n_rws); }
  if(n_cws<1){ ERROR_EXIT("Error `n_cws=%d<1' in cinv_ws().\n",n_cws); }
  rabs2_c_ws(rws[0],x,n_rws-1,rws+1); // rws[0]=|x|^2
  cconj_c(cws[0],x);                  // z=conj(x)
  cdiv_cr(cws[0],cws[0],rws[0]);     // z/=rws[0]
  cset_c(z,cws[0]);                // z=cws[0]
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cinv_c(z, x);
 @endcode
 @see rabs2_c(), cconj_c(), cdiv_cr(), cset_c()
 @else
 @brief 逆数 `1/x`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cinv_c(z, x);
 @endcode
 @see rabs2_c(), cconj_c(), cdiv_cr(), cset_c()
 @endif
 */
void cinv_c(cmulti *z, cmulti *x)
{
  rmulti *den=NULL;
  cmulti *a=NULL;
  RAc(den,z); CAc(a,z);
  rabs2_c(den,x);     // den=|x|^2
  cconj_c(a,x);       // z=conj(x)
  cdiv_cr(a,a,den);  // z/=den
  cset_c(z,a);     // z=a
  RF(den); CF(a);
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cinv_r(z, x);
 @endcode
 @see rinv_r(), rset_d()
 @else
 @brief 逆数 `1/x`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cinv_r(z, x);
 @endcode
 @see rinv_r(), rset_d()
 @endif
 */
void cinv_r(cmulti *z, rmulti *x)
{
  rinv_r(C_R(z),x);
  rset_d(C_I(z),0);
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cinv_z(z, x);
 @endcode
 @see cset_z(), cinv_c()
 @else
 @brief 逆数 `1/x`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cinv_z(z, x);
 @endcode
 @see cset_z(), cinv_c()
 @endif
 */
void cinv_z(cmulti *z, dcomplex x)
{
  cmulti *a=NULL;
  CAc(a,z);
  cset_z(a,x);
  cinv_c(z,a);
  CF(a);
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cinv_d(z, x);
 @endcode
 @see rset_d()
 @else
 @brief 逆数 `1/x`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cinv_d(z, x);
 @endcode
 @see rset_d()
 @endif
 */
void cinv_d(cmulti *z, double x)
{
  rset_d(C_R(z),1.0/x);
  rset_d(C_I(z),0);
}

/**
 @if en
 @brief Complex conjugate.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cconj_c(y, x);
 @endcode
 @see rset_r(), rneg_r()
 @else
 @brief 複素共役。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cconj_c(y, x);
 @endcode
 @see rset_r(), rneg_r()
 @endif
 */
void cconj_c(cmulti *y, cmulti *x)
{
  rset_r(C_R(y),C_R(x));
  rneg_r(C_I(y),C_I(x));
}

/**
 @if en
 @brief Copy and conjugate with source precision.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value.
 @code{.c}
 cconj_clone(y, x);
 @endcode
 @see rclone_r(), rneg_r()
 @else
 @brief 精度を複製した共役。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。
 @code{.c}
 cconj_clone(y, x);
 @endcode
 @see rclone_r(), rneg_r()
 @endif
 */
void cconj_clone(cmulti *y, cmulti *x)
{
  rclone_r(C_R(y),C_R(x));
  rclone_r(C_I(y),C_I(x));
  rneg_r(C_I(y),C_I(y));
}

/**
 @if en
 @brief Absolute value `|x|`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 rabs_c(y, x);
 @endcode
 @see rabs2_c(), rsqrt_r()
 @else
 @brief 絶対値 `|x|`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 rabs_c(y, x);
 @endcode
 @see rabs2_c(), rsqrt_r()
 @endif
 */
void rabs_c(rmulti *y, cmulti *x)
{
  rabs2_c(y,x); // y=abs(x)^2
  rsqrt_r(y,y); // y=sqrt(y)
}

/**
 @if en
 @brief Absolute value `|x|`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 rabs_c_ws(y, x, n_rws, rws);
 @endcode
 @see rabs2_c_ws(), rsqrt_r()
 @else
 @brief 絶対値 `|x|`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 rabs_c_ws(y, x, n_rws, rws);
 @endcode
 @see rabs2_c_ws(), rsqrt_r()
 @endif
 */
void rabs_c_ws(rmulti *y, cmulti *x, int n_rws, rmulti **rws)
{
  rabs2_c_ws(y,x,n_rws,rws); // y=abs(x)^2
  rsqrt_r(y,y);              // y=sqrt(y)
}

/**
 @if en
 @brief Accumulate the magnitude `y + |x|`.
 @param[in,out] y Value to update.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 radd_abs_c(y, x);
 @endcode
 @see rabs_c(), radd_rr()
 @else
 @brief 絶対値の加算 `y + |x|`。
 @param[in,out] y 更新対象。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 radd_abs_c(y, x);
 @endcode
 @see rabs_c(), radd_rr()
 @endif
 */
void radd_abs_c(rmulti *y, cmulti *x)
{
  rmulti *a=NULL;
  RAr(a,y);
  rabs_c(a,x);  // a=abs(x)
  radd_rr(y,y,a); // y=y+a
  RF(a);
}

/**
 @if en
 @brief Squared magnitude `|x|²`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 rabs2_c(y, x);
 @endcode
 @see rmul_rr(), radd_mul_rr()
 @else
 @brief 絶対値の二乗 `|x|²`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 rabs2_c(y, x);
 @endcode
 @see rmul_rr(), radd_mul_rr()
 @endif
 */
void rabs2_c(rmulti *y, cmulti *x)
{
  rmul_rr(y,C_R(x),C_R(x));     // y=x.r*x.r
  radd_mul_rr(y,C_I(x),C_I(x)); // y+=x.i*x.i
}

/**
 @if en
 @brief Squared magnitude `|x|²`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 rabs2_c_ws(y, x, n_rws, rws);
 @endcode
 @see rmul_rr(), radd_mul_rr_ws()
 @else
 @brief 絶対値の二乗 `|x|²`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 rabs2_c_ws(y, x, n_rws, rws);
 @endcode
 @see rmul_rr(), radd_mul_rr_ws()
 @endif
 */
void rabs2_c_ws(rmulti *y, cmulti *x, int n_rws, rmulti **rws)
{
  rmul_rr(y,C_R(x),C_R(x));                  // y=x.r*x.r
  radd_mul_rr_ws(y,C_I(x),C_I(x),n_rws,rws); // y+=x.i*x.i
}

/**
 @if en
 @brief Accumulate the squared magnitude `y + |x|²`.
 @param[in,out] y Value to update.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 radd_abs2_c(y, x);
 @endcode
 @see rabs2_c(), radd_rr()
 @else
 @brief 絶対値の二乗の加算 `y + |x|²`。
 @param[in,out] y 更新対象。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 radd_abs2_c(y, x);
 @endcode
 @see rabs2_c(), radd_rr()
 @endif
 */
void radd_abs2_c(rmulti *y, cmulti *x)
{
  rmulti *a=NULL;
  RAr(a,y);
  rabs2_c(a,x);  // a=abs(x)^2
  radd_rr(y,y,a); // y=y+a
  RF(a);
}

/**
 @if en
 @brief Componentwise absolute values.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cabsc_c(y, x);
 @endcode
 @see rabs_r()
 @else
 @brief 実部と虚部それぞれの絶対値。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cabsc_c(y, x);
 @endcode
 @see rabs_r()
 @endif
 */
void cabsc_c(cmulti *y, cmulti *x)
{
  rabs_r(C_R(y),C_R(x));
  rabs_r(C_I(y),C_I(x));
}

/**
 @if en
 @brief Larger absolute component.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 rmax_absc_c(y, x);
 @endcode
 @see rabs_r(), gt_rr(), rset_r()
 @else
 @brief 実部と虚部の絶対値の大きい方。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 rmax_absc_c(y, x);
 @endcode
 @see rabs_r(), gt_rr(), rset_r()
 @endif
 */
void rmax_absc_c(rmulti *y, cmulti *x)
{
  rmulti *a=NULL;
  RAc(a,x);
  rabs_r(y,C_R(x));
  rabs_r(a,C_I(x));
  if(gt_rr(a,y)){ rset_r(y,a); }
  RF(a);
}

/**
 @if en
 @brief Normalize the direction.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cnormalize_c(y, x);
 @endcode
 @see rabs_c(), cdiv_cr()
 @else
 @brief 方向の正規化。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cnormalize_c(y, x);
 @endcode
 @see rabs_c(), cdiv_cr()
 @endif
 */
void cnormalize_c(cmulti *y, cmulti *x)
{
  rmulti *a=NULL;
  RAc(a,y);
  rabs_c(a,x);     // a=abs(x)
  cdiv_cr(y,x,a); // y=x/a
  RF(a);
}

/**
 @if en
 @brief Argument in radians.
 @param[out] theta Angle in radians.
 @param[in] z Operand z.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 rarg_c(theta, z);
 @endcode
 @see ratan2_rr()
 @else
 @brief 偏角（ラジアン）。
 @param[out] theta 偏角（ラジアン）。
 @param[in] z 被演算数 z。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 rarg_c(theta, z);
 @endcode
 @see ratan2_rr()
 @endif
 */
void rarg_c(rmulti *theta, cmulti *z)
{
  ratan2_rr(theta,C_I(z),C_R(z));
}

/**
 @if en
 @brief Evaluate the scalar function `sqrt(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 csqrt_r(y, x);
 @endcode
 @see ris_zero(), ris_positive(), rsqrt_r(), rset_zero(), ris_negative()
 @else
 @brief スカラー関数の計算 `sqrt(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 csqrt_r(y, x);
 @endcode
 @see ris_zero(), ris_positive(), rsqrt_r(), rset_zero(), ris_negative()
 @endif
 */
void csqrt_r(cmulti *y, rmulti *x)
{
  if(ris_zero(x) || ris_positive(x)){
    rsqrt_r(C_R(y),x);
    rset_zero(C_I(y));
  }else if(ris_negative(x)){
    rset_zero(C_R(y));
    rneg_r(C_I(y),x);
    rsqrt_r(C_I(y),C_I(y));
  }else{ ERROR_AT; }
}

/**
 @if en
 @brief Evaluate the scalar function `sqrt(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 csqrt_c(y, x);
 @endcode
 @see cpow_cd()
 @else
 @brief スカラー関数の計算 `sqrt(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 csqrt_c(y, x);
 @endcode
 @see cpow_cd()
 @endif
 */
void csqrt_c(cmulti *y, cmulti *x)
{
  cpow_cd(y,x,0.5);
}

/**
 @if en
 @brief Evaluate the scalar function `exp(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cexp_c(y, x);
 @endcode
 @see rexp_r(), rset_r(), cset_polar()
 @else
 @brief スカラー関数の計算 `exp(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cexp_c(y, x);
 @endcode
 @see rexp_r(), rset_r(), cset_polar()
 @endif
 */
void cexp_c(cmulti *y, cmulti *x)
{
  rmulti *r=NULL,*theta=NULL;
  RAc(r,y); RAc(theta,y);
  rexp_r(r,C_R(x));
  rset_r(theta,C_I(x));
  // y=exp(x.r)*(cos(x.i)+i*sin(x.i))  
  cset_polar(y,r,theta);
  RF(r); RF(theta);
}

/**
 @if en
 @brief Evaluate the scalar function `exp(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cexp_r(y, x);
 @endcode
 @see rexp_r(), rset_zero()
 @else
 @brief スカラー関数の計算 `exp(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cexp_r(y, x);
 @endcode
 @see rexp_r(), rset_zero()
 @endif
 */
void cexp_r(cmulti *y, rmulti *x)
{
  rexp_r(C_R(y),x);
  rset_zero(C_I(y));
}

/**
 @if en
 @brief Evaluate the scalar function `log(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 clog_r(y, x);
 @endcode
 @see cset_r(), clog_c()
 @else
 @brief スカラー関数の計算 `log(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 clog_r(y, x);
 @endcode
 @see cset_r(), clog_c()
 @endif
 */
void clog_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  CAc(a,y);
  cset_r(a,x);
  clog_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `log(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 clog_c(y, x);
 @endcode
 @see cget_polar(), rlog_r(), rset_r()
 @else
 @brief スカラー関数の計算 `log(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 clog_c(y, x);
 @endcode
 @see cget_polar(), rlog_r(), rset_r()
 @endif
 */
void clog_c(cmulti *y, cmulti *x)
{
  rmulti *r=NULL,*theta=NULL;
  RAc(r,y); RAc(theta,y);
  // x=r*exp(i*theta)
  cget_polar(r,theta,x);
  // y=log(r)+i*theta
  rlog_r(C_R(y),r); rset_r(C_I(y),theta);
  RF(r); RF(theta);
}

/**
 @if en
 @brief Evaluate the scalar function `log10(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 clog10_r(y, x);
 @endcode
 @see cset_r(), clog10_c()
 @else
 @brief スカラー関数の計算 `log10(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 clog10_r(y, x);
 @endcode
 @see cset_r(), clog10_c()
 @endif
 */
void clog10_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  CAc(a,y);
  cset_r(a,x);
  clog10_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `log10(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 clog10_c(y, x);
 @endcode
 @see cget_polar(), rlog10_r(), rlog_d(), rdiv_rr()
 @else
 @brief スカラー関数の計算 `log10(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 clog10_c(y, x);
 @endcode
 @see cget_polar(), rlog10_r(), rlog_d(), rdiv_rr()
 @endif
 */
void clog10_c(cmulti *y, cmulti *x)
{
  rmulti *r=NULL,*theta=NULL,*a=NULL;
  RAc(r,y); RAc(theta,y); RAc(a,y);
  cget_polar(r,theta,x);   // x=r*exp(i*theta)
  rlog10_r(C_R(y),r);      // y=(log(r)+i*theta)/log(10)
  rlog_d(a,10);            // a=log(10)
  rdiv_rr(C_I(y),theta,a); // y=(log(r)+i*theta)/log(10)
  RF(r); RF(theta); RF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `log2(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 clog2_r(y, x);
 @endcode
 @see cset_r(), clog2_c()
 @else
 @brief スカラー関数の計算 `log2(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 clog2_r(y, x);
 @endcode
 @see cset_r(), clog2_c()
 @endif
 */
void clog2_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  CAc(a,y);
  cset_r(a,x);
  clog2_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `log2(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 clog2_c(y, x);
 @endcode
 @see cget_polar(), rlog2_r(), rlog_d(), rdiv_rr()
 @else
 @brief スカラー関数の計算 `log2(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 clog2_c(y, x);
 @endcode
 @see cget_polar(), rlog2_r(), rlog_d(), rdiv_rr()
 @endif
 */
void clog2_c(cmulti *y, cmulti *x)
{
  rmulti *r=NULL,*theta=NULL,*a=NULL;
  RAc(r,y); RAc(theta,y); RAc(a,y);
  cget_polar(r,theta,x);   // x=r*exp(i*theta)
  rlog2_r(C_R(y),r);         // y=(log(r)+i*theta)/log(2)
  rlog_d(a,2);             // a=log(2)
  rdiv_rr(C_I(y),theta,a); // y=(log(r)+i*theta)/log(2)
  RF(r); RF(theta); RF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `sin(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 csin_c(y, x);
 @endcode
 @see rsin_r(), rcos_r(), rsinh_r(), rcosh_r(), rmul_rr()
 @else
 @brief スカラー関数の計算 `sin(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 csin_c(y, x);
 @endcode
 @see rsin_r(), rcos_r(), rsinh_r(), rcosh_r(), rmul_rr()
 @endif
 */
void csin_c(cmulti *y, cmulti *x)
{
  rmulti *c=NULL,*ch=NULL,*s=NULL,*sh=NULL;
  RAc(c,y); RAc(ch,y); RAc(s,y); RAc(sh,y);
  // z.r=sin(x.r)*cosh(x.i)
  // z.i=cos(x.r)*sinh(x.i)
  rsin_r(s,C_R(x));
  rcos_r(c,C_R(x));
  rsinh_r(sh,C_I(x));
  rcosh_r(ch,C_I(x));
  rmul_rr(C_R(y),s,ch);
  rmul_rr(C_I(y),c,sh);
  RF(c); RF(ch); RF(s); RF(sh);
}

/**
 @if en
 @brief Evaluate the scalar function `cos(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 ccos_c(y, x);
 @endcode
 @see rsin_r(), rcos_r(), rsinh_r(), rcosh_r(), rmul_rr()
 @else
 @brief スカラー関数の計算 `cos(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 ccos_c(y, x);
 @endcode
 @see rsin_r(), rcos_r(), rsinh_r(), rcosh_r(), rmul_rr()
 @endif
 */
void ccos_c(cmulti *y, cmulti *x)
{
  rmulti *c=NULL,*ch=NULL,*s=NULL,*sh=NULL;
  RAc(c,y); RAc(ch,y); RAc(s,y); RAc(sh,y);
  // z.r=cos(x.r)*cosh(x.i)
  // z.i=-sin(x.r)*sinh(x.i)
  rsin_r(s,C_R(x));
  rcos_r(c,C_R(x));
  rsinh_r(sh,C_I(x));
  rcosh_r(ch,C_I(x));
  rmul_rr(C_R(y),c,ch);
  rmul_rr(C_I(y),s,sh);
  rneg_r(C_I(y),C_I(y));
  RF(c); RF(ch); RF(s); RF(sh);
}

/**
 @if en
 @brief Evaluate the scalar function `tan(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 ctan_c(y, x);
 @endcode
 @see csin_c(), ccos_c(), cdiv_cc()
 @else
 @brief スカラー関数の計算 `tan(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 ctan_c(y, x);
 @endcode
 @see csin_c(), ccos_c(), cdiv_cc()
 @endif
 */
void ctan_c(cmulti *y, cmulti *x)
{
  cmulti *c=NULL,*s=NULL;
  CAc(c,y); CAc(s,y);
  csin_c(s,x);
  ccos_c(c,x);
  cdiv_cc(y,s,c); // y=sin(x)/cos(x)
  CF(c); CF(s);
}

/**
 @if en
 @brief Evaluate the scalar function `asin(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 casin_r(y, x);
 @endcode
 @see cset_r(), casin_c()
 @else
 @brief スカラー関数の計算 `asin(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 casin_r(y, x);
 @endcode
 @see cset_r(), casin_c()
 @endif
 */
void casin_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  CAc(a,y);
  cset_r(a,x);
  casin_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `asin(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 casin_c(y, x);
 @endcode
 @see cis_real(), le_rd(), ge_rd(), rasin_r(), rset_zero()
 @else
 @brief スカラー関数の計算 `asin(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 casin_c(y, x);
 @endcode
 @see cis_real(), le_rd(), ge_rd(), rasin_r(), rset_zero()
 @endif
 */
void casin_c(cmulti *y, cmulti *x)
{
  cmulti *a=NULL,*b=NULL;
  if(cis_real(x) && le_rd(C_R(x),1) && ge_rd(C_R(x),-1)){
    rasin_r(C_R(y),C_R(x));
    rset_zero(C_I(y));
  }else{
    CAc(a,y); CAc(b,y);
    cmul_cc(a,x,x);   // a=x^2
    csub_dc(a,1,a);   // a=1-x^2
    csqrt_c(a,a);    // a=sqrt(1-x^2)
    cset_dd(b,0,1);   // b=I
    cmul_cc(b,b,x);   // b=I*x
    cadd_cc(a,a,b);   // a=I*x+sqrt(1-x^2)
    clog_c(a,a);     // a=log(I*x+sqrt(1-x^2))
    cset_dd(b,0,-1);  // b=-I
    cmul_cc(a,a,b);   // a=-I*log(I*x+sqrt(1-x^2))
    cset_c(y,a);    // y=-I*log(I*x+sqrt(1-x^2))
    CF(a); CF(b);
  }
}

/**
 @if en
 @brief Evaluate the scalar function `acos(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cacos_r(y, x);
 @endcode
 @see cset_r(), cacos_c()
 @else
 @brief スカラー関数の計算 `acos(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cacos_r(y, x);
 @endcode
 @see cset_r(), cacos_c()
 @endif
 */
void cacos_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  CAc(a,y);
  cset_r(a,x);
  cacos_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `acos(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cacos_c(y, x);
 @endcode
 @see cis_real(), le_rd(), ge_rd(), racos_r(), rset_zero()
 @else
 @brief スカラー関数の計算 `acos(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cacos_c(y, x);
 @endcode
 @see cis_real(), le_rd(), ge_rd(), racos_r(), rset_zero()
 @endif
 */
void cacos_c(cmulti *y, cmulti *x)
{
  cmulti *a=NULL,*b=NULL;
  if(cis_real(x) && le_rd(C_R(x),1) && ge_rd(C_R(x),-1)){
    racos_r(C_R(y),C_R(x));
    rset_zero(C_I(y));
  }else{
    CAc(a,y); CAc(b,y);
    cmul_cc(a,x,x);     // a=x^2
    csub_cd(a,a,1);     // a=x^2-1
    csqrt_c(a,a);      // a=sqrt(x^2-1)
    cadd_cc(a,a,x);     // a=x+sqrt(x^2-1)
    clog_c(a,a);       // a=log(x+sqrt(x^2-1))
    cset_dd(b,0,-1);    // b=-I
    cmul_cc(a,a,b);     // a=-I*log(I*x+sqrt(1-x^2))
    cset_c(y,a);      // y=-I*log(I*x+sqrt(1-x^2))
    CF(a); CF(b);
  }
}

/**
 @if en
 @brief Evaluate the scalar function `atan(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 catan_r(y, x);
 @endcode
 @see cset_r(), catan_c()
 @else
 @brief スカラー関数の計算 `atan(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 catan_r(y, x);
 @endcode
 @see cset_r(), catan_c()
 @endif
 */
void catan_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  CAc(a,y);
  cset_r(a,x);
  catan_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `atan(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 catan_c(y, x);
 @endcode
 @see cis_real(), ratan_r(), rset_i(), cadd_cd(), csub_dc()
 @else
 @brief スカラー関数の計算 `atan(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 catan_c(y, x);
 @endcode
 @see cis_real(), ratan_r(), rset_i(), cadd_cd(), csub_dc()
 @endif
 */
void catan_c(cmulti *y, cmulti *x)
{
  cmulti *a=NULL,*b=NULL;
  if(cis_real(x)){
    ratan_r(C_R(y),C_R(x));
    rset_i(C_I(y),0);
  }else{
    CAc(a,y); CAc(b,y);
    cadd_cd(a,x,1);    // a=1+x
    csub_dc(b,1,x);    // b=1-x
    cdiv_cc(a,a,b);    // a=(1+x)/(1-x)
    clog_c(a,a);      // a=log((1+x)/(1-x))
    cset_dd(b,0,-0.5); // b=-I/2
    cmul_cc(a,a,b);    // a=(-I/2)*log((1+x)/(1-x))
    cset_c(y,a);     // y=(-I/2)*log((1+x)/(1-x))
    CF(a); CF(b);
  }
}

/**
 @if en
 @brief Evaluate the scalar function `sinh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 csinh_c(y, x);
 @endcode
 @see rsinh_r(), rcosh_r(), rsin_r(), rcos_r(), rmul_rr()
 @else
 @brief スカラー関数の計算 `sinh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 csinh_c(y, x);
 @endcode
 @see rsinh_r(), rcosh_r(), rsin_r(), rcos_r(), rmul_rr()
 @endif
 */
void csinh_c(cmulti *y, cmulti *x)
{
  rmulti *c=NULL,*ch=NULL,*s=NULL,*sh=NULL;
  RAc(c,y); RAc(ch,y); RAc(s,y); RAc(sh,y);
  // z.r=sinh(x.r)*cos(x.i)
  // z.i=cosh(x.r)*sin(x.i)
  rsinh_r(sh,C_R(x));
  rcosh_r(ch,C_R(x));
  rsin_r(s,C_I(x));
  rcos_r(c,C_I(x));
  rmul_rr(C_R(y),sh,c);
  rmul_rr(C_I(y),ch,s);
  RF(c); RF(ch); RF(s); RF(sh);
}

/**
 @if en
 @brief Evaluate the scalar function `cosh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 ccosh_c(y, x);
 @endcode
 @see rsinh_r(), rcosh_r(), rsin_r(), rcos_r(), rmul_rr()
 @else
 @brief スカラー関数の計算 `cosh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 ccosh_c(y, x);
 @endcode
 @see rsinh_r(), rcosh_r(), rsin_r(), rcos_r(), rmul_rr()
 @endif
 */
void ccosh_c(cmulti *y, cmulti *x)
{
  rmulti *c=NULL,*ch=NULL,*s=NULL,*sh=NULL;
  RAc(c,y); RAc(ch,y); RAc(s,y); RAc(sh,y);
  // z.r=cosh(x.r)*cos(x.i)
  // z.i=sinh(x.r)*sin(x.i)
  rsinh_r(sh,C_R(x));
  rcosh_r(ch,C_R(x));
  rsin_r(s,C_I(x));
  rcos_r(c,C_I(x));
  rmul_rr(C_R(y),ch,c);
  rmul_rr(C_I(y),sh,s);
  RF(c); RF(ch); RF(s); RF(sh);
}

/**
 @if en
 @brief Evaluate the scalar function `tanh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 ctanh_c(y, x);
 @endcode
 @see csinh_c(), ccosh_c(), cdiv_cc()
 @else
 @brief スカラー関数の計算 `tanh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 ctanh_c(y, x);
 @endcode
 @see csinh_c(), ccosh_c(), cdiv_cc()
 @endif
 */
void ctanh_c(cmulti *y, cmulti *x)
{
  cmulti *ch=NULL,*sh=NULL;
  CAc(ch,y); CAc(sh,y);
  csinh_c(sh,x);
  ccosh_c(ch,x);
  cdiv_cc(y,sh,ch); // y=sinh(x)/cosh(x)
  CF(ch); CF(sh);
}

/**
 @if en
 @brief Evaluate the scalar function `asinh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 casinh_r(y, x);
 @endcode
 @see cset_r(), casinh_c()
 @else
 @brief スカラー関数の計算 `asinh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 casinh_r(y, x);
 @endcode
 @see cset_r(), casinh_c()
 @endif
 */
void casinh_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  CAc(a,y);
  cset_r(a,x);
  casinh_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `asinh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 casinh_c(y, x);
 @endcode
 @see cis_real(), rasinh_r(), rset_zero(), cmul_cc(), cadd_cd()
 @else
 @brief スカラー関数の計算 `asinh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 casinh_c(y, x);
 @endcode
 @see cis_real(), rasinh_r(), rset_zero(), cmul_cc(), cadd_cd()
 @endif
 */
void casinh_c(cmulti *y, cmulti *x)
{
  cmulti *a=NULL;  
  if(cis_real(x)){
    rasinh_r(C_R(y),C_R(x));
    rset_zero(C_I(y));
  }else{
    CAc(a,y);
    cmul_cc(a,x,x);
    cadd_cd(a,a,1);
    csqrt_c(a,a);
    cadd_cc(a,a,x);
    clog_c(a,a);
    cset_c(y,a);
    CF(a);
  }
}

/**
 @if en
 @brief Evaluate the scalar function `acosh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cacosh_r(y, x);
 @endcode
 @see cset_r(), cacosh_c()
 @else
 @brief スカラー関数の計算 `acosh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cacosh_r(y, x);
 @endcode
 @see cset_r(), cacosh_c()
 @endif
 */
void cacosh_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  CAc(a,y);
  cset_r(a,x);
  cacosh_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `acosh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cacosh_c(y, x);
 @endcode
 @see cis_real(), ge_rd(), racosh_r(), rset_zero(), cmul_cc()
 @else
 @brief スカラー関数の計算 `acosh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cacosh_c(y, x);
 @endcode
 @see cis_real(), ge_rd(), racosh_r(), rset_zero(), cmul_cc()
 @endif
 */
void cacosh_c(cmulti *y, cmulti *x)
{
  cmulti *a=NULL;  
  if(cis_real(x) && ge_rd(C_R(x),1)){
    racosh_r(C_R(y),C_R(x));
    rset_zero(C_I(y));
  }else{
    CAc(a,y);
    cmul_cc(a,x,x);
    csub_cd(a,a,1);
    csqrt_c(a,a);
    cadd_cc(a,a,x);
    clog_c(a,a);
    cset_c(y,a);
    CF(a);
  }
}

/**
 @if en
 @brief Evaluate the scalar function `atanh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 catanh_r(y, x);
 @endcode
 @see cset_r(), catanh_c()
 @else
 @brief スカラー関数の計算 `atanh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 catanh_r(y, x);
 @endcode
 @see cset_r(), catanh_c()
 @endif
 */
void catanh_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  CAc(a,y);
  cset_r(a,x);
  catanh_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `atanh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 catanh_c(y, x);
 @endcode
 @see cis_real(), le_rd(), ge_rd(), ratanh_r(), rset_zero()
 @else
 @brief スカラー関数の計算 `atanh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 catanh_c(y, x);
 @endcode
 @see cis_real(), le_rd(), ge_rd(), ratanh_r(), rset_zero()
 @endif
 */
void catanh_c(cmulti *y, cmulti *x)
{
  cmulti *a=NULL,*b=NULL;
  if(cis_real(x) && le_rd(C_R(x),1) && ge_rd(C_R(x),-1)){
    ratanh_r(C_R(y),C_R(x));
    rset_zero(C_I(y));
  }else{
    CAc(a,y); CAc(b,y);
    cadd_cd(a,x,1);     // a=1+x
    csub_dc(b,1,x);     // b=1-x
    cdiv_cc(a,a,b);     // a=(1+x)/(1-x)
    clog_c(a,a);       // a=log((1+x)/(1-x))
    cdiv_cd(a,a,2);     // a=(1/2)*log((1+x)/(1-x))
    cset_c(y,a);      // y=(1/2)*log((1+x)/(1-x))
    CF(a); CF(b);
  }
}

/** @} */

/////////////////////////////////////////////////////////////////

/** @name cmulti型の関数 z=f(x,y) */
/** @{ */

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_cc(z, x, y);
 @endcode
 @see radd_rr()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_cc(z, x, y);
 @endcode
 @see radd_rr()
 @endif
 */
void cadd_cc(cmulti *z, cmulti *x, cmulti *y)
{
  NULL_EXC3(x,y,z);
  radd_rr(C_R(z),C_R(x),C_R(y)); // z.r=x.r+y.r
  radd_rr(C_I(z),C_I(x),C_I(y)); // z.i=x.i+y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_cz(z, x, y);
 @endcode
 @see radd_rd()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_cz(z, x, y);
 @endcode
 @see radd_rd()
 @endif
 */
void cadd_cz(cmulti *z, cmulti *x, dcomplex y)
{
  NULL_EXC2(x,z);
  radd_rd(C_R(z),C_R(x),Z_R(y)); // z.r=x.r+y.r
  radd_rd(C_I(z),C_I(x),Z_I(y)); // z.i=x.i+y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_zc(z, x, y);
 @endcode
 @see radd_dr()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_zc(z, x, y);
 @endcode
 @see radd_dr()
 @endif
 */
void cadd_zc(cmulti *z, dcomplex x, cmulti *y)
{
  NULL_EXC2(y,z);
  radd_dr(C_R(z),Z_R(x),C_R(y)); // z.r=x.r+y.r
  radd_dr(C_I(z),Z_I(x),C_I(y)); // z.i=x.i+y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_cr(z, x, y);
 @endcode
 @see radd_rr(), rset_r()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_cr(z, x, y);
 @endcode
 @see radd_rr(), rset_r()
 @endif
 */
void cadd_cr(cmulti *z, cmulti *x, rmulti *y)
{
  NULL_EXC3(x,y,z);
  radd_rr(C_R(z),C_R(x),y); // z.r=x.r+y
  rset_r(C_I(z),C_I(x)  ); // z.i=x.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_rc(z, x, y);
 @endcode
 @see radd_rr(), rset_r()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_rc(z, x, y);
 @endcode
 @see radd_rr(), rset_r()
 @endif
 */
void cadd_rc(cmulti *z, rmulti *x, cmulti *y)
{
  NULL_EXC3(x,y,z);
  radd_rr(C_R(z),x,C_R(y)); // z.r=x+y.r
  rset_r(C_I(z),  C_I(y)); // z.i=  y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_rz(z, x, y);
 @endcode
 @see radd_rd(), rset_d()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_rz(z, x, y);
 @endcode
 @see radd_rd(), rset_d()
 @endif
 */
void cadd_rz(cmulti *z, rmulti *x, dcomplex y)
{
  NULL_EXC2(x,z);
  radd_rd(C_R(z),x,Z_R(y)); // z.r=x+y.r
  rset_d(C_I(z),  Z_I(y)); // z.i=  y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_zr(z, x, y);
 @endcode
 @see radd_dr(), rset_d()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_zr(z, x, y);
 @endcode
 @see radd_dr(), rset_d()
 @endif
 */
void cadd_zr(cmulti *z, dcomplex x, rmulti *y)
{
  NULL_EXC2(y,z);
  radd_dr(C_R(z),Z_R(x),y); // z.r=x.r+y
  rset_d(C_I(z),Z_I(x)  ); // z.i=x.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_cd(z, x, y);
 @endcode
 @see radd_rd(), rset_r()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_cd(z, x, y);
 @endcode
 @see radd_rd(), rset_r()
 @endif
 */
void cadd_cd(cmulti *z, cmulti *x, double y)
{
  NULL_EXC2(x,z);
  radd_rd(C_R(z),C_R(x),y); // z.r=x.r+y
  rset_r(C_I(z),C_I(x)  ); // z.i=x.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_dc(z, x, y);
 @endcode
 @see radd_dr(), rset_r()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_dc(z, x, y);
 @endcode
 @see radd_dr(), rset_r()
 @endif
 */
void cadd_dc(cmulti *z, double x, cmulti *y)
{
  NULL_EXC2(y,z);
  radd_dr(C_R(z),x,C_R(y)); // z.r=x+y.r
  rset_r(C_I(z),  C_I(y)); // z.i=  y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_cc(z, x, y);
 @endcode
 @see rsub_rr()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_cc(z, x, y);
 @endcode
 @see rsub_rr()
 @endif
 */
void csub_cc(cmulti *z, cmulti *x, cmulti *y)
{
  NULL_EXC3(x,y,z);
  rsub_rr(C_R(z),C_R(x),C_R(y)); // z.r=x.r-y.r
  rsub_rr(C_I(z),C_I(x),C_I(y)); // z.i=x.i-y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_zc(z, x, y);
 @endcode
 @see rsub_dr()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_zc(z, x, y);
 @endcode
 @see rsub_dr()
 @endif
 */
void csub_zc(cmulti *z, dcomplex x, cmulti *y)
{
  NULL_EXC2(y,z);
  rsub_dr(C_R(z),Z_R(x),C_R(y)); // z.r=x.r-y.r
  rsub_dr(C_I(z),Z_I(x),C_I(y)); // z.i=x.i-y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_cz(z, x, y);
 @endcode
 @see rsub_rd()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_cz(z, x, y);
 @endcode
 @see rsub_rd()
 @endif
 */
void csub_cz(cmulti *z, cmulti *x, dcomplex y)
{
  NULL_EXC2(x,z);
  rsub_rd(C_R(z),C_R(x),Z_R(y)); // z.r=x.r-y.r
  rsub_rd(C_I(z),C_I(x),Z_I(y)); // z.i=x.i-y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_rc(z, x, y);
 @endcode
 @see rsub_rr(), rneg_r()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_rc(z, x, y);
 @endcode
 @see rsub_rr(), rneg_r()
 @endif
 */
void csub_rc(cmulti *z, rmulti *x, cmulti *y)
{
  NULL_EXC3(x,y,z);
  rsub_rr(C_R(z),x,C_R(y)); // z.r=x-y.r
  rneg_r(C_I(z),  C_I(y)); // z.i= -y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_cr(z, x, y);
 @endcode
 @see rsub_rr(), rset_r()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_cr(z, x, y);
 @endcode
 @see rsub_rr(), rset_r()
 @endif
 */
void csub_cr(cmulti *z, cmulti *x, rmulti *y)
{
  NULL_EXC3(x,y,z);
  rsub_rr(C_R(z),C_R(x),y); // z.r=x.r-y
  rset_r(C_I(z),C_I(x)  ); // z.i=x.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_dc(z, x, y);
 @endcode
 @see rsub_dr(), rneg_r()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_dc(z, x, y);
 @endcode
 @see rsub_dr(), rneg_r()
 @endif
 */
void csub_dc(cmulti *z, double x, cmulti *y)
{
  NULL_EXC2(y,z);
  rsub_dr(C_R(z),x,C_R(y)); // z.r=x-y.r
  rneg_r(C_I(z),  C_I(y)); // z.i= -y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_cd(z, x, y);
 @endcode
 @see rsub_rd(), rset_r()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_cd(z, x, y);
 @endcode
 @see rsub_rd(), rset_r()
 @endif
 */
void csub_cd(cmulti *z, cmulti *x, double y)
{
  NULL_EXC2(x,z);
  rsub_rd(C_R(z),C_R(x),y); // z.r=x.r-y
  rset_r(C_I(z),C_I(x)  ); // z.i=x.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_zr(z, x, y);
 @endcode
 @see rsub_dr(), rset_d()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_zr(z, x, y);
 @endcode
 @see rsub_dr(), rset_d()
 @endif
 */
void csub_zr(cmulti *z, dcomplex x, rmulti *y)
{
  NULL_EXC2(y,z);
  rsub_dr(C_R(z),Z_R(x),y); // z.r=x.r-y
  rset_d(C_I(z),Z_I(x)  ); // z.i=x.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_rz(z, x, y);
 @endcode
 @see rsub_rd(), rneg_d()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_rz(z, x, y);
 @endcode
 @see rsub_rd(), rneg_d()
 @endif
 */
void csub_rz(cmulti *z, rmulti *x, dcomplex y)
{
  NULL_EXC2(x,z);
  rsub_rd(C_R(z),x,Z_R(y)); // z.r=x.r-y.r
  rneg_d(C_I(z),  Z_I(y)); // z.i=   -y.i
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 1.
 @param[in] n_cws Number of complex scratch values.
 @param[in,out] cws Initialized scratch space, n_cws >= 1.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Failure path: LIBIS_FAIL.
 @code{.c}
 cmul_cc_ws(z, x, y, n_rws, rws, n_cws, cws);
 @endcode
 @see rmul_rr(), rsub_mul_rr_ws(), radd_mul_rr_ws(), cset_c()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 1。
 @param[in] n_cws 複素作業領域の要素数。
 @param[in,out] cws 初期化済み作業領域。n_cws >= 1。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmul_cc_ws(z, x, y, n_rws, rws, n_cws, cws);
 @endcode
 @see rmul_rr(), rsub_mul_rr_ws(), radd_mul_rr_ws(), cset_c()
 @endif
 */
void cmul_cc_ws(cmulti *z, cmulti *x, cmulti *y, int n_rws, rmulti **rws, int n_cws, cmulti **cws)
{
  NULL_EXC3(x,y,z);
  if(n_rws<1){ ERROR_EXIT("Error `n_rws=%d<1' in cmul_ws().\n",n_rws); }
  if(n_cws<1){ ERROR_EXIT("Error `n_cws=%d<1' in cmul_ws().\n",n_cws); }
  rmul_rr     (C_R(cws[0]),C_R(x),C_R(y));           // z.r =x.r*y.r
  rsub_mul_rr_ws(C_R(cws[0]),C_I(x),C_I(y),n_rws,rws); // z.r-=x.i*y.i
  rmul_rr     (C_I(cws[0]),C_I(x),C_R(y));           // z.i =x.i*y.r
  radd_mul_rr_ws(C_I(cws[0]),C_R(x),C_I(y),n_rws,rws); // z.i+=x.r*y.i
  cset_c(z,cws[0]);                                // z=cws[0]
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cmul_cc(z, x, y);
 @endcode
 @see rmul_rr(), rsub_mul_rr(), radd_mul_rr(), cset_c()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cmul_cc(z, x, y);
 @endcode
 @see rmul_rr(), rsub_mul_rr(), radd_mul_rr(), cset_c()
 @endif
 */
void cmul_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  rmul_rr  (C_R(a),C_R(x),C_R(y)); // z.r =x.r*y.r
  rsub_mul_rr(C_R(a),C_I(x),C_I(y)); // z.r-=x.i*y.i
  rmul_rr  (C_I(a),C_I(x),C_R(y)); // z.i =x.i*y.r
  radd_mul_rr(C_I(a),C_R(x),C_I(y)); // z.i+=x.r*y.i
  cset_c(z,a);                     // z=a
  CF(a);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cmul_cz(z, x, y);
 @endcode
 @see cset_z(), cmul_cc()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cmul_cz(z, x, y);
 @endcode
 @see cset_z(), cmul_cc()
 @endif
 */
void cmul_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  cset_z(a,y);   // a=y
  cmul_cc(z,x,a); // z=x*y
  CF(a);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cmul_zc(z, x, y);
 @endcode
 @see cset_z(), cmul_cc()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cmul_zc(z, x, y);
 @endcode
 @see cset_z(), cmul_cc()
 @endif
 */
void cmul_zc(cmulti *z, dcomplex x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC2(y,z);
  CAc(a,z);
  cset_z(a,x);   // a=x
  cmul_cc(z,a,y); // z=x*y
  CF(a);
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cmul_cr(z, x, y);
 @endcode
 @see rmul_rr()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cmul_cr(z, x, y);
 @endcode
 @see rmul_rr()
 @endif
 */
void cmul_cr(cmulti *z, cmulti *x, rmulti *y)
{
  NULL_EXC3(x,y,z);
  rmul_rr(C_R(z),C_R(x),y); // z.r=x.r*y
  rmul_rr(C_I(z),C_I(x),y); // z.i=x.i*y
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cmul_rc(z, x, y);
 @endcode
 @see rmul_rr()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cmul_rc(z, x, y);
 @endcode
 @see rmul_rr()
 @endif
 */
void cmul_rc(cmulti *z, rmulti *x, cmulti *y)
{
  NULL_EXC3(x,y,z);
  rmul_rr(C_R(z),x,C_R(y)); // z.r=x*y.r
  rmul_rr(C_I(z),x,C_I(y)); // z.i=x*y.i
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cmul_cd(z, x, y);
 @endcode
 @see rmul_rd()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cmul_cd(z, x, y);
 @endcode
 @see rmul_rd()
 @endif
 */
void cmul_cd(cmulti *z, cmulti *x, double y)
{
  NULL_EXC2(x,z);
  rmul_rd(C_R(z),C_R(x),y); // z.r=x.r*y
  rmul_rd(C_I(z),C_I(x),y); // z.i=x.i*y
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cmul_dc(z, x, y);
 @endcode
 @see rmul_dr()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cmul_dc(z, x, y);
 @endcode
 @see rmul_dr()
 @endif
 */
void cmul_dc(cmulti *z, double x, cmulti *y)
{
  NULL_EXC2(y,z);
  rmul_dr(C_R(z),x,C_R(y)); // z.r=x*y.r
  rmul_dr(C_I(z),x,C_I(y)); // z.i=x*y.i
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cmul_rz(z, x, y);
 @endcode
 @see rmul_rd()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cmul_rz(z, x, y);
 @endcode
 @see rmul_rd()
 @endif
 */
void cmul_rz(cmulti *z, rmulti *x, dcomplex y)
{
  NULL_EXC2(x,z);
  rmul_rd(C_R(z),x,Z_R(y)); // z.r=x*y.r
  rmul_rd(C_I(z),x,Z_I(y)); // z.i=x*y.i
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cmul_zr(z, x, y);
 @endcode
 @see rmul_dr()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cmul_zr(z, x, y);
 @endcode
 @see rmul_dr()
 @endif
 */
void cmul_zr(cmulti *z, dcomplex x, rmulti *y)
{
  NULL_EXC2(y,z);
  rmul_dr(C_R(z),Z_R(x),y); // z.r=x.r*y
  rmul_dr(C_I(z),Z_I(x),y); // z.i=x.i*y
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cdot_cc(z, x, y);
 @endcode
 @see rmul_rr(), radd_mul_rr(), rsub_mul_rr(), cset_c()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdot_cc(z, x, y);
 @endcode
 @see rmul_rr(), radd_mul_rr(), rsub_mul_rr(), cset_c()
 @endif
 */
void cdot_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  rmul_rr  (C_R(a),C_R(x),C_R(y)); // z.r =x.r*y.r
  radd_mul_rr(C_R(a),C_I(x),C_I(y)); // z.r+=x.i*y.i
  rmul_rr  (C_I(a),C_R(x),C_I(y)); // z.i =x.r*y.i
  rsub_mul_rr(C_I(a),C_I(x),C_R(y)); // z.i-=x.i*y.r
  cset_c(z,a);                     // z=a
  CF(a);
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cdot_cz(z, x, y);
 @endcode
 @see cset_z(), cdot_cc()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdot_cz(z, x, y);
 @endcode
 @see cset_z(), cdot_cc()
 @endif
 */
void cdot_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  cset_z(a,y); // a=y
  cdot_cc(z,x,a); // z=conj(x)*y
  CF(a);
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cdot_zc(z, x, y);
 @endcode
 @see cset_z(), cdot_cc()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdot_zc(z, x, y);
 @endcode
 @see cset_z(), cdot_cc()
 @endif
 */
void cdot_zc(cmulti *z, dcomplex x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC2(y,z);
  CAc(a,z);
  cset_z(a,x); // a=x
  cdot_cc(z,a,y); // z=conj(x)*y  
  CF(a);
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cdot_cr(z, x, y);
 @endcode
 @see rmul_rr(), rneg_r()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdot_cr(z, x, y);
 @endcode
 @see rmul_rr(), rneg_r()
 @endif
 */
void cdot_cr(cmulti *z, cmulti *x, rmulti *y)
{
  NULL_EXC3(x,y,z);
  rmul_rr(C_R(z),C_R(x),y);                        // z.r= x.r*y
  rmul_rr(C_I(z),C_I(x),y); rneg_r(C_I(z),C_I(z)); // z.i=-x.i*y
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cdot_rc(z, x, y);
 @endcode
 @see rmul_rr()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdot_rc(z, x, y);
 @endcode
 @see rmul_rr()
 @endif
 */
void cdot_rc(cmulti *z, rmulti *x, cmulti *y)
{
  NULL_EXC3(x,y,z);
  rmul_rr(C_R(z),x,C_R(y)); // z.r=x*y.r
  rmul_rr(C_I(z),x,C_I(y)); // z.i=x*y.i
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cdot_cd(z, x, y);
 @endcode
 @see rmul_rd(), rneg_r()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdot_cd(z, x, y);
 @endcode
 @see rmul_rd(), rneg_r()
 @endif
 */
void cdot_cd(cmulti *z, cmulti *x, double y)
{
  NULL_EXC2(x,z);
  rmul_rd(C_R(z),C_R(x),y);                        // z.r= x.r*y
  rmul_rd(C_I(z),C_I(x),y); rneg_r(C_I(z),C_I(z)); // z.i=-x.i*y
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cdot_dc(z, x, y);
 @endcode
 @see rmul_dr()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdot_dc(z, x, y);
 @endcode
 @see rmul_dr()
 @endif
 */
void cdot_dc(cmulti *z, double x, cmulti *y)
{
  NULL_EXC2(y,z);
  rmul_dr(C_R(z),x,C_R(y)); // z.r=x*y.r
  rmul_dr(C_I(z),x,C_I(y)); // z.i=x*y.i
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cdot_rz(z, x, y);
 @endcode
 @see rmul_rd()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdot_rz(z, x, y);
 @endcode
 @see rmul_rd()
 @endif
 */
void cdot_rz(cmulti *z, rmulti *x, dcomplex y)
{
  NULL_EXC2(x,z);
  rmul_rd(C_R(z),x,Z_R(y)); // z.r=x*y.r
  rmul_rd(C_I(z),x,Z_I(y)); // z.i=x*y.i
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cdot_zr(z, x, y);
 @endcode
 @see rmul_dr()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdot_zr(z, x, y);
 @endcode
 @see rmul_dr()
 @endif
 */
void cdot_zr(cmulti *z, dcomplex x, rmulti *y)
{
  NULL_EXC2(y,z);
  rmul_dr(C_R(z), Z_R(x),y); // z.r= x.r*y
  rmul_dr(C_I(z),-Z_I(x),y); // z.i=-x.i*y
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cdiv_cc(z, x, y);
 @endcode
 @see rabs2_c(), cdot_cc(), cdiv_cr(), cset_c()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdiv_cc(z, x, y);
 @endcode
 @see rabs2_c(), cdot_cc(), cdiv_cr(), cset_c()
 @endif
 */
void cdiv_cc(cmulti *z, cmulti *x, cmulti *y)
{
  rmulti *den=NULL;
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  RAc(den,z); CAc(a,z);
  rabs2_c(den,y);    // den=|y|^2
  cdot_cc(a,y,x);   // z=conj(y)*x
  cdiv_cr(a,a,den); // z/=den
  cset_c(z,a);    // z=a
  RF(den); CF(a);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cdiv_zc(z, x, y);
 @endcode
 @see cset_z(), cdiv_cc()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdiv_zc(z, x, y);
 @endcode
 @see cset_z(), cdiv_cc()
 @endif
 */
void cdiv_zc(cmulti *z, dcomplex x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC2(y,z);
  CAc(a,z);
  cset_z(a,x);   // a=x
  cdiv_cc(z,a,y); // z=x/y
  CF(a);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cdiv_cz(z, x, y);
 @endcode
 @see cset_z(), cdiv_cc()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdiv_cz(z, x, y);
 @endcode
 @see cset_z(), cdiv_cc()
 @endif
 */
void cdiv_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  cset_z(a,y);   // a=y
  cdiv_cc(z,x,a); // z=x/y
  CF(a);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cdiv_rc(z, x, y);
 @endcode
 @see rabs2_c(), cconj_c(), cmul_cr(), cdiv_cr(), cset_c()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdiv_rc(z, x, y);
 @endcode
 @see rabs2_c(), cconj_c(), cmul_cr(), cdiv_cr(), cset_c()
 @endif
 */
void cdiv_rc(cmulti *z, rmulti *x, cmulti *y)
{
  rmulti *den=NULL;
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  RAc(den,z); CAc(a,z);
  rabs2_c(den,y);      // den=|y|^2
  cconj_c(a,y);        // z=conj(y)
  cmul_cr(a,a,x);     // z*=x
  cdiv_cr(a,a,den);   // z/=den
  cset_c(z,a);      // z=a
  RF(den); CF(a);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cdiv_cr(z, x, y);
 @endcode
 @see rdiv_rr()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdiv_cr(z, x, y);
 @endcode
 @see rdiv_rr()
 @endif
 */
void cdiv_cr(cmulti *z, cmulti *x, rmulti *y)
{
  NULL_EXC3(x,y,z);
  rdiv_rr(C_R(z),C_R(x),y); // z.r=x.r/y
  rdiv_rr(C_I(z),C_I(x),y); // z.i=x.i/y
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cdiv_dc(z, x, y);
 @endcode
 @see rset_d(), cdiv_rc()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdiv_dc(z, x, y);
 @endcode
 @see rset_d(), cdiv_rc()
 @endif
 */
void cdiv_dc(cmulti *z, double x, cmulti *y)
{
  rmulti *a=NULL;
  NULL_EXC2(y,z);
  RAc(a,z);
  rset_d(a,x);   // a=x
  cdiv_rc(z,a,y); // z=x/y
  RF(a);
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cdiv_cd(z, x, y);
 @endcode
 @see rdiv_rd()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdiv_cd(z, x, y);
 @endcode
 @see rdiv_rd()
 @endif
 */
void cdiv_cd(cmulti *z, cmulti *x, double y)
{
  NULL_EXC2(x,z);
  rdiv_rd(C_R(z),C_R(x),y); // z.r=x.r/y
  rdiv_rd(C_I(z),C_I(x),y); // z.i=x.i/y
}


/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cdiv_zr(z, x, y);
 @endcode
 @see rdiv_dr()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdiv_zr(z, x, y);
 @endcode
 @see rdiv_dr()
 @endif
 */
void cdiv_zr(cmulti *z, dcomplex x, rmulti *y)
{
  NULL_EXC2(z,y);
  rdiv_dr(C_R(z),Z_R(x),y); // z.r=x.r/y
  rdiv_dr(C_I(z),Z_I(x),y); // z.i=x.i/y
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cdiv_rz(z, x, y);
 @endcode
 @see cset_z(), cdiv_rc()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cdiv_rz(z, x, y);
 @endcode
 @see cset_z(), cdiv_rc()
 @endif
 */
void cdiv_rz(cmulti *z, rmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  cset_z(a,y);   // a=y
  cdiv_rc(z,x,a); // z=x/y
  CF(a);
}

/**
 @if en
 @brief Absolute difference `|x-y|`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 rabs_sub_cc(z, x, y);
 @endcode
 @see csub_cc(), rabs_c()
 @else
 @brief 差の絶対値 `|x-y|`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rabs_sub_cc(z, x, y);
 @endcode
 @see csub_cc(), rabs_c()
 @endif
 */
void rabs_sub_cc(rmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a;
  NULL_EXC3(x,y,z);
  CAr(a,z);
  csub_cc(a,x,y); // a=x-y
  rabs_c(z,a);    // z=abs(x-y)
  CF(a);
}

/**
 @if en
 @brief Absolute difference `|x-y|`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 rabs_sub_cr(z, x, y);
 @endcode
 @see csub_cr(), rabs_c()
 @else
 @brief 差の絶対値 `|x-y|`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 rabs_sub_cr(z, x, y);
 @endcode
 @see csub_cr(), rabs_c()
 @endif
 */
void rabs_sub_cr(rmulti *z, cmulti *x, rmulti *y)
{
  cmulti *a;
  NULL_EXC3(x,y,z);
  CAr(a,z);
  csub_cr(a,x,y); // a=x-y
  rabs_c(z,a);     // z=abs(x-y)
  CF(a);
}


/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cpow_cc(z, x, y);
 @endcode
 @see clog_c(), cmul_cc(), cexp_c()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cpow_cc(z, x, y);
 @endcode
 @see clog_c(), cmul_cc(), cexp_c()
 @endif
 */
void cpow_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  CAc(a,z);
  clog_c(a,x);    // a=log(x)
  cmul_cc(a,y,a); // a=y*log(x)
  cexp_c(z,a);    // z=exp(y*log(x))
  CF(a);
}

/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cpow_cz(z, x, y);
 @endcode
 @see cset_z(), cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cpow_cz(z, x, y);
 @endcode
 @see cset_z(), cpow_cc()
 @endif
 */
void cpow_cz(cmulti *z, cmulti  *x, dcomplex y){ cmulti         *b=NULL;           CAc(b,z);              cset_z(b,y); cpow_cc(z,x,b);        CF(b); }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cpow_zc(z, x, y);
 @endcode
 @see cset_z(), cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cpow_zc(z, x, y);
 @endcode
 @see cset_z(), cpow_cc()
 @endif
 */
void cpow_zc(cmulti *z, dcomplex x, cmulti  *y){ cmulti *a=NULL;         CAc(a,z);           cset_z(a,x);              cpow_cc(z,a,y); CF(a);        }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cpow_cr(z, x, y);
 @endcode
 @see cset_r(), cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cpow_cr(z, x, y);
 @endcode
 @see cset_r(), cpow_cc()
 @endif
 */
void cpow_cr(cmulti *z, cmulti  *x, rmulti  *y){ cmulti         *b=NULL;           CAc(b,z);              cset_r(b,y); cpow_cc(z,x,b);        CF(b); }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cpow_rc(z, x, y);
 @endcode
 @see cset_r(), cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cpow_rc(z, x, y);
 @endcode
 @see cset_r(), cpow_cc()
 @endif
 */
void cpow_rc(cmulti *z, rmulti  *x, cmulti  *y){ cmulti *a=NULL;         CAc(a,z);           cset_r(a,x);              cpow_cc(z,a,y); CF(a);        }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cpow_rr(z, x, y);
 @endcode
 @see cset_r(), cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cpow_rr(z, x, y);
 @endcode
 @see cset_r(), cpow_cc()
 @endif
 */
void cpow_rr(cmulti *z, rmulti  *x, rmulti  *y){ cmulti *a=NULL,*b=NULL; CAc(a,z); CAc(b,z); cset_r(a,x); cset_r(b,y); cpow_cc(z,a,b); CF(a); CF(b); }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cpow_cd(z, x, y);
 @endcode
 @see cset_d(), cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cpow_cd(z, x, y);
 @endcode
 @see cset_d(), cpow_cc()
 @endif
 */
void cpow_cd(cmulti *z, cmulti  *x, double   y){ cmulti         *b=NULL;           CAc(b,z);              cset_d(b,y); cpow_cc(z,x,b);        CF(b); }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cpow_dc(z, x, y);
 @endcode
 @see cset_d(), cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cpow_dc(z, x, y);
 @endcode
 @see cset_d(), cpow_cc()
 @endif
 */
void cpow_dc(cmulti *z, double   x, cmulti  *y){ cmulti *a=NULL;         CAc(a,z);           cset_d(a,x);              cpow_cc(z,a,y); CF(a);        }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cpow_rz(z, x, y);
 @endcode
 @see cset_r(), cset_z(), cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cpow_rz(z, x, y);
 @endcode
 @see cset_r(), cset_z(), cpow_cc()
 @endif
 */
void cpow_rz(cmulti *z, rmulti  *x, dcomplex y){ cmulti *a=NULL,*b=NULL; CAc(a,z); CAc(b,z); cset_r(a,x); cset_z(b,y); cpow_cc(z,a,b); CF(a); CF(b); }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cpow_zr(z, x, y);
 @endcode
 @see cset_z(), cset_r(), cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cpow_zr(z, x, y);
 @endcode
 @see cset_z(), cset_r(), cpow_cc()
 @endif
 */
void cpow_zr(cmulti *z, dcomplex x, rmulti  *y){ cmulti *a=NULL,*b=NULL; CAc(a,z); CAc(b,z); cset_z(a,x); cset_r(b,y); cpow_cc(z,a,b); CF(a); CF(b); }

/**
 @if en
 @brief Power `x^n`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] n Integer exponent or shift count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cpow_ci(y, x, n);
 @endcode
 @see cset_one(), cis_real(), rpow_ri(), rset_zero(), cset_c()
 @else
 @brief べき乗 `x^n`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] n 整数指数またはシフト数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cpow_ci(y, x, n);
 @endcode
 @see cset_one(), cis_real(), rpow_ri(), rset_zero(), cset_c()
 @endif
 */
void cpow_ci(cmulti *y, cmulti *x, int n)
{
  cmulti *a=NULL;
  long i;
  if(n==0){
    cset_one(y);
  }else if(cis_real(x)){
    rpow_ri(C_R(y),C_R(x),n);
    rset_zero(C_I(y));
  }else if(n>0){
    CAc(a,y);
    cset_c(a,x);                        // a=x
    for(i=1; i<n; i++){ cmul_cc(a,a,x); } // a*=x
    cset_c(y,a);                        // y=a
    CF(a);
  }else if(n<0){
    CAc(a,y);
    cset_c(a,x);                           // a=x
    for(i=1; i<(-n); i++){ cmul_cc(a,a,x); } // a*=x
    cinv_c(a,a);                            // a=1/a
    cset_c(y,a);                           // y=a
    CF(a);
  }else{ ERROR_AT; }
}

/**
 @if en
 @brief Product `x * 2^n (nr, ni)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] nr Real-component exponent.
 @param[in] ni Imaginary-component exponent.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cmul_2exp(y, x, nr, ni);
 @endcode
 @see rmul_2exp()
 @else
 @brief 積 `x * 2^n (nr, ni)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] nr 実部の指数。
 @param[in] ni 虚部の指数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cmul_2exp(y, x, nr, ni);
 @endcode
 @see rmul_2exp()
 @endif
 */
void cmul_2exp(cmulti *y, cmulti *x, int nr, int ni)
{
  rmul_2exp(C_R(y),C_R(x),nr);
  rmul_2exp(C_I(y),C_I(x),ni);
}

/**
 @if en
 @brief Quotient `x / 2^n (nr, ni)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] nr Real-component exponent.
 @param[in] ni Imaginary-component exponent.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cdiv_2exp(y, x, nr, ni);
 @endcode
 @see rdiv_2exp()
 @else
 @brief 商 `x / 2^n (nr, ni)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] nr 実部の指数。
 @param[in] ni 虚部の指数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cdiv_2exp(y, x, nr, ni);
 @endcode
 @see rdiv_2exp()
 @endif
 */
void cdiv_2exp(cmulti *y, cmulti *x, int nr, int ni)
{
  rdiv_2exp(C_R(y),C_R(x),nr);
  rdiv_2exp(C_I(y),C_I(x),ni);
}

/**
 @if en
 @brief Evaluate the scalar function `exp10(floor(log10(|x-y|)))`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cexp10_floor_log10_abs_sub(z, x, y);
 @endcode
 @see rabs_r(), rlog10_r(), rsub_rd(), rfloor_r(), rexp10_r()
 @else
 @brief スカラー関数の計算 `exp10(floor(log10(|x-y|)))`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cexp10_floor_log10_abs_sub(z, x, y);
 @endcode
 @see rabs_r(), rlog10_r(), rsub_rd(), rfloor_r(), rexp10_r()
 @endif
 */
void cexp10_floor_log10_abs_sub(cmulti *z, cmulti *x, double y)
{
  rmulti *exp1=NULL,*exp2=NULL;
  RAc(exp1,x); RAc(exp2,x);
  rabs_r(C_R(x),C_R(x));
  rabs_r(C_I(x),C_I(x));
  rlog10_r(C_R(x),C_R(x));
  rlog10_r(C_I(x),C_I(x));
  rsub_rd(C_R(x),C_R(x),y);
  rsub_rd(C_I(x),C_I(x),y);
  rfloor_r(exp1,C_R(x));
  rfloor_r(exp2,C_I(x));
  rexp10_r(C_R(z),exp1);
  rexp10_r(C_I(z),exp2);
  RF(exp1);RF(exp2);
}

/**
 @if en
 @brief Evaluate the scalar function `exp2(floor(log2(|x-y|)))`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 cexp2_floor_log2_abs_sub(z, x, y);
 @endcode
 @see rabs_r(), rlog2_r(), rsub_rd(), rfloor_r(), rexp2_r()
 @else
 @brief スカラー関数の計算 `exp2(floor(log2(|x-y|)))`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 cexp2_floor_log2_abs_sub(z, x, y);
 @endcode
 @see rabs_r(), rlog2_r(), rsub_rd(), rfloor_r(), rexp2_r()
 @endif
 */
void cexp2_floor_log2_abs_sub(cmulti *z, cmulti *x, double y)
{
  rmulti *exp1=NULL,*exp2=NULL;
  RAc(exp1,x); RAc(exp2,x);
  rabs_r(C_R(x),C_R(x));
  rabs_r(C_I(x),C_I(x));
  rlog2_r(C_R(x),C_R(x));
  rlog2_r(C_I(x),C_I(x));
  rsub_rd(C_R(x),C_R(x),y);
  rsub_rd(C_I(x),C_I(x),y);
  rfloor_r(exp1,C_R(x));
  rfloor_r(exp2,C_I(x));
  rexp2_r(C_R(z),exp1);
  rexp2_r(C_I(z),exp2);
  RF(exp1);RF(exp2);
}

/**
 @if en
 @brief Select the larger operand.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cmax2_cc(z, x, y);
 @endcode
 @see ge_cc(), cset_c()
 @else
 @brief 大きい方の選択。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cmax2_cc(z, x, y);
 @endcode
 @see ge_cc(), cset_c()
 @endif
 */
void cmax2_cc(cmulti *z, cmulti *x, cmulti *y)
{
  if(ge_cc(x,y)){ cset_c(z,x); }
  else          { cset_c(z,y); }
}

/**
 @if en
 @brief Select the smaller operand.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 cmin2_cc(z, x, y);
 @endcode
 @see le_cc(), cset_c()
 @else
 @brief 小さい方の選択。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 cmin2_cc(z, x, y);
 @endcode
 @see le_cc(), cset_c()
 @endif
 */
void cmin2_cc(cmulti *z, cmulti *x, cmulti *y)
{
  if(le_cc(x,y)){ cset_c(z,x); }
  else          { cset_c(z,y); }
}

/** @} */

/////////////////////////////////////////////////////////////////

/** @name cmulti型の関数 z=z+f(x,y) */
/** @{ */

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_mul_cc(z, x, y);
 @endcode
 @see cmul_cc(), cadd_cc()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_mul_cc(z, x, y);
 @endcode
 @see cmul_cc(), cadd_cc()
 @endif
 */
void cadd_mul_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  cmul_cc(a,x,y);   // a=x*y
  cadd_cc(z,z,a);   // z=z+a
  CF(a);
}

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_mul_cr(z, x, y);
 @endcode
 @see cmul_cr(), cadd_cc()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_mul_cr(z, x, y);
 @endcode
 @see cmul_cr(), cadd_cc()
 @endif
 */
void cadd_mul_cr(cmulti *z, cmulti *x, rmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  cmul_cr(a,x,y); // a=x*y
  cadd_cc(z,z,a); // z=z+a
  CF(a);
}

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_mul_cz(z, x, y);
 @endcode
 @see cmul_cz(), cadd_cc()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_mul_cz(z, x, y);
 @endcode
 @see cmul_cz(), cadd_cc()
 @endif
 */
void cadd_mul_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  cmul_cz(a,x,y); // a=x*y
  cadd_cc(z,z,a); // z=z+a
  CF(a);
}

/**
 @if en
 @brief Accumulate a product `z + x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_mul_cd(z, x, y);
 @endcode
 @see cmul_cd(), cadd_cc()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_mul_cd(z, x, y);
 @endcode
 @see cmul_cd(), cadd_cc()
 @endif
 */
void cadd_mul_cd(cmulti *z, cmulti *x, double y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  cmul_cd(a,x,y); // a=x*y
  cadd_cc(z,z,a); // z=z+a
  CF(a);
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_mul_cc(z, x, y);
 @endcode
 @see cmul_cc(), csub_cc()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_mul_cc(z, x, y);
 @endcode
 @see cmul_cc(), csub_cc()
 @endif
 */
void csub_mul_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  cmul_cc(a,x,y);   // a=x*y
  csub_cc(z,z,a);   // z=z-a
  CF(a);
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 1.
 @param[in] n_cws Number of complex scratch values.
 @param[in,out] cws Initialized scratch space, n_cws >= 2.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Failure path: LIBIS_FAIL.
 @code{.c}
 csub_mul_cc_ws(z, x, y, n_rws, rws, n_cws, cws);
 @endcode
 @see cmul_cc_ws(), csub_cc()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 1。
 @param[in] n_cws 複素作業領域の要素数。
 @param[in,out] cws 初期化済み作業領域。n_cws >= 2。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 csub_mul_cc_ws(z, x, y, n_rws, rws, n_cws, cws);
 @endcode
 @see cmul_cc_ws(), csub_cc()
 @endif
 */
void csub_mul_cc_ws(cmulti *z, cmulti *x, cmulti *y, int n_rws, rmulti **rws, int n_cws, cmulti **cws)
{
  NULL_EXC3(x,y,z);
  if(n_rws<1){ ERROR_EXIT("Error `n_rws=%d<1' in csub_mul_ws().\n",n_rws); }
  if(n_cws<2){ ERROR_EXIT("Error `n_cws=%d<2' in csub_mul_ws().\n",n_cws); }
  cmul_cc_ws(cws[0],x,y,n_rws,rws,n_cws-1,cws+1); // cws[0]=x*y
  csub_cc(z,z,cws[0]);                            // z=z-cws[0]
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_mul_cr(z, x, y);
 @endcode
 @see cmul_cr(), csub_cc()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_mul_cr(z, x, y);
 @endcode
 @see cmul_cr(), csub_cc()
 @endif
 */
void csub_mul_cr(cmulti *z, cmulti *x, rmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  cmul_cr(a,x,y); // a=x*y
  csub_cc(z,z,a); // z=z-a
  CF(a);
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_mul_cz(z, x, y);
 @endcode
 @see cmul_cz(), csub_cc()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_mul_cz(z, x, y);
 @endcode
 @see cmul_cz(), csub_cc()
 @endif
 */
void csub_mul_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  cmul_cz(a,x,y); // a=x*y
  csub_cc(z,z,a); // z=z-a
  CF(a);
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_mul_cd(z, x, y);
 @endcode
 @see cmul_cd(), csub_cc()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_mul_cd(z, x, y);
 @endcode
 @see cmul_cd(), csub_cc()
 @endif
 */
void csub_mul_cd(cmulti *z, cmulti *x, double y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  cmul_cd(a,x,y); // a=x*y
  csub_cc(z,z,a); // z=z-a
  CF(a);
}

/**
 @if en
 @brief Accumulate a conjugate product `z + conj(x) * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_dot_cc(z, x, y);
 @endcode
 @see cdot_cc(), cadd_cc()
 @else
 @brief 共役積の加算 `z + conj(x) * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_dot_cc(z, x, y);
 @endcode
 @see cdot_cc(), cadd_cc()
 @endif
 */
void cadd_dot_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  cdot_cc(a,x,y);   // a=conj(x)*y
  cadd_cc(z,z,a);   // z=z+a
  CF(a);
}

/**
 @if en
 @brief Accumulate a conjugate product `z + conj(x) * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_dot_zc(z, x, y);
 @endcode
 @see cdot_zc(), cadd_cc()
 @else
 @brief 共役積の加算 `z + conj(x) * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_dot_zc(z, x, y);
 @endcode
 @see cdot_zc(), cadd_cc()
 @endif
 */
void cadd_dot_zc(cmulti *z, dcomplex x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC2(y,z);
  CAc(a,z);
  cdot_zc(a,x,y); // a=conj(x)*y
  cadd_cc(z,z,a); // z=z+a
  CF(a);
}

/**
 @if en
 @brief Accumulate a conjugate product `z + conj(x) * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 cadd_dot_cz(z, x, y);
 @endcode
 @see cdot_cz(), cadd_cc()
 @else
 @brief 共役積の加算 `z + conj(x) * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 cadd_dot_cz(z, x, y);
 @endcode
 @see cdot_cz(), cadd_cc()
 @endif
 */
void cadd_dot_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  cdot_cz(a,x,y); // a=conj(x)*y
  cadd_cc(z,z,a); // z=z+a
  CF(a);
}


/**
 @if en
 @brief Subtract a conjugate product `z - conj(x) * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_dot_cc(z, x, y);
 @endcode
 @see cdot_cc(), csub_cc()
 @else
 @brief 共役積の減算 `z - conj(x) * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_dot_cc(z, x, y);
 @endcode
 @see cdot_cc(), csub_cc()
 @endif
 */
void csub_dot_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  cdot_cc(a,x,y);   // a=conj(x)*y
  csub_cc(z,z,a);   // z=z-a
  CF(a);
}

/**
 @if en
 @brief Subtract a conjugate product `z - conj(x) * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_dot_zc(z, x, y);
 @endcode
 @see cdot_zc(), csub_cc()
 @else
 @brief 共役積の減算 `z - conj(x) * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_dot_zc(z, x, y);
 @endcode
 @see cdot_zc(), csub_cc()
 @endif
 */
void csub_dot_zc(cmulti *z, dcomplex x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC2(y,z);
  CAc(a,z);
  cdot_zc(a,x,y);   // a=conj(x)*y
  csub_cc(z,z,a);   // z=z-a
  CF(a);
}

/**
 @if en
 @brief Subtract a conjugate product `z - conj(x) * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 csub_dot_cz(z, x, y);
 @endcode
 @see cdot_cz(), csub_cc()
 @else
 @brief 共役積の減算 `z - conj(x) * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 csub_dot_cz(z, x, y);
 @endcode
 @see cdot_cz(), csub_cc()
 @endif
 */
void csub_dot_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  cdot_cz(a,x,y);   // a=conj(x)*y
  csub_cc(z,z,a);   // z=z-a
  CF(a);
}

/** @} */

/////////////////////////////////////////////////////////

/** @name cmulti型の値の比較に関する関数 */
/** @{ */

static int __cmulti_cmp_order=0;

/**
 @if en
 @brief Order by real then imaginary part.
 @details No arguments. No return value.
 @code{.c}
 ccmp_set_real_imag();
 @endcode
 @see cmulti.c
 @else
 @brief 実部、虚部の順で比較する設定。
 @details 引数なし。 戻り値なし。
 @code{.c}
 ccmp_set_real_imag();
 @endcode
 @see cmulti.c
 @endif
 */
void ccmp_set_real_imag()
{
  __cmulti_cmp_order=0;
}

/**
 @if en
 @brief Order by magnitude then angle.
 @details No arguments. No return value.
 @code{.c}
 ccmp_set_abs_arg();
 @endcode
 @see cmulti.c
 @else
 @brief 絶対値、偏角の順で比較する設定。
 @details 引数なし。 戻り値なし。
 @code{.c}
 ccmp_set_abs_arg();
 @endcode
 @see cmulti.c
 @endif
 */
void ccmp_set_abs_arg()
{
  __cmulti_cmp_order=1;
}

/**
 @if en
 @brief Comparison mode, zero for Cartesian order.
 @return Comparison mode, zero for Cartesian order (int).
 @details No arguments.
 @code{.c}
 int result = ccmp_get_type();
 @endcode
 @see cmulti.c
 @else
 @brief 比較モード（ゼロは直交座標順）。
 @return 比較モード（ゼロは直交座標順）（int）。
 @details 引数なし。
 @code{.c}
 int result = ccmp_get_type();
 @endcode
 @see cmulti.c
 @endif
 */
int ccmp_get_type()
{
  return __cmulti_cmp_order;
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cmp_cc(x, y);
 @endcode
 @see ccmp_get_type(), cget_polar(), cmp_rr()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cmp_cc(x, y);
 @endcode
 @see ccmp_get_type(), cget_polar(), cmp_rr()
 @endif
 */
int cmp_cc(cmulti *x, cmulti *y)
{
  rmulti *xr=NULL,*yr=NULL,*xt=NULL,*yt=NULL;
  int value;
  if(ccmp_get_type()){
    RAc(xr,x); RAc(yr,y); RAc(xt,x); RAc(yt,y);
    cget_polar(xr,xt,x);
    cget_polar(yr,yt,y);
    value=cmp_rr(xr,yr);
    if(value==0){ value=cmp_rr(xt,yt); }
    RF(xr); RF(yr); RF(xt); RF(yt);
    return value;
  }else{
    value=cmp_rr(C_R(x),C_R(y));
    if(value!=0){ return value; }
    return cmp_rr(C_I(x),C_I(y));
  }
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double.
 @code{.c}
 int result = cmp_cz(x, y);
 @endcode
 @see cset_z(), cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = cmp_cz(x, y);
 @endcode
 @see cset_z(), cmp_cc()
 @endif
 */
int cmp_cz(cmulti *x, dcomplex y)
{
  int value;
  cmulti *a=NULL;
  CAc(a,x);
  cset_z(a,y); // a=y
  value=cmp_cc(x,a);
  CF(a);
  return value;
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double.
 @code{.c}
 int result = cmp_zc(x, y);
 @endcode
 @see cset_z(), cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = cmp_zc(x, y);
 @endcode
 @see cset_z(), cmp_cc()
 @endif
 */
int cmp_zc(dcomplex x, cmulti *y)
{
  int value;
  cmulti *a=NULL;
  CAc(a,y);
  cset_z(a,x); // a=x
  value=cmp_cc(a,y);
  CF(a);
  return value;
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cmp_cr(x, y);
 @endcode
 @see cset_r(), cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cmp_cr(x, y);
 @endcode
 @see cset_r(), cmp_cc()
 @endif
 */
int cmp_cr(cmulti *x, rmulti *y)
{
  int value;
  cmulti *a=NULL;
  CAc(a,x);
  cset_r(a,y); // a=y
  value=cmp_cc(x,a);
  CF(a);
  return value;
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cmp_rc(x, y);
 @endcode
 @see cset_r(), cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cmp_rc(x, y);
 @endcode
 @see cset_r(), cmp_cc()
 @endif
 */
int cmp_rc(rmulti *x, cmulti *y)
{
  int value;
  cmulti *a=NULL;
  CAc(a,y);
  cset_r(a,x); // a=x
  value=cmp_cc(a,y);
  CF(a);
  return value;
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double.
 @code{.c}
 int result = cmp_cd(x, y);
 @endcode
 @see cset_d(), cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = cmp_cd(x, y);
 @endcode
 @see cset_d(), cmp_cc()
 @endif
 */
int cmp_cd(cmulti *x, double y)
{
  int value;
  cmulti *a=NULL;
  CAc(a,x);
  cset_d(a,y); // a=y
  value=cmp_cc(x,a);
  CF(a);
  return value;
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double.
 @code{.c}
 int result = cmp_dc(x, y);
 @endcode
 @see cset_d(), cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = cmp_dc(x, y);
 @endcode
 @see cset_d(), cmp_cc()
 @endif
 */
int cmp_dc(double x, cmulti *y)
{
  int value;
  cmulti *a=NULL;
  CAc(a,y);
  cset_d(a,x); // a=x
  value=cmp_cc(a,y);
  CF(a);
  return value;
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double.
 @code{.c}
 int result = cmp_rz(x, y);
 @endcode
 @see cset_r(), cset_z(), cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = cmp_rz(x, y);
 @endcode
 @see cset_r(), cset_z(), cmp_cc()
 @endif
 */
int cmp_rz(rmulti *x, dcomplex y)
{
  int value;
  cmulti *a=NULL,*b=NULL;
  CAr(a,x); CAr(b,x);
  cset_r(a,x); // a=x
  cset_z(b,y); // b=y
  value=cmp_cc(a,b);
  CF(a);
  return value;
}

/**
 @if en
 @brief Compare real then imaginary parts, or radius then angle in polar mode.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double.
 @code{.c}
 int result = cmp_zr(x, y);
 @endcode
 @see cset_z(), cset_r(), cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = cmp_zr(x, y);
 @endcode
 @see cset_z(), cset_r(), cmp_cc()
 @endif
 */
int cmp_zr(dcomplex x, rmulti *y)
{
  int value;
  cmulti *a=NULL,*b=NULL;
  CAr(a,y); CAr(b,y);
  cset_z(a,x); // a=x
  cset_r(b,y); // b=y
  value=cmp_cc(a,b);
  CF(a);
  return value;
}

/**
 @if en
 @brief Test `(!cis_nan(x)&&!cis_nan(y)&&cmp_cc(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_cc(x, y);
 @endcode
 @see cmp_cc()
 @else
 @brief 判定式は `(!cis_nan(x)&&!cis_nan(y)&&cmp_cc(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_cc(x, y);
 @endcode
 @see cmp_cc()
 @endif
 */
int eq_cc(cmulti *x, cmulti *y)    { return (!cis_nan(x) && !cis_nan(y) && cmp_cc(x,y)==0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!zis_nan(y)&&cmp_cz(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_cz(x, y);
 @endcode
 @see cmp_cz()
 @else
 @brief 判定式は `(!cis_nan(x)&&!zis_nan(y)&&cmp_cz(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_cz(x, y);
 @endcode
 @see cmp_cz()
 @endif
 */
int eq_cz(cmulti *x, dcomplex y)   { return (!cis_nan(x) && !zis_nan(y) && cmp_cz(x,y)==0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!cis_nan(y)&&cmp_zc(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_zc(x, y);
 @endcode
 @see cmp_zc()
 @else
 @brief 判定式は `(!zis_nan(x)&&!cis_nan(y)&&cmp_zc(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_zc(x, y);
 @endcode
 @see cmp_zc()
 @endif
 */
int eq_zc(dcomplex x, cmulti *y)   { return (!zis_nan(x) && !cis_nan(y) && cmp_zc(x,y)==0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!ris_nan(y)&&cmp_cr(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_cr(x, y);
 @endcode
 @see cmp_cr()
 @else
 @brief 判定式は `(!cis_nan(x)&&!ris_nan(y)&&cmp_cr(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_cr(x, y);
 @endcode
 @see cmp_cr()
 @endif
 */
int eq_cr(cmulti *x, rmulti *y)    { return (!cis_nan(x) && !ris_nan(y) && cmp_cr(x,y)==0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!cis_nan(y)&&cmp_rc(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_rc(x, y);
 @endcode
 @see cmp_rc()
 @else
 @brief 判定式は `(!ris_nan(x)&&!cis_nan(y)&&cmp_rc(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_rc(x, y);
 @endcode
 @see cmp_rc()
 @endif
 */
int eq_rc(rmulti *x, cmulti *y)    { return (!ris_nan(x) && !cis_nan(y) && cmp_rc(x,y)==0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!dis_nan(y)&&cmp_cd(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_cd(x, y);
 @endcode
 @see cmp_cd()
 @else
 @brief 判定式は `(!cis_nan(x)&&!dis_nan(y)&&cmp_cd(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_cd(x, y);
 @endcode
 @see cmp_cd()
 @endif
 */
int eq_cd(cmulti *x, double y)     { return (!cis_nan(x) && !dis_nan(y) && cmp_cd(x,y)==0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!cis_nan(y)&&cmp_dc(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_dc(x, y);
 @endcode
 @see cmp_dc()
 @else
 @brief 判定式は `(!dis_nan(x)&&!cis_nan(y)&&cmp_dc(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_dc(x, y);
 @endcode
 @see cmp_dc()
 @endif
 */
int eq_dc(double x, cmulti *y)     { return (!dis_nan(x) && !cis_nan(y) && cmp_dc(x,y)==0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!zis_nan(y)&&cmp_rz(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_rz(x, y);
 @endcode
 @see cmp_rz()
 @else
 @brief 判定式は `(!ris_nan(x)&&!zis_nan(y)&&cmp_rz(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_rz(x, y);
 @endcode
 @see cmp_rz()
 @endif
 */
int eq_rz(rmulti *x, dcomplex y)   { return (!ris_nan(x) && !zis_nan(y) && cmp_rz(x,y)==0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!ris_nan(y)&&cmp_zr(x,y)==0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_zr(x, y);
 @endcode
 @see cmp_zr()
 @else
 @brief 判定式は `(!zis_nan(x)&&!ris_nan(y)&&cmp_zr(x,y)==0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_zr(x, y);
 @endcode
 @see cmp_zr()
 @endif
 */
int eq_zr(dcomplex x, rmulti *y)   { return (!zis_nan(x) && !ris_nan(y) && cmp_zr(x,y)==0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!cis_nan(y)&&cmp_cc(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ne_cc(x, y);
 @endcode
 @see cmp_cc()
 @else
 @brief 判定式は `(!cis_nan(x)&&!cis_nan(y)&&cmp_cc(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ne_cc(x, y);
 @endcode
 @see cmp_cc()
 @endif
 */
int ne_cc(cmulti *x, cmulti *y)    { return (!cis_nan(x) && !cis_nan(y) && cmp_cc(x,y)!=0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!zis_nan(y)&&cmp_cz(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ne_cz(x, y);
 @endcode
 @see cmp_cz()
 @else
 @brief 判定式は `(!cis_nan(x)&&!zis_nan(y)&&cmp_cz(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ne_cz(x, y);
 @endcode
 @see cmp_cz()
 @endif
 */
int ne_cz(cmulti *x, dcomplex y)   { return (!cis_nan(x) && !zis_nan(y) && cmp_cz(x,y)!=0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!cis_nan(y)&&cmp_zc(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ne_zc(x, y);
 @endcode
 @see cmp_zc()
 @else
 @brief 判定式は `(!zis_nan(x)&&!cis_nan(y)&&cmp_zc(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ne_zc(x, y);
 @endcode
 @see cmp_zc()
 @endif
 */
int ne_zc(dcomplex x, cmulti *y)   { return (!zis_nan(x) && !cis_nan(y) && cmp_zc(x,y)!=0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!ris_nan(y)&&cmp_cr(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ne_cr(x, y);
 @endcode
 @see cmp_cr()
 @else
 @brief 判定式は `(!cis_nan(x)&&!ris_nan(y)&&cmp_cr(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ne_cr(x, y);
 @endcode
 @see cmp_cr()
 @endif
 */
int ne_cr(cmulti *x, rmulti *y)    { return (!cis_nan(x) && !ris_nan(y) && cmp_cr(x,y)!=0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!cis_nan(y)&&cmp_rc(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ne_rc(x, y);
 @endcode
 @see cmp_rc()
 @else
 @brief 判定式は `(!ris_nan(x)&&!cis_nan(y)&&cmp_rc(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ne_rc(x, y);
 @endcode
 @see cmp_rc()
 @endif
 */
int ne_rc(rmulti *x, cmulti *y)    { return (!ris_nan(x) && !cis_nan(y) && cmp_rc(x,y)!=0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!dis_nan(y)&&cmp_cd(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ne_cd(x, y);
 @endcode
 @see cmp_cd()
 @else
 @brief 判定式は `(!cis_nan(x)&&!dis_nan(y)&&cmp_cd(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ne_cd(x, y);
 @endcode
 @see cmp_cd()
 @endif
 */
int ne_cd(cmulti *x, double y)     { return (!cis_nan(x) && !dis_nan(y) && cmp_cd(x,y)!=0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!cis_nan(y)&&cmp_dc(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ne_dc(x, y);
 @endcode
 @see cmp_dc()
 @else
 @brief 判定式は `(!dis_nan(x)&&!cis_nan(y)&&cmp_dc(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ne_dc(x, y);
 @endcode
 @see cmp_dc()
 @endif
 */
int ne_dc(double x, cmulti *y)     { return (!dis_nan(x) && !cis_nan(y) && cmp_dc(x,y)!=0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!zis_nan(y)&&cmp_rz(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ne_rz(x, y);
 @endcode
 @see cmp_rz()
 @else
 @brief 判定式は `(!ris_nan(x)&&!zis_nan(y)&&cmp_rz(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ne_rz(x, y);
 @endcode
 @see cmp_rz()
 @endif
 */
int ne_rz(rmulti *x, dcomplex y)   { return (!ris_nan(x) && !zis_nan(y) && cmp_rz(x,y)!=0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!ris_nan(y)&&cmp_zr(x,y)!=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ne_zr(x, y);
 @endcode
 @see cmp_zr()
 @else
 @brief 判定式は `(!zis_nan(x)&&!ris_nan(y)&&cmp_zr(x,y)!=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ne_zr(x, y);
 @endcode
 @see cmp_zr()
 @endif
 */
int ne_zr(dcomplex x, rmulti *y)   { return (!zis_nan(x) && !ris_nan(y) && cmp_zr(x,y)!=0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!cis_nan(y)&&cmp_cc(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_cc(x, y);
 @endcode
 @see cmp_cc()
 @else
 @brief 判定式は `(!cis_nan(x)&&!cis_nan(y)&&cmp_cc(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_cc(x, y);
 @endcode
 @see cmp_cc()
 @endif
 */
int gt_cc(cmulti *x, cmulti *y)    { return (!cis_nan(x) && !cis_nan(y) && cmp_cc(x,y)>0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!zis_nan(y)&&cmp_cz(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_cz(x, y);
 @endcode
 @see cmp_cz()
 @else
 @brief 判定式は `(!cis_nan(x)&&!zis_nan(y)&&cmp_cz(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_cz(x, y);
 @endcode
 @see cmp_cz()
 @endif
 */
int gt_cz(cmulti *x, dcomplex y)   { return (!cis_nan(x) && !zis_nan(y) && cmp_cz(x,y)>0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!cis_nan(y)&&cmp_zc(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_zc(x, y);
 @endcode
 @see cmp_zc()
 @else
 @brief 判定式は `(!zis_nan(x)&&!cis_nan(y)&&cmp_zc(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_zc(x, y);
 @endcode
 @see cmp_zc()
 @endif
 */
int gt_zc(dcomplex x, cmulti *y)   { return (!zis_nan(x) && !cis_nan(y) && cmp_zc(x,y)>0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!ris_nan(y)&&cmp_cr(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_cr(x, y);
 @endcode
 @see cmp_cr()
 @else
 @brief 判定式は `(!cis_nan(x)&&!ris_nan(y)&&cmp_cr(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_cr(x, y);
 @endcode
 @see cmp_cr()
 @endif
 */
int gt_cr(cmulti *x, rmulti *y)    { return (!cis_nan(x) && !ris_nan(y) && cmp_cr(x,y)>0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!cis_nan(y)&&cmp_rc(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_rc(x, y);
 @endcode
 @see cmp_rc()
 @else
 @brief 判定式は `(!ris_nan(x)&&!cis_nan(y)&&cmp_rc(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_rc(x, y);
 @endcode
 @see cmp_rc()
 @endif
 */
int gt_rc(rmulti *x, cmulti *y)    { return (!ris_nan(x) && !cis_nan(y) && cmp_rc(x,y)>0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!dis_nan(y)&&cmp_cd(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_cd(x, y);
 @endcode
 @see cmp_cd()
 @else
 @brief 判定式は `(!cis_nan(x)&&!dis_nan(y)&&cmp_cd(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_cd(x, y);
 @endcode
 @see cmp_cd()
 @endif
 */
int gt_cd(cmulti *x, double y)     { return (!cis_nan(x) && !dis_nan(y) && cmp_cd(x,y)>0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!cis_nan(y)&&cmp_dc(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_dc(x, y);
 @endcode
 @see cmp_dc()
 @else
 @brief 判定式は `(!dis_nan(x)&&!cis_nan(y)&&cmp_dc(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_dc(x, y);
 @endcode
 @see cmp_dc()
 @endif
 */
int gt_dc(double x, cmulti *y)     { return (!dis_nan(x) && !cis_nan(y) && cmp_dc(x,y)>0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!zis_nan(y)&&cmp_rz(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_rz(x, y);
 @endcode
 @see cmp_rz()
 @else
 @brief 判定式は `(!ris_nan(x)&&!zis_nan(y)&&cmp_rz(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_rz(x, y);
 @endcode
 @see cmp_rz()
 @endif
 */
int gt_rz(rmulti *x, dcomplex y)   { return (!ris_nan(x) && !zis_nan(y) && cmp_rz(x,y)>0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!ris_nan(y)&&cmp_zr(x,y)>0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_zr(x, y);
 @endcode
 @see cmp_zr()
 @else
 @brief 判定式は `(!zis_nan(x)&&!ris_nan(y)&&cmp_zr(x,y)>0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_zr(x, y);
 @endcode
 @see cmp_zr()
 @endif
 */
int gt_zr(dcomplex x, rmulti *y)   { return (!zis_nan(x) && !ris_nan(y) && cmp_zr(x,y)>0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!cis_nan(y)&&cmp_cc(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_cc(x, y);
 @endcode
 @see cmp_cc()
 @else
 @brief 判定式は `(!cis_nan(x)&&!cis_nan(y)&&cmp_cc(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_cc(x, y);
 @endcode
 @see cmp_cc()
 @endif
 */
int ge_cc(cmulti *x, cmulti *y)    { return (!cis_nan(x) && !cis_nan(y) && cmp_cc(x,y)>=0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!zis_nan(y)&&cmp_cz(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_cz(x, y);
 @endcode
 @see cmp_cz()
 @else
 @brief 判定式は `(!cis_nan(x)&&!zis_nan(y)&&cmp_cz(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_cz(x, y);
 @endcode
 @see cmp_cz()
 @endif
 */
int ge_cz(cmulti *x, dcomplex y)   { return (!cis_nan(x) && !zis_nan(y) && cmp_cz(x,y)>=0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!cis_nan(y)&&cmp_zc(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_zc(x, y);
 @endcode
 @see cmp_zc()
 @else
 @brief 判定式は `(!zis_nan(x)&&!cis_nan(y)&&cmp_zc(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_zc(x, y);
 @endcode
 @see cmp_zc()
 @endif
 */
int ge_zc(dcomplex x, cmulti *y)   { return (!zis_nan(x) && !cis_nan(y) && cmp_zc(x,y)>=0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!ris_nan(y)&&cmp_cr(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_cr(x, y);
 @endcode
 @see cmp_cr()
 @else
 @brief 判定式は `(!cis_nan(x)&&!ris_nan(y)&&cmp_cr(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_cr(x, y);
 @endcode
 @see cmp_cr()
 @endif
 */
int ge_cr(cmulti *x, rmulti *y)    { return (!cis_nan(x) && !ris_nan(y) && cmp_cr(x,y)>=0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!cis_nan(y)&&cmp_rc(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_rc(x, y);
 @endcode
 @see cmp_rc()
 @else
 @brief 判定式は `(!ris_nan(x)&&!cis_nan(y)&&cmp_rc(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_rc(x, y);
 @endcode
 @see cmp_rc()
 @endif
 */
int ge_rc(rmulti *x, cmulti *y)    { return (!ris_nan(x) && !cis_nan(y) && cmp_rc(x,y)>=0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!dis_nan(y)&&cmp_cd(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_cd(x, y);
 @endcode
 @see cmp_cd()
 @else
 @brief 判定式は `(!cis_nan(x)&&!dis_nan(y)&&cmp_cd(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_cd(x, y);
 @endcode
 @see cmp_cd()
 @endif
 */
int ge_cd(cmulti *x, double y)     { return (!cis_nan(x) && !dis_nan(y) && cmp_cd(x,y)>=0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!cis_nan(y)&&cmp_dc(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_dc(x, y);
 @endcode
 @see cmp_dc()
 @else
 @brief 判定式は `(!dis_nan(x)&&!cis_nan(y)&&cmp_dc(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_dc(x, y);
 @endcode
 @see cmp_dc()
 @endif
 */
int ge_dc(double x, cmulti *y)     { return (!dis_nan(x) && !cis_nan(y) && cmp_dc(x,y)>=0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!zis_nan(y)&&cmp_rz(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_rz(x, y);
 @endcode
 @see cmp_rz()
 @else
 @brief 判定式は `(!ris_nan(x)&&!zis_nan(y)&&cmp_rz(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_rz(x, y);
 @endcode
 @see cmp_rz()
 @endif
 */
int ge_rz(rmulti *x, dcomplex y)   { return (!ris_nan(x) && !zis_nan(y) && cmp_rz(x,y)>=0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!ris_nan(y)&&cmp_zr(x,y)>=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_zr(x, y);
 @endcode
 @see cmp_zr()
 @else
 @brief 判定式は `(!zis_nan(x)&&!ris_nan(y)&&cmp_zr(x,y)>=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_zr(x, y);
 @endcode
 @see cmp_zr()
 @endif
 */
int ge_zr(dcomplex x, rmulti *y)   { return (!zis_nan(x) && !ris_nan(y) && cmp_zr(x,y)>=0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!cis_nan(y)&&cmp_cc(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_cc(x, y);
 @endcode
 @see cmp_cc()
 @else
 @brief 判定式は `(!cis_nan(x)&&!cis_nan(y)&&cmp_cc(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_cc(x, y);
 @endcode
 @see cmp_cc()
 @endif
 */
int lt_cc(cmulti *x, cmulti *y)    { return (!cis_nan(x) && !cis_nan(y) && cmp_cc(x,y)<0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!zis_nan(y)&&cmp_cz(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_cz(x, y);
 @endcode
 @see cmp_cz()
 @else
 @brief 判定式は `(!cis_nan(x)&&!zis_nan(y)&&cmp_cz(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_cz(x, y);
 @endcode
 @see cmp_cz()
 @endif
 */
int lt_cz(cmulti *x, dcomplex y)   { return (!cis_nan(x) && !zis_nan(y) && cmp_cz(x,y)<0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!cis_nan(y)&&cmp_zc(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_zc(x, y);
 @endcode
 @see cmp_zc()
 @else
 @brief 判定式は `(!zis_nan(x)&&!cis_nan(y)&&cmp_zc(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_zc(x, y);
 @endcode
 @see cmp_zc()
 @endif
 */
int lt_zc(dcomplex x, cmulti *y)   { return (!zis_nan(x) && !cis_nan(y) && cmp_zc(x,y)<0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!ris_nan(y)&&cmp_cr(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_cr(x, y);
 @endcode
 @see cmp_cr()
 @else
 @brief 判定式は `(!cis_nan(x)&&!ris_nan(y)&&cmp_cr(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_cr(x, y);
 @endcode
 @see cmp_cr()
 @endif
 */
int lt_cr(cmulti *x, rmulti *y)    { return (!cis_nan(x) && !ris_nan(y) && cmp_cr(x,y)<0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!cis_nan(y)&&cmp_rc(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_rc(x, y);
 @endcode
 @see cmp_rc()
 @else
 @brief 判定式は `(!ris_nan(x)&&!cis_nan(y)&&cmp_rc(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_rc(x, y);
 @endcode
 @see cmp_rc()
 @endif
 */
int lt_rc(rmulti *x, cmulti *y)    { return (!ris_nan(x) && !cis_nan(y) && cmp_rc(x,y)<0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!dis_nan(y)&&cmp_cd(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_cd(x, y);
 @endcode
 @see cmp_cd()
 @else
 @brief 判定式は `(!cis_nan(x)&&!dis_nan(y)&&cmp_cd(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_cd(x, y);
 @endcode
 @see cmp_cd()
 @endif
 */
int lt_cd(cmulti *x, double y)     { return (!cis_nan(x) && !dis_nan(y) && cmp_cd(x,y)<0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!cis_nan(y)&&cmp_dc(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_dc(x, y);
 @endcode
 @see cmp_dc()
 @else
 @brief 判定式は `(!dis_nan(x)&&!cis_nan(y)&&cmp_dc(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_dc(x, y);
 @endcode
 @see cmp_dc()
 @endif
 */
int lt_dc(double x, cmulti *y)     { return (!dis_nan(x) && !cis_nan(y) && cmp_dc(x,y)<0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!zis_nan(y)&&cmp_rz(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_rz(x, y);
 @endcode
 @see cmp_rz()
 @else
 @brief 判定式は `(!ris_nan(x)&&!zis_nan(y)&&cmp_rz(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_rz(x, y);
 @endcode
 @see cmp_rz()
 @endif
 */
int lt_rz(rmulti *x, dcomplex y)   { return (!ris_nan(x) && !zis_nan(y) && cmp_rz(x,y)<0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!ris_nan(y)&&cmp_zr(x,y)<0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_zr(x, y);
 @endcode
 @see cmp_zr()
 @else
 @brief 判定式は `(!zis_nan(x)&&!ris_nan(y)&&cmp_zr(x,y)<0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_zr(x, y);
 @endcode
 @see cmp_zr()
 @endif
 */
int lt_zr(dcomplex x, rmulti *y)   { return (!zis_nan(x) && !ris_nan(y) && cmp_zr(x,y)<0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!cis_nan(y)&&cmp_cc(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_cc(x, y);
 @endcode
 @see cmp_cc()
 @else
 @brief 判定式は `(!cis_nan(x)&&!cis_nan(y)&&cmp_cc(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_cc(x, y);
 @endcode
 @see cmp_cc()
 @endif
 */
int le_cc(cmulti *x, cmulti *y)    { return (!cis_nan(x) && !cis_nan(y) && cmp_cc(x,y)<=0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!zis_nan(y)&&cmp_cz(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_cz(x, y);
 @endcode
 @see cmp_cz()
 @else
 @brief 判定式は `(!cis_nan(x)&&!zis_nan(y)&&cmp_cz(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_cz(x, y);
 @endcode
 @see cmp_cz()
 @endif
 */
int le_cz(cmulti *x, dcomplex y)   { return (!cis_nan(x) && !zis_nan(y) && cmp_cz(x,y)<=0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!cis_nan(y)&&cmp_zc(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_zc(x, y);
 @endcode
 @see cmp_zc()
 @else
 @brief 判定式は `(!zis_nan(x)&&!cis_nan(y)&&cmp_zc(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_zc(x, y);
 @endcode
 @see cmp_zc()
 @endif
 */
int le_zc(dcomplex x, cmulti *y)   { return (!zis_nan(x) && !cis_nan(y) && cmp_zc(x,y)<=0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!ris_nan(y)&&cmp_cr(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_cr(x, y);
 @endcode
 @see cmp_cr()
 @else
 @brief 判定式は `(!cis_nan(x)&&!ris_nan(y)&&cmp_cr(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_cr(x, y);
 @endcode
 @see cmp_cr()
 @endif
 */
int le_cr(cmulti *x, rmulti *y)    { return (!cis_nan(x) && !ris_nan(y) && cmp_cr(x,y)<=0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!cis_nan(y)&&cmp_rc(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_rc(x, y);
 @endcode
 @see cmp_rc()
 @else
 @brief 判定式は `(!ris_nan(x)&&!cis_nan(y)&&cmp_rc(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_rc(x, y);
 @endcode
 @see cmp_rc()
 @endif
 */
int le_rc(rmulti *x, cmulti *y)    { return (!ris_nan(x) && !cis_nan(y) && cmp_rc(x,y)<=0); }
/**
 @if en
 @brief Test `(!cis_nan(x)&&!dis_nan(y)&&cmp_cd(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_cd(x, y);
 @endcode
 @see cmp_cd()
 @else
 @brief 判定式は `(!cis_nan(x)&&!dis_nan(y)&&cmp_cd(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_cd(x, y);
 @endcode
 @see cmp_cd()
 @endif
 */
int le_cd(cmulti *x, double y)     { return (!cis_nan(x) && !dis_nan(y) && cmp_cd(x,y)<=0); }
/**
 @if en
 @brief Test `(!dis_nan(x)&&!cis_nan(y)&&cmp_dc(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_dc(x, y);
 @endcode
 @see cmp_dc()
 @else
 @brief 判定式は `(!dis_nan(x)&&!cis_nan(y)&&cmp_dc(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_dc(x, y);
 @endcode
 @see cmp_dc()
 @endif
 */
int le_dc(double x, cmulti *y)     { return (!dis_nan(x) && !cis_nan(y) && cmp_dc(x,y)<=0); }
/**
 @if en
 @brief Test `(!ris_nan(x)&&!zis_nan(y)&&cmp_rz(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_rz(x, y);
 @endcode
 @see cmp_rz()
 @else
 @brief 判定式は `(!ris_nan(x)&&!zis_nan(y)&&cmp_rz(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_rz(x, y);
 @endcode
 @see cmp_rz()
 @endif
 */
int le_rz(rmulti *x, dcomplex y)   { return (!ris_nan(x) && !zis_nan(y) && cmp_rz(x,y)<=0); }
/**
 @if en
 @brief Test `(!zis_nan(x)&&!ris_nan(y)&&cmp_zr(x,y)<=0)`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_zr(x, y);
 @endcode
 @see cmp_zr()
 @else
 @brief 判定式は `(!zis_nan(x)&&!ris_nan(y)&&cmp_zr(x,y)<=0)`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_zr(x, y);
 @endcode
 @see cmp_zr()
 @endif
 */
int le_zr(dcomplex x, rmulti *y)   { return (!zis_nan(x) && !ris_nan(y) && cmp_zr(x,y)<=0); }

/**
 @if en
 @brief Three-way comparison `|x| vs |y|`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cmp_abs_cc(x, y);
 @endcode
 @see rabs2_c(), cmp_rr()
 @else
 @brief 三方向比較 `|x| vs |y|`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cmp_abs_cc(x, y);
 @endcode
 @see rabs2_c(), cmp_rr()
 @endif
 */
int cmp_abs_cc(cmulti *x, cmulti *y)
{
  int value;  
  rmulti *ax=NULL,*ay=NULL;
  RAc(ax,x); RAc(ay,y);
  rabs2_c(ax,x); // ax=abs(x)
  rabs2_c(ay,y); // ay=abs(y)
  value=cmp_rr(ax,ay);
  RF(ax); RF(ay);  
  return value;
}

/**
 @if en
 @brief Test `cis_number(x)&&cis_number(y)&&cmp_abs_cc(x,y)==0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare squared magnitudes at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 eq_abs_cc(x, y);
 @endcode
 @see cmp_abs_cc()
 @else
 @brief 判定式は `cis_number(x)&&cis_number(y)&&cmp_abs_cc(x,y)==0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値の二乗を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 eq_abs_cc(x, y);
 @endcode
 @see cmp_abs_cc()
 @endif
 */
int eq_abs_cc(cmulti *x, cmulti *y) { return cis_number(x) && cis_number(y) && cmp_abs_cc(x,y)==0; }
/**
 @if en
 @brief Test `cis_number(x)&&cis_number(y)&&cmp_abs_cc(x,y)>0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare squared magnitudes at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 gt_abs_cc(x, y);
 @endcode
 @see cmp_abs_cc()
 @else
 @brief 判定式は `cis_number(x)&&cis_number(y)&&cmp_abs_cc(x,y)>0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値の二乗を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 gt_abs_cc(x, y);
 @endcode
 @see cmp_abs_cc()
 @endif
 */
int gt_abs_cc(cmulti *x, cmulti *y) { return cis_number(x) && cis_number(y) && cmp_abs_cc(x,y)>0;  }
/**
 @if en
 @brief Test `cis_number(x)&&cis_number(y)&&cmp_abs_cc(x,y)>=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare squared magnitudes at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 ge_abs_cc(x, y);
 @endcode
 @see cmp_abs_cc()
 @else
 @brief 判定式は `cis_number(x)&&cis_number(y)&&cmp_abs_cc(x,y)>=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値の二乗を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 ge_abs_cc(x, y);
 @endcode
 @see cmp_abs_cc()
 @endif
 */
int ge_abs_cc(cmulti *x, cmulti *y) { return cis_number(x) && cis_number(y) && cmp_abs_cc(x,y)>=0; }
/**
 @if en
 @brief Test `cis_number(x)&&cis_number(y)&&cmp_abs_cc(x,y)<0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare squared magnitudes at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 lt_abs_cc(x, y);
 @endcode
 @see cmp_abs_cc()
 @else
 @brief 判定式は `cis_number(x)&&cis_number(y)&&cmp_abs_cc(x,y)<0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値の二乗を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 lt_abs_cc(x, y);
 @endcode
 @see cmp_abs_cc()
 @endif
 */
int lt_abs_cc(cmulti *x, cmulti *y) { return cis_number(x) && cis_number(y) && cmp_abs_cc(x,y)<0;  }
/**
 @if en
 @brief Test `cis_number(x)&&cis_number(y)&&cmp_abs_cc(x,y)<=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare squared magnitudes at the respective operand precisions. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 le_abs_cc(x, y);
 @endcode
 @see cmp_abs_cc()
 @else
 @brief 判定式は `cis_number(x)&&cis_number(y)&&cmp_abs_cc(x,y)<=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 各入力の精度で絶対値の二乗を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 le_abs_cc(x, y);
 @endcode
 @see cmp_abs_cc()
 @endif
 */
int le_abs_cc(cmulti *x, cmulti *y) { return cis_number(x) && cis_number(y) && cmp_abs_cc(x,y)<=0; }
/**
 @if en
 @brief Evaluate the predicate `cis_number(x)&&cis_number(y)&&eq_rr(C_R(x),C_R(y))&&eq_rr(C_I(x),C_I(y))`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = ceq_cc(x, y);
 @endcode
 @see cis_number(), eq_rr()
 @else
 @brief 条件判定 `cis_number(x)&&cis_number(y)&&eq_rr(C_R(x),C_R(y))&&eq_rr(C_I(x),C_I(y))`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = ceq_cc(x, y);
 @endcode
 @see cis_number(), eq_rr()
 @endif
 */
int ceq_cc(cmulti *x, cmulti *y){ return cis_number(x) && cis_number(y) && eq_rr(C_R(x),C_R(y)) && eq_rr(C_I(x),C_I(y)); }
/**
 @if en
 @brief Evaluate the predicate `cis_number(x)&&cis_number(y)&&gt_rr(C_R(x),C_R(y))&&gt_rr(C_I(x),C_I(y))`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cgt_cc(x, y);
 @endcode
 @see cis_number(), gt_rr()
 @else
 @brief 条件判定 `cis_number(x)&&cis_number(y)&&gt_rr(C_R(x),C_R(y))&&gt_rr(C_I(x),C_I(y))`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cgt_cc(x, y);
 @endcode
 @see cis_number(), gt_rr()
 @endif
 */
int cgt_cc(cmulti *x, cmulti *y){ return cis_number(x) && cis_number(y) && gt_rr(C_R(x),C_R(y)) && gt_rr(C_I(x),C_I(y)); }
/**
 @if en
 @brief Evaluate the predicate `cis_number(x)&&cis_number(y)&&ge_rr(C_R(x),C_R(y))&&ge_rr(C_I(x),C_I(y))`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cge_cc(x, y);
 @endcode
 @see cis_number(), ge_rr()
 @else
 @brief 条件判定 `cis_number(x)&&cis_number(y)&&ge_rr(C_R(x),C_R(y))&&ge_rr(C_I(x),C_I(y))`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cge_cc(x, y);
 @endcode
 @see cis_number(), ge_rr()
 @endif
 */
int cge_cc(cmulti *x, cmulti *y){ return cis_number(x) && cis_number(y) && ge_rr(C_R(x),C_R(y)) && ge_rr(C_I(x),C_I(y)); }
/**
 @if en
 @brief Evaluate the predicate `cis_number(x)&&cis_number(y)&&lt_rr(C_R(x),C_R(y))&&lt_rr(C_I(x),C_I(y))`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = clt_cc(x, y);
 @endcode
 @see cis_number(), lt_rr()
 @else
 @brief 条件判定 `cis_number(x)&&cis_number(y)&&lt_rr(C_R(x),C_R(y))&&lt_rr(C_I(x),C_I(y))`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = clt_cc(x, y);
 @endcode
 @see cis_number(), lt_rr()
 @endif
 */
int clt_cc(cmulti *x, cmulti *y){ return cis_number(x) && cis_number(y) && lt_rr(C_R(x),C_R(y)) && lt_rr(C_I(x),C_I(y)); }
/**
 @if en
 @brief Evaluate the predicate `cis_number(x)&&cis_number(y)&&le_rr(C_R(x),C_R(y))&&le_rr(C_I(x),C_I(y))`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = cle_cc(x, y);
 @endcode
 @see cis_number(), le_rr()
 @else
 @brief 条件判定 `cis_number(x)&&cis_number(y)&&le_rr(C_R(x),C_R(y))&&le_rr(C_I(x),C_I(y))`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = cle_cc(x, y);
 @endcode
 @see cis_number(), le_rr()
 @endif
 */
int cle_cc(cmulti *x, cmulti *y){ return cis_number(x) && cis_number(y) && le_rr(C_R(x),C_R(y)) && le_rr(C_I(x),C_I(y)); }

/** @} */

//EOF
