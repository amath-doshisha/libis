/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <float.h>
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

#define RAr(X,P) ((X)=libis_rallocate_prec(libis_rget_prec(P)))
#define RAc(X,P) ((X)=libis_rallocate_prec(libis_cget_prec(P)))
#define RF(X) ((X)=libis_rmfree(X))
#define CAr(X,P) ((X)=libis_callocate_prec(libis_rget_prec(P)))
#define CAc(X,P) ((X)=libis_callocate_prec(libis_cget_prec(P)))
#define CF(X) ((X)=libis_cmfree(X))

/////////////////////////////////////////////////////////

/** @name cmulti型の初期化に関する関数 */
/** @{ */

/**
 @if en
 @brief Allocate a complex value with both components set to NaN at default precision.
 @return Owned value. Release once with libis_cmfree().
 @details No arguments. Failure path: LIBIS_FAIL.
 @code{.c}
 cmulti * result = libis_callocate();
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief 既定精度で複素数を確保し両成分を NaN で初期化する。
 @return 呼出側所有。libis_cmfree() で一度だけ解放する。
 @details 引数なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti * result = libis_callocate();
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
cmulti *libis_callocate(void)
{
  cmulti *x=libis_try_complex(mpfr_get_default_prec(),NULL,NULL);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate a complex value with both components set to NaN at the specified precision.
 @param[in] prec Valid significand precision in bits.
 @return Owned value. Release once with libis_cmfree().
 @details Arguments are passed by value. Failure path: LIBIS_FAIL.
 @code{.c}
 cmulti * result = libis_callocate_prec(prec);
 @endcode
 @see cmulti.c
 @else
 @brief 指定精度で複素数を確保し両成分を NaN で初期化する。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側所有。libis_cmfree() で一度だけ解放する。
 @details 引数は値渡し。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti * result = libis_callocate_prec(prec);
 @endcode
 @see cmulti.c
 @endif
 */
cmulti *libis_callocate_prec(int prec)
{
  cmulti *x=libis_try_complex(prec,NULL,NULL);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Copy both components of y with their individual precisions.
 @param[in] y Operand y.
 @return Owned value. Release once with libis_cmfree().
 @details Use caller-owned initialized objects. Keep writable storage distinct. Failure path: LIBIS_FAIL.
 @code{.c}
 cmulti * result = libis_callocate_clone(y);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief y の両成分をそれぞれの精度で複製する。
 @param[in] y 被演算数 y。
 @return 呼出側所有。libis_cmfree() で一度だけ解放する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti * result = libis_callocate_clone(y);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
cmulti *libis_callocate_clone(cmulti *y)
{
  if(!y) LIBIS_FAIL();
  cmulti *x=libis_try_complex(mpfr_get_default_prec(),y,NULL);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Copy y at its own precision and set the imaginary part to zero at default precision.
 @param[in] y Operand y.
 @return Owned value. Release once with libis_cmfree().
 @details Use caller-owned initialized objects. Keep writable storage distinct. Failure path: LIBIS_FAIL.
 @code{.c}
 cmulti * result = libis_callocate_clone_r(y);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief 実部は y と同じ精度で複製し、虚部は既定精度のゼロにする。
 @param[in] y 被演算数 y。
 @return 呼出側所有。libis_cmfree() で一度だけ解放する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti * result = libis_callocate_clone_r(y);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
cmulti *libis_callocate_clone_r(rmulti *y)
{
  if(!y) LIBIS_FAIL();
  cmulti *x=libis_try_complex(mpfr_get_default_prec(),NULL,y);
  if(!x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Release both components and their container.
 @param[in] x Owned scalar or NULL.
 @return NULL. All aliases become invalid.
 @details No rounding.
 @code{.c}
 libis_cmfree(x);
 @endcode
 @see libis_rmfree()
 @else
 @brief 両成分とその格納領域を解放。
 @param[in] x 所有する値または NULL。
 @return NULL。別名参照も無効になる。
 @details 丸めなし。
 @code{.c}
 libis_cmfree(x);
 @endcode
 @see libis_rmfree()
 @endif
 */
cmulti *libis_cmfree(cmulti *x)
{
  if(x==NULL) return NULL; 
  C_R(x)=libis_rmfree(C_R(x));
  C_I(x)=libis_rmfree(C_I(x));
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
 libis_cround(x, prec);
 @endcode
 @see libis_rround()
 @else
 @brief 丸めを伴う精度変更。
 @param[in,out] x 更新対象。
 @param[in] prec 有効な仮数精度（ビット）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。
 @code{.c}
 libis_cround(x, prec);
 @endcode
 @see libis_rround()
 @endif
 */
void libis_cround(cmulti *x, int prec)
{
  libis_rround(C_R(x),prec);
  libis_rround(C_I(x),prec);
}

/**
 @if en
 @brief Copy value and precision.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value.
 @code{.c}
 libis_cclone_c(y, x);
 @endcode
 @see libis_rclone_r()
 @else
 @brief 値と精度の複製。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。
 @code{.c}
 libis_cclone_c(y, x);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_cclone_c(cmulti *y, cmulti *x)
{
  libis_rclone_r(C_R(y),C_R(x));
  libis_rclone_r(C_I(y),C_I(x));
}

/**
 @if en
 @brief Copy the value and precision of x into the real part. Zero the imaginary part without changing its precision.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value.
 @code{.c}
 libis_cclone_r(y, x);
 @endcode
 @see libis_rclone_r(), libis_rset_zero()
 @else
 @brief 実部に x の値と精度を複製し、虚部は精度を保ってゼロにする。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。
 @code{.c}
 libis_cclone_r(y, x);
 @endcode
 @see libis_rclone_r(), libis_rset_zero()
 @endif
 */
void libis_cclone_r(cmulti *y, rmulti *x)
{
  libis_rclone_r(C_R(y),x);
  libis_rset_zero(C_I(y));
}

/**
 @if en
 @brief Copy value and precision.
 @param[out] y Result storage.
 @param[in] x_r Real part.
 @param[in] x_i Imaginary part.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value.
 @code{.c}
 libis_cclone_rr(y, x_r, x_i);
 @endcode
 @see libis_rclone_r()
 @else
 @brief 値と精度の複製。
 @param[out] y 結果の格納先。
 @param[in] x_r 実部。
 @param[in] x_i 虚部。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。
 @code{.c}
 libis_cclone_rr(y, x_r, x_i);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_cclone_rr(cmulti *y, rmulti *x_r, rmulti *x_i)
{
  libis_rclone_r(C_R(y),x_r);
  libis_rclone_r(C_I(y),x_i);
}

/**
 @if en
 @brief Exchange values and component precisions.
 @param[in,out] x Value to update.
 @param[in,out] y Value to update.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cswap(x, y);
 @endcode
 @see libis_rswap()
 @else
 @brief 値と各成分の精度を交換する。
 @param[in,out] x 更新対象。
 @param[in,out] y 更新対象。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cswap(x, y);
 @endcode
 @see libis_rswap()
 @endif
 */
void libis_cswap(cmulti *x, cmulti *y)
{
  libis_rswap(C_R(x),C_R(y));
  libis_rswap(C_I(x),C_I(y));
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
 int result = libis_cget_prec(x);
 @endcode
 @see libis_rget_prec()
 @else
 @brief 成分精度の最大値（ビット）。
 @param[in] x 入力値。
 @return 成分精度の最大値（ビット）（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cget_prec(x);
 @endcode
 @see libis_rget_prec()
 @endif
 */
int libis_cget_prec(cmulti *x)
{
  int pr,pi;
  pr=libis_rget_prec(C_R(x));
  pi=libis_rget_prec(C_I(x));
  return pr>=pi?pr:pi;
}

/**
 @if en
 @brief Binary exponent of the larger absolute component, clamped to int. Zero and nonfinite inputs give zero.
 @param[in] x Input value.
 @return Binary exponent (int).
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cget_exp(x);
 @endcode
 @see libis_rget_exp()
 @else
 @brief 絶対値の大きい成分の二進指数を int の範囲に制限して返す。零と非有限値では零。
 @param[in] x 入力値。
 @return 二進指数（int）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cget_exp(x);
 @endcode
 @see libis_rget_exp()
 @endif
 */
int libis_cget_exp(cmulti *x)
{
  int pr,pi;
  if(!libis_cis_number(x)) return 0;
  if(mpfr_zero_p(C_R(x))) return libis_rget_exp(C_I(x));
  if(mpfr_zero_p(C_I(x))) return libis_rget_exp(C_R(x));
  pr=libis_rget_exp(C_R(x));
  pi=libis_rget_exp(C_I(x));
  return pr>=pi?pr:pi;
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name cmulti型のメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief Evaluate the predicate `(libis_ris_nan(C_R(x))||libis_ris_nan(C_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cis_nan(x);
 @endcode
 @see libis_ris_nan()
 @else
 @brief 条件判定 `(libis_ris_nan(C_R(x))||libis_ris_nan(C_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cis_nan(x);
 @endcode
 @see libis_ris_nan()
 @endif
 */
int libis_cis_nan(cmulti *x){
  return (libis_ris_nan(C_R(x)) || libis_ris_nan(C_I(x)));
}

/**
 @if en
 @brief Evaluate the predicate `(libis_ris_inf(C_R(x))||libis_ris_inf(C_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cis_inf(x);
 @endcode
 @see libis_ris_inf()
 @else
 @brief 条件判定 `(libis_ris_inf(C_R(x))||libis_ris_inf(C_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cis_inf(x);
 @endcode
 @see libis_ris_inf()
 @endif
 */
int libis_cis_inf(cmulti *x){
  return (libis_ris_inf(C_R(x)) || libis_ris_inf(C_I(x)));
}

/**
 @if en
 @brief Evaluate the predicate `(libis_ris_number(C_R(x))&&libis_ris_number(C_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cis_number(x);
 @endcode
 @see libis_ris_number()
 @else
 @brief 条件判定 `(libis_ris_number(C_R(x))&&libis_ris_number(C_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cis_number(x);
 @endcode
 @see libis_ris_number()
 @endif
 */
int libis_cis_number(cmulti *x){
  return (libis_ris_number(C_R(x)) && libis_ris_number(C_I(x)));
}

/**
 @if en
 @brief Evaluate the predicate `libis_cis_number(x)`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cis_finite(x);
 @endcode
 @see cmulti.c
 @else
 @brief 条件判定 `libis_cis_number(x)`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cis_finite(x);
 @endcode
 @see cmulti.c
 @endif
 */
int libis_cis_finite(cmulti *x){
  return libis_cis_number(x);
}

/**
 @if en
 @brief Evaluate the predicate `(libis_cis_number(x)&&libis_ris_zero(C_R(x))&&libis_ris_zero(C_I(x)))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cis_zero(x);
 @endcode
 @see libis_cis_number(), libis_ris_zero()
 @else
 @brief 条件判定 `(libis_cis_number(x)&&libis_ris_zero(C_R(x))&&libis_ris_zero(C_I(x)))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cis_zero(x);
 @endcode
 @see libis_cis_number(), libis_ris_zero()
 @endif
 */
int libis_cis_zero(cmulti *x){
  return (libis_cis_number(x) && libis_ris_zero(C_R(x)) && libis_ris_zero(C_I(x)));
}

/**
 @if en
 @brief Evaluate the predicate `libis_cis_number(x)&&libis_ris_zero(C_I(x))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cis_real(x);
 @endcode
 @see libis_ris_zero()
 @else
 @brief 条件判定 `libis_cis_number(x)&&libis_ris_zero(C_I(x))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cis_real(x);
 @endcode
 @see libis_ris_zero()
 @endif
 */
int libis_cis_real(cmulti *x){
  return libis_cis_number(x) && libis_ris_zero(C_I(x));
}

/**
 @if en
 @brief Evaluate the predicate `libis_cis_number(x)&&libis_ris_zero(C_R(x))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cis_pure_imaginary(x);
 @endcode
 @see libis_ris_zero()
 @else
 @brief 条件判定 `libis_cis_number(x)&&libis_ris_zero(C_R(x))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cis_pure_imaginary(x);
 @endcode
 @see libis_ris_zero()
 @endif
 */
int libis_cis_pure_imaginary(cmulti *x){
  return libis_cis_number(x) && libis_ris_zero(C_R(x));
}

/**
 @if en
 @brief Evaluate the predicate `libis_cis_number(x)&&!libis_ris_zero(C_I(x))`.
 @param[in] x Input value.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cis_imaginary(x);
 @endcode
 @see libis_ris_zero()
 @else
 @brief 条件判定 `libis_cis_number(x)&&!libis_ris_zero(C_I(x))`。
 @param[in] x 入力値。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cis_imaginary(x);
 @endcode
 @see libis_ris_zero()
 @endif
 */
int libis_cis_imaginary(cmulti *x){
  return libis_cis_number(x) && !libis_ris_zero(C_I(x));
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
 libis_cbin_save(x, fid);
 @endcode
 @see libis_rbin_save()
 @else
 @brief スカラーのバイナリ保存。
 @param[in] x 入力値。
 @param[in] fid 呼出側で管理する開いたバイナリストリーム。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。
 @code{.c}
 libis_cbin_save(x, fid);
 @endcode
 @see libis_rbin_save()
 @endif
 */
void libis_cbin_save(cmulti *x, FILE *fid)
{
  libis_rbin_save(C_R(x),fid);
  libis_rbin_save(C_I(x),fid);
}

/**
 @if en
 @brief Read a binary scalar record.
 @param[in] fid Open binary stream retained by caller.
 @return Owned value. Release once with libis_cmfree().
 @details Use caller-owned initialized objects. Keep writable storage distinct. Failure path: LIBIS_FAIL.
 @code{.c}
 cmulti * result = libis_cbin_load(fid);
 @endcode
 @see libis_complex_read_record()
 @else
 @brief スカラーのバイナリ読込。
 @param[in] fid 呼出側で管理する開いたバイナリストリーム。
 @return 呼出側所有。libis_cmfree() で一度だけ解放する。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti * result = libis_cbin_load(fid);
 @endcode
 @see libis_complex_read_record()
 @endif
 */
cmulti *libis_cbin_load(FILE *fid)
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
 libis_cset_c(y, x);
 @endcode
 @see libis_rset_r()
 @else
 @brief 代入・型変換。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cset_c(y, x);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_cset_c(cmulti *y, cmulti *x)
{
  if(y==x){ return; }
  libis_rset_r(C_R(y),C_R(x));
  libis_rset_r(C_I(y),C_I(x));
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] x Result storage.
 @param[in] real Real part.
 @param[in] imag Imaginary part.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cset_dd(x, real, imag);
 @endcode
 @see libis_rset_d()
 @else
 @brief 代入・型変換。
 @param[out] x 結果の格納先。
 @param[in] real 実部。
 @param[in] imag 虚部。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cset_dd(x, real, imag);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_cset_dd(cmulti *x, double real, double imag)
{
  libis_rset_d(C_R(x),real);
  libis_rset_d(C_I(x),imag);
}

/**
 @if en
 @brief Assign signed infinity.
 @param[out] x Result storage.
 @param[in] sgn_r Sign for the real component.
 @param[in] sgn_i Sign for the imaginary component.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cset_inf(x, sgn_r, sgn_i);
 @endcode
 @see libis_rset_inf()
 @else
 @brief 符号付き無限大の設定。
 @param[out] x 結果の格納先。
 @param[in] sgn_r 実部の符号。
 @param[in] sgn_i 虚部の符号。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cset_inf(x, sgn_r, sgn_i);
 @endcode
 @see libis_rset_inf()
 @endif
 */
void libis_cset_inf(cmulti *x, int sgn_r, int sgn_i)
{
  libis_rset_inf(C_R(x),sgn_r);
  libis_rset_inf(C_I(x),sgn_i);
}

/**
 @if en
 @brief Assign NaN.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cset_nan(x);
 @endcode
 @see libis_rset_nan()
 @else
 @brief NaN の設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cset_nan(x);
 @endcode
 @see libis_rset_nan()
 @endif
 */
void libis_cset_nan(cmulti *x)
{
  libis_rset_nan(C_R(x));
  libis_rset_nan(C_I(x));
}

/**
 @if en
 @brief Assign zero.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cset_zero(x);
 @endcode
 @see libis_rset_zero()
 @else
 @brief ゼロの設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cset_zero(x);
 @endcode
 @see libis_rset_zero()
 @endif
 */
void libis_cset_zero(cmulti *x)
{
  libis_rset_zero(C_R(x));
  libis_rset_zero(C_I(x));
}

/**
 @if en
 @brief Assign one.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cset_one(x);
 @endcode
 @see libis_rset_one(), libis_rset_zero()
 @else
 @brief 1 の設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cset_one(x);
 @endcode
 @see libis_rset_one(), libis_rset_zero()
 @endif
 */
void libis_cset_one(cmulti *x)
{
  libis_rset_one(C_R(x));
  libis_rset_zero(C_I(x));
}

/**
 @if en
 @brief Assign −1.
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cset_one_neg(x);
 @endcode
 @see libis_rset_one_neg(), libis_rset_zero()
 @else
 @brief −1 の設定。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cset_one_neg(x);
 @endcode
 @see libis_rset_one_neg(), libis_rset_zero()
 @endif
 */
void libis_cset_one_neg(cmulti *x)
{
  libis_rset_one_neg(C_R(x));
  libis_rset_zero(C_I(x));
}

/**
 @if en
 @brief Draw the real and imaginary parts separately from the closed interval [0,1].
 @param[out] x Result storage.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cset_rand(x);
 @endcode
 @see libis_rset_rand()
 @else
 @brief 閉区間 [0,1] の疑似乱数を実部と虚部に一つずつ設定する。
 @param[out] x 結果の格納先。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cset_rand(x);
 @endcode
 @see libis_rset_rand()
 @endif
 */
void libis_cset_rand(cmulti *x)
{
  libis_rset_rand(C_R(x));
  libis_rset_rand(C_I(x));
}

/**
 @if en
 @brief Convert to radius and angle `r = |z|, theta = arg(z)`.
 @param[out] r Radius.
 @param[out] theta Angle in radians.
 @param[in] z Operand z.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cget_polar(r, theta, z);
 @endcode
 @see libis_rabs_c(), libis_ratan2_rr()
 @else
 @brief 極座標への変換 `r = |z|, theta = arg(z)`。
 @param[out] r 動径。
 @param[out] theta 偏角（ラジアン）。
 @param[in] z 被演算数 z。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cget_polar(r, theta, z);
 @endcode
 @see libis_rabs_c(), libis_ratan2_rr()
 @endif
 */
void libis_cget_polar(rmulti *r, rmulti *theta, cmulti *z)
{
  libis_rabs_c(r,z);
  libis_ratan2_rr(theta,C_I(z),C_R(z));
}

/**
 @if en
 @brief Convert polar coordinates to Cartesian form `r * exp(i theta)`.
 @param[out] z Result storage.
 @param[in] r Polar radius.
 @param[in] theta Angle in radians.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cset_polar(z, r, theta);
 @endcode
 @see libis_rcos_r(), libis_rmul_rr(), libis_rsin_r()
 @else
 @brief 極座標から直交座標への変換 `r * exp(i theta)`。
 @param[out] z 結果の格納先。
 @param[in] r 極座標の動径。
 @param[in] theta 偏角（ラジアン）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cset_polar(z, r, theta);
 @endcode
 @see libis_rcos_r(), libis_rmul_rr(), libis_rsin_r()
 @endif
 */
void libis_cset_polar(cmulti *z, rmulti *r, rmulti *theta)
{
  rmulti *s=NULL,*c=NULL;
  RAc(s,z); RAc(c,z);
  libis_rcos_r(c,theta); libis_rmul_rr(C_R(z),r,c); // z.r=r*cos(theta)
  libis_rsin_r(s,theta); libis_rmul_rr(C_I(z),r,s); // z.i=r*sin(theta)
  RF(s); RF(c);
}

/** @} */

/////////////////////////////////////////////////////////

/** @name cmulti型の型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief Round a decimal value in the current mode or take the midpoint of explicit bounds.
 @param[out] x Result storage.
 @param[in] s NUL-terminated text.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cset_s(x, s);
 @endcode
 @see libis_cget_prec(), libis_callocate_prec(), libis_icset_s(), libis_irmid_r()
 @else
 @brief 十進数を現在の丸めモードで変換。上下限の指定時は中点を取る。
 @param[out] x 結果の格納先。
 @param[in] s NUL 終端文字列。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cset_s(x, s);
 @endcode
 @see libis_cget_prec(), libis_callocate_prec(), libis_icset_s(), libis_irmid_r()
 @endif
 */
void libis_cset_s(cmulti *x, char *s)
{
  int prec;
  cmulti *a0=NULL,*a1=NULL;
  strings *parts;
  NULL_EXC2(x,s);
  parts=libis_strings_split_complex_interval_parts(s);
  if(libis_strings_at(parts,2)==NULL){
    if(!libis_strings_at(parts,0) || mpfr_set_str(C_R(x),libis_strings_at(parts,0),10,libis_get_round_mode())){ libis_rset_nan(C_R(x)); }
    if(!libis_strings_at(parts,1) || mpfr_set_str(C_I(x),libis_strings_at(parts,1),10,libis_get_round_mode())){ libis_rset_nan(C_I(x)); }
    libis_strings_del(parts);
    return;
  }
  libis_strings_del(parts);
  prec=libis_cget_prec(x);
  a0=libis_callocate_prec(prec);
  a1=libis_callocate_prec(prec);
  libis_icset_s(a0,a1,s);
  libis_irmid_r(C_R(x),C_R(a0),C_R(a1));
  libis_irmid_r(C_I(x),C_I(a0),C_I(a1));
  libis_cmfree(a0); libis_cmfree(a1);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] x Result storage.
 @param[in] real Real part.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cset_i(x, real);
 @endcode
 @see libis_rset_i()
 @else
 @brief 代入・型変換。
 @param[out] x 結果の格納先。
 @param[in] real 実部。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cset_i(x, real);
 @endcode
 @see libis_rset_i()
 @endif
 */
void libis_cset_i(cmulti *x, int real)
{
  libis_rset_i(C_R(x),real);
  libis_rset_i(C_I(x),0);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] x Result storage.
 @param[in] real Real part.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cset_d(x, real);
 @endcode
 @see libis_rset_d()
 @else
 @brief 代入・型変換。
 @param[out] x 結果の格納先。
 @param[in] real 実部。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cset_d(x, real);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_cset_d(cmulti *x, double real)
{
  libis_rset_d(C_R(x),real);
  libis_rset_d(C_I(x),0);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y Result storage.
 @param[in] x_r Real part.
 @param[in] x_i Imaginary part.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cset_rr(y, x_r, x_i);
 @endcode
 @see libis_rset_r()
 @else
 @brief 代入・型変換。
 @param[out] y 結果の格納先。
 @param[in] x_r 実部。
 @param[in] x_i 虚部。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cset_rr(y, x_r, x_i);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_cset_rr(cmulti *y, rmulti *x_r, rmulti *x_i)
{
  libis_rset_r(C_R(y),x_r);
  libis_rset_r(C_I(y),x_i);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cset_r(y, x);
 @endcode
 @see libis_rset_r(), libis_rset_d()
 @else
 @brief 代入・型変換。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cset_r(y, x);
 @endcode
 @see libis_rset_r(), libis_rset_d()
 @endif
 */
void libis_cset_r(cmulti *y, rmulti *x)
{
  libis_rset_r  (C_R(y),x);
  libis_rset_d(C_I(y),0);
}

/**
 @if en
 @brief Assign or convert the operand.
 @param[out] x Result storage.
 @param[in] value Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cset_z(x, value);
 @endcode
 @see libis_rset_d()
 @else
 @brief 代入・型変換。
 @param[out] x 結果の格納先。
 @param[in] value 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cset_z(x, value);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_cset_z(cmulti *x, dcomplex value)
{
  libis_rset_d(C_R(x),Z_R(value));
  libis_rset_d(C_I(x),Z_I(value));
}


/**
 @if en
 @brief Double complex conversion.
 @param[in] x Input value.
 @return Double complex conversion (dcomplex).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double.
 @code{.c}
 dcomplex result = libis_cget_z(x);
 @endcode
 @see libis_rget_d()
 @else
 @brief 倍精度複素数への変換。
 @param[in] x 入力値。
 @return 倍精度複素数への変換（dcomplex）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 dcomplex result = libis_cget_z(x);
 @endcode
 @see libis_rget_d()
 @endif
 */
dcomplex libis_cget_z(cmulti *x)
{
  dcomplex z;
  Z_R(z)=libis_rget_d(C_R(x));
  Z_I(z)=libis_rget_d(C_I(x));
  return z;
}

/**
 @if en
 @brief Real double conversion `Re(x)`.
 @param[in] x Input value.
 @return Real double conversion (double).
 @details Use caller-owned initialized objects. Keep writable storage distinct. Native floating-point values use double.
 @code{.c}
 double result = libis_cget_d(x);
 @endcode
 @see cmulti.c
 @else
 @brief 倍精度実数への変換 `Re(x)`。
 @param[in] x 入力値。
 @return 倍精度実数への変換（double）。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 double result = libis_cget_d(x);
 @endcode
 @see cmulti.c
 @endif
 */
double libis_cget_d(cmulti *x)
{
  return libis_rget_d(C_R(x));
}

/**
 @if en
 @brief Integer conversion `Re(x)`.
 @param[in] x Input value.
 @return Round the real part of x in the current mode and clamp to the int range. NaN gives zero.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cget_i(x);
 @endcode
 @see cmulti.c
 @else
 @brief 整数への変換 `Re(x)`。
 @param[in] x 入力値。
 @return x の実部を現在の丸めモードで整数化し、int の範囲に制限した値。NaN なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cget_i(x);
 @endcode
 @see cmulti.c
 @endif
 */
int libis_cget_i(cmulti *x)
{
  return libis_rget_i(C_R(x));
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
 libis_cintfloor_c(y, x);
 @endcode
 @see libis_rintfloor_r()
 @else
 @brief 負の無限大方向への整数化。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cintfloor_c(y, x);
 @endcode
 @see libis_rintfloor_r()
 @endif
 */
void libis_cintfloor_c(cmulti *y, cmulti *x){ libis_rintfloor_r(C_R(y),C_R(x)); libis_rintfloor_r(C_I(y),C_I(x)); }
/**
 @if en
 @brief Round toward positive infinity.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cintceil_c(y, x);
 @endcode
 @see libis_rintceil_r()
 @else
 @brief 正の無限大方向への整数化。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cintceil_c(y, x);
 @endcode
 @see libis_rintceil_r()
 @endif
 */
void libis_cintceil_c (cmulti *y, cmulti *x){ libis_rintceil_r (C_R(y),C_R(x)); libis_rintceil_r (C_I(y),C_I(x)); }
/**
 @if en
 @brief Round to an integer.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cintround_c(y, x);
 @endcode
 @see libis_rintround_r()
 @else
 @brief 整数への丸め。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cintround_c(y, x);
 @endcode
 @see libis_rintround_r()
 @endif
 */
void libis_cintround_c(cmulti *y, cmulti *x){ libis_rintround_r(C_R(y),C_R(x)); libis_rintround_r(C_I(y),C_I(x)); }
/**
 @if en
 @brief Truncate toward zero.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cinttrunc_c(y, x);
 @endcode
 @see libis_rinttrunc_r()
 @else
 @brief ゼロ方向への整数化。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cinttrunc_c(y, x);
 @endcode
 @see libis_rinttrunc_r()
 @endif
 */
void libis_cinttrunc_c(cmulti *y, cmulti *x){ libis_rinttrunc_r(C_R(y),C_R(x)); libis_rinttrunc_r(C_I(y),C_I(x)); }
/**
 @if en
 @brief Truncate significant decimal digits of each component as in libis_rtrunc10_r().
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] digits Digit count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_ctrunc10_c(y, x, digits);
 @endcode
 @see libis_rtrunc10_r()
 @else
 @brief 各成分の十進有効桁を libis_rtrunc10_r() と同じ規則で切り捨てる。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] digits 桁数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_ctrunc10_c(y, x, digits);
 @endcode
 @see libis_rtrunc10_r()
 @endif
 */
void libis_ctrunc10_c(cmulti *y, cmulti *x, int digits){ libis_rtrunc10_r(C_R(y),C_R(x),digits); libis_rtrunc10_r(C_I(y),C_I(x),digits); }
/**
 @if en
 @brief Truncate significant binary digits of each component as in libis_rtrunc2_r().
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] digits Digit count.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_ctrunc2_c(y, x, digits);
 @endcode
 @see libis_rtrunc2_r()
 @else
 @brief 各成分の二進有効桁を libis_rtrunc2_r() と同じ規則で切り捨てる。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] digits 桁数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_ctrunc2_c(y, x, digits);
 @endcode
 @see libis_rtrunc2_r()
 @endif
 */
void libis_ctrunc2_c (cmulti *y, cmulti *x, int digits){ libis_rtrunc2_r (C_R(y),C_R(x),digits); libis_rtrunc2_r (C_I(y),C_I(x),digits); }

/**
 @if en
 @brief Negate `-x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cneg_c(y, x);
 @endcode
 @see libis_rneg_r()
 @else
 @brief 符号反転 `-x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cneg_c(y, x);
 @endcode
 @see libis_rneg_r()
 @endif
 */
void libis_cneg_c(cmulti *y, cmulti *x)
{
  libis_rneg_r(C_R(y),C_R(x));
  libis_rneg_r(C_I(y),C_I(x));
}

/**
 @if en
 @brief Negate `-x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cneg_r(y, x);
 @endcode
 @see libis_rneg_r(), libis_rset_d()
 @else
 @brief 符号反転 `-x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cneg_r(y, x);
 @endcode
 @see libis_rneg_r(), libis_rset_d()
 @endif
 */
void libis_cneg_r(cmulti *y, rmulti *x)
{
  libis_rneg_r(C_R(y),x);
  libis_rset_d(C_I(y),0);
}

/**
 @if en
 @brief Negate `-x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cneg_z(y, x);
 @endcode
 @see libis_rneg_d()
 @else
 @brief 符号反転 `-x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cneg_z(y, x);
 @endcode
 @see libis_rneg_d()
 @endif
 */
void libis_cneg_z(cmulti *y, dcomplex x)
{
  libis_rneg_d(C_R(y),Z_R(x));
  libis_rneg_d(C_I(y),Z_I(x));
}

/**
 @if en
 @brief Negate `-x`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cneg_d(y, x);
 @endcode
 @see libis_rneg_d()
 @else
 @brief 符号反転 `-x`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cneg_d(y, x);
 @endcode
 @see libis_rneg_d()
 @endif
 */
void libis_cneg_d(cmulti *y, double x)
{
  libis_rneg_d(C_R(y),x);
  libis_rneg_d(C_I(y),0);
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
 libis_cinv_c_ws(z, x, n_rws, rws, n_cws, cws);
 @endcode
 @see libis_rabs2_c_ws(), libis_cconj_c(), libis_cdiv_cr(), libis_cset_c()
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
 libis_cinv_c_ws(z, x, n_rws, rws, n_cws, cws);
 @endcode
 @see libis_rabs2_c_ws(), libis_cconj_c(), libis_cdiv_cr(), libis_cset_c()
 @endif
 */
void libis_cinv_c_ws(cmulti *z, cmulti *x, int n_rws, rmulti **rws, int n_cws, cmulti **cws)
{
  if(n_rws<2){ ERROR_EXIT("Error `n_rws=%d<2' in libis_cinv_c_ws().\n",n_rws); }
  if(n_cws<1){ ERROR_EXIT("Error `n_cws=%d<1' in libis_cinv_c_ws().\n",n_cws); }
  libis_rabs2_c_ws(rws[0],x,n_rws-1,rws+1); // rws[0]=|x|^2
  libis_cconj_c(cws[0],x);                  // z=conj(x)
  libis_cdiv_cr(cws[0],cws[0],rws[0]);     // z/=rws[0]
  libis_cset_c(z,cws[0]);                // z=cws[0]
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cinv_c(z, x);
 @endcode
 @see libis_rabs2_c(), libis_cconj_c(), libis_cdiv_cr(), libis_cset_c()
 @else
 @brief 逆数 `1/x`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cinv_c(z, x);
 @endcode
 @see libis_rabs2_c(), libis_cconj_c(), libis_cdiv_cr(), libis_cset_c()
 @endif
 */
void libis_cinv_c(cmulti *z, cmulti *x)
{
  rmulti *den=NULL;
  cmulti *a=NULL;
  RAc(den,z); CAc(a,z);
  libis_rabs2_c(den,x);     // den=|x|^2
  libis_cconj_c(a,x);       // z=conj(x)
  libis_cdiv_cr(a,a,den);  // z/=den
  libis_cset_c(z,a);     // z=a
  RF(den); CF(a);
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cinv_r(z, x);
 @endcode
 @see libis_rinv_r(), libis_rset_d()
 @else
 @brief 逆数 `1/x`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cinv_r(z, x);
 @endcode
 @see libis_rinv_r(), libis_rset_d()
 @endif
 */
void libis_cinv_r(cmulti *z, rmulti *x)
{
  libis_rinv_r(C_R(z),x);
  libis_rset_d(C_I(z),0);
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cinv_z(z, x);
 @endcode
 @see libis_cset_z(), libis_cinv_c()
 @else
 @brief 逆数 `1/x`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cinv_z(z, x);
 @endcode
 @see libis_cset_z(), libis_cinv_c()
 @endif
 */
void libis_cinv_z(cmulti *z, dcomplex x)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(DBL_MANT_DIG);
  libis_cset_z(a,x);
  libis_cinv_c(z,a);
  CF(a);
}

/**
 @if en
 @brief Reciprocal `1/x`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cinv_d(z, x);
 @endcode
 @see libis_rinv_d(), libis_rset_d()
 @else
 @brief 逆数 `1/x`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cinv_d(z, x);
 @endcode
 @see libis_rinv_d(), libis_rset_d()
 @endif
 */
void libis_cinv_d(cmulti *z, double x)
{
  libis_rinv_d(C_R(z),x);
  libis_rset_d(C_I(z),0);
}

/**
 @if en
 @brief Complex conjugate.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cconj_c(y, x);
 @endcode
 @see libis_rset_r(), libis_rneg_r()
 @else
 @brief 複素共役。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cconj_c(y, x);
 @endcode
 @see libis_rset_r(), libis_rneg_r()
 @endif
 */
void libis_cconj_c(cmulti *y, cmulti *x)
{
  libis_rset_r(C_R(y),C_R(x));
  libis_rneg_r(C_I(y),C_I(x));
}

/**
 @if en
 @brief Copy and conjugate with source precision.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value.
 @code{.c}
 libis_cconj_c_clone(y, x);
 @endcode
 @see libis_rclone_r(), libis_rneg_r()
 @else
 @brief 精度を複製した共役。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。
 @code{.c}
 libis_cconj_c_clone(y, x);
 @endcode
 @see libis_rclone_r(), libis_rneg_r()
 @endif
 */
void libis_cconj_c_clone(cmulti *y, cmulti *x)
{
  libis_rclone_r(C_R(y),C_R(x));
  libis_rclone_r(C_I(y),C_I(x));
  libis_rneg_r(C_I(y),C_I(y));
}

/**
 @if en
 @brief Absolute value `|x|`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_rabs_c(y, x);
 @endcode
 @see mpfr_hypot()
 @else
 @brief 絶対値 `|x|`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_rabs_c(y, x);
 @endcode
 @see mpfr_hypot()
 @endif
 */
void libis_rabs_c(rmulti *y, cmulti *x)
{
  mpfr_hypot(y,C_R(x),C_I(x),libis_get_round_mode());
}

/**
 @if en
 @brief Absolute value `|x|`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 1.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_rabs_c_ws(y, x, n_rws, rws);
 @endcode
 @see libis_rabs_c()
 @else
 @brief 絶対値 `|x|`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 1。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_rabs_c_ws(y, x, n_rws, rws);
 @endcode
 @see libis_rabs_c()
 @endif
 */
void libis_rabs_c_ws(rmulti *y, cmulti *x, int n_rws, rmulti **rws)
{
  if(n_rws<1 || !rws || !rws[0]) LIBIS_FAIL();
  libis_rabs_c(y,x);
}

/**
 @if en
 @brief Accumulate the magnitude `y + |x|`.
 @param[in,out] y Value to update.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_radd_abs_c(y, x);
 @endcode
 @see libis_rabs_c(), libis_radd_rr()
 @else
 @brief 絶対値の加算 `y + |x|`。
 @param[in,out] y 更新対象。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_radd_abs_c(y, x);
 @endcode
 @see libis_rabs_c(), libis_radd_rr()
 @endif
 */
void libis_radd_abs_c(rmulti *y, cmulti *x)
{
  rmulti *a=NULL;
  RAr(a,y);
  libis_rabs_c(a,x);  // a=abs(x)
  libis_radd_rr(y,y,a); // y=y+a
  RF(a);
}

/**
 @if en
 @brief Squared magnitude `|x|²`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_rabs2_c(y, x);
 @endcode
 @see libis_rmul_rr(), libis_radd_mul_rr()
 @else
 @brief 絶対値の二乗 `|x|²`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_rabs2_c(y, x);
 @endcode
 @see libis_rmul_rr(), libis_radd_mul_rr()
 @endif
 */
void libis_rabs2_c(rmulti *y, cmulti *x)
{
  libis_rmul_rr(y,C_R(x),C_R(x));     // y=x.r*x.r
  libis_radd_mul_rr(y,C_I(x),C_I(x)); // y+=x.i*x.i
}

/**
 @if en
 @brief Squared magnitude `|x|²`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] n_rws Number of real scratch values.
 @param[in,out] rws Initialized scratch space, n_rws >= 1.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_rabs2_c_ws(y, x, n_rws, rws);
 @endcode
 @see libis_rmul_rr(), libis_radd_mul_rr_ws()
 @else
 @brief 絶対値の二乗 `|x|²`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] n_rws 実数作業領域の要素数。
 @param[in,out] rws 初期化済み作業領域。n_rws >= 1。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_rabs2_c_ws(y, x, n_rws, rws);
 @endcode
 @see libis_rmul_rr(), libis_radd_mul_rr_ws()
 @endif
 */
void libis_rabs2_c_ws(rmulti *y, cmulti *x, int n_rws, rmulti **rws)
{
  libis_rmul_rr(y,C_R(x),C_R(x));                  // y=x.r*x.r
  libis_radd_mul_rr_ws(y,C_I(x),C_I(x),n_rws,rws); // y+=x.i*x.i
}

/**
 @if en
 @brief Accumulate the squared magnitude `y + |x|²`.
 @param[in,out] y Value to update.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_radd_abs2_c(y, x);
 @endcode
 @see libis_rabs2_c(), libis_radd_rr()
 @else
 @brief 絶対値の二乗の加算 `y + |x|²`。
 @param[in,out] y 更新対象。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_radd_abs2_c(y, x);
 @endcode
 @see libis_rabs2_c(), libis_radd_rr()
 @endif
 */
void libis_radd_abs2_c(rmulti *y, cmulti *x)
{
  rmulti *a=NULL;
  RAr(a,y);
  libis_rabs2_c(a,x);  // a=abs(x)^2
  libis_radd_rr(y,y,a); // y=y+a
  RF(a);
}

/**
 @if en
 @brief Componentwise absolute values.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cabsc_c(y, x);
 @endcode
 @see libis_rabs_r()
 @else
 @brief 実部と虚部それぞれの絶対値。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cabsc_c(y, x);
 @endcode
 @see libis_rabs_r()
 @endif
 */
void libis_cabsc_c(cmulti *y, cmulti *x)
{
  libis_rabs_r(C_R(y),C_R(x));
  libis_rabs_r(C_I(y),C_I(x));
}

/**
 @if en
 @brief Larger absolute component.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_rmax_absc_c(y, x);
 @endcode
 @see libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @else
 @brief 実部と虚部の絶対値の大きい方。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_rmax_absc_c(y, x);
 @endcode
 @see libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @endif
 */
void libis_rmax_absc_c(rmulti *y, cmulti *x)
{
  rmulti *a=NULL;
  RAc(a,x);
  libis_rabs_r(y,C_R(x));
  libis_rabs_r(a,C_I(x));
  if(libis_gt_rr(a,y)){ libis_rset_r(y,a); }
  RF(a);
}

/**
 @if en
 @brief Normalize the direction.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cnormalize_c(y, x);
 @endcode
 @see libis_rabs_c(), libis_cdiv_cr()
 @else
 @brief 方向の正規化。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cnormalize_c(y, x);
 @endcode
 @see libis_rabs_c(), libis_cdiv_cr()
 @endif
 */
void libis_cnormalize_c(cmulti *y, cmulti *x)
{
  rmulti *a=NULL;
  RAc(a,y);
  libis_rabs_c(a,x);     // a=abs(x)
  libis_cdiv_cr(y,x,a); // y=x/a
  RF(a);
}

/**
 @if en
 @brief Argument in radians.
 @param[out] theta Angle in radians.
 @param[in] z Operand z.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_rarg_c(theta, z);
 @endcode
 @see libis_ratan2_rr()
 @else
 @brief 偏角（ラジアン）。
 @param[out] theta 偏角（ラジアン）。
 @param[in] z 被演算数 z。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_rarg_c(theta, z);
 @endcode
 @see libis_ratan2_rr()
 @endif
 */
void libis_rarg_c(rmulti *theta, cmulti *z)
{
  libis_ratan2_rr(theta,C_I(z),C_R(z));
}

/**
 @if en
 @brief Evaluate the scalar function `sqrt(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_csqrt_r(y, x);
 @endcode
 @see libis_ris_zero(), libis_ris_positive(), libis_rsqrt_r(), libis_rset_zero(), libis_ris_negative()
 @else
 @brief スカラー関数の計算 `sqrt(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_csqrt_r(y, x);
 @endcode
 @see libis_ris_zero(), libis_ris_positive(), libis_rsqrt_r(), libis_rset_zero(), libis_ris_negative()
 @endif
 */
void libis_csqrt_r(cmulti *y, rmulti *x)
{
  if(libis_ris_zero(x) || libis_ris_positive(x)){
    libis_rsqrt_r(C_R(y),x);
    libis_rset_zero(C_I(y));
  }else if(libis_ris_negative(x)){
    libis_rneg_r(C_I(y),x);
    libis_rsqrt_r(C_I(y),C_I(y));
    libis_rset_zero(C_R(y));
  }else{ libis_cset_nan(y); }
}

/**
 @if en
 @brief Principal square root, preserving the sign of the imaginary part.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_csqrt_c(y, x);
 @endcode
 @see mpfr_hypot(), mpfr_sqrt()
 @else
 @brief 虚部の符号を保つ複素平方根の主値。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_csqrt_c(y, x);
 @endcode
 @see mpfr_hypot(), mpfr_sqrt()
 @endif
 */
void libis_csqrt_c(cmulti *y, cmulti *x)
{
  mpfr_rnd_t rnd=libis_get_round_mode();
  if(mpfr_inf_p(C_I(x))){
    mpfr_set_inf(C_R(y),1);
    mpfr_set(C_I(y),C_I(x),rnd);
    return;
  }
  if(mpfr_inf_p(C_R(x))){
    int negative=mpfr_signbit(C_R(x)),nan=mpfr_nan_p(C_I(x));
    if(negative) mpfr_set_inf(C_I(y),mpfr_signbit(C_I(x)) ? -1 : 1);
    else if(nan) mpfr_set_nan(C_I(y));
    else mpfr_set_zero(C_I(y),mpfr_signbit(C_I(x)) ? -1 : 1);
    if(!negative) mpfr_set_inf(C_R(y),1);
    else if(nan) mpfr_set_nan(C_R(y));
    else mpfr_set_zero(C_R(y),1);
    return;
  }
  if(libis_cis_nan(x)){ libis_cset_nan(y); return; }
  int negative=mpfr_signbit(C_R(x)),below=mpfr_signbit(C_I(x));
  rmulti *t=NULL,*u=NULL;
  RAc(t,y); RAc(u,y);
  mpfr_hypot(t,C_R(x),C_I(x),rnd);
  mpfr_abs(u,C_R(x),rnd);
  mpfr_add(t,t,u,rnd);
  mpfr_div_2ui(t,t,1,rnd);
  mpfr_sqrt(t,t,rnd);
  if(mpfr_zero_p(t)) mpfr_set_zero(u,1);
  else{
    mpfr_abs(u,C_I(x),rnd);
    mpfr_div(u,u,t,rnd);
    mpfr_div_2ui(u,u,1,rnd);
  }
  mpfr_set(C_R(y),negative ? u : t,rnd);
  mpfr_setsign(C_I(y),negative ? t : u,below,rnd);
  RF(t); RF(u);
}

/**
 @if en
 @brief Evaluate the scalar function `exp(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cexp_c(y, x);
 @endcode
 @see libis_rexp_r(), libis_rset_r(), libis_cset_polar()
 @else
 @brief スカラー関数の計算 `exp(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cexp_c(y, x);
 @endcode
 @see libis_rexp_r(), libis_rset_r(), libis_cset_polar()
 @endif
 */
void libis_cexp_c(cmulti *y, cmulti *x)
{
  rmulti *r=NULL,*theta=NULL;
  RAc(r,y); RAc(theta,y);
  libis_rexp_r(r,C_R(x));
  libis_rset_r(theta,C_I(x));
  // y=exp(x.r)*(cos(x.i)+i*sin(x.i))  
  libis_cset_polar(y,r,theta);
  RF(r); RF(theta);
}

/**
 @if en
 @brief Evaluate the scalar function `exp(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cexp_r(y, x);
 @endcode
 @see libis_rexp_r(), libis_rset_zero()
 @else
 @brief スカラー関数の計算 `exp(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cexp_r(y, x);
 @endcode
 @see libis_rexp_r(), libis_rset_zero()
 @endif
 */
void libis_cexp_r(cmulti *y, rmulti *x)
{
  libis_rexp_r(C_R(y),x);
  libis_rset_zero(C_I(y));
}

/**
 @if en
 @brief Evaluate the scalar function `log(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_clog_r(y, x);
 @endcode
 @see libis_cset_r(), libis_clog_c()
 @else
 @brief スカラー関数の計算 `log(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_clog_r(y, x);
 @endcode
 @see libis_cset_r(), libis_clog_c()
 @endif
 */
void libis_clog_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_rget_prec(x));
  libis_cset_r(a,x);
  libis_clog_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `log(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_clog_c(y, x);
 @endcode
 @see libis_cget_polar(), libis_rlog_r(), libis_rset_r()
 @else
 @brief スカラー関数の計算 `log(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_clog_c(y, x);
 @endcode
 @see libis_cget_polar(), libis_rlog_r(), libis_rset_r()
 @endif
 */
void libis_clog_c(cmulti *y, cmulti *x)
{
  rmulti *r=NULL,*theta=NULL;
  RAc(r,y); RAc(theta,y);
  // x=r*exp(i*theta)
  libis_cget_polar(r,theta,x);
  // y=log(r)+i*theta
  libis_rlog_r(C_R(y),r); libis_rset_r(C_I(y),theta);
  RF(r); RF(theta);
}

/**
 @if en
 @brief Evaluate the scalar function `log10(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_clog10_r(y, x);
 @endcode
 @see libis_cset_r(), libis_clog10_c()
 @else
 @brief スカラー関数の計算 `log10(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_clog10_r(y, x);
 @endcode
 @see libis_cset_r(), libis_clog10_c()
 @endif
 */
void libis_clog10_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_rget_prec(x));
  libis_cset_r(a,x);
  libis_clog10_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `log10(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_clog10_c(y, x);
 @endcode
 @see libis_cget_polar(), libis_rlog10_r(), libis_rlog_d(), libis_rdiv_rr()
 @else
 @brief スカラー関数の計算 `log10(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_clog10_c(y, x);
 @endcode
 @see libis_cget_polar(), libis_rlog10_r(), libis_rlog_d(), libis_rdiv_rr()
 @endif
 */
void libis_clog10_c(cmulti *y, cmulti *x)
{
  rmulti *r=NULL,*theta=NULL,*a=NULL;
  RAc(r,y); RAc(theta,y); RAc(a,y);
  libis_cget_polar(r,theta,x);   // x=r*exp(i*theta)
  libis_rlog10_r(C_R(y),r);      // y=(log(r)+i*theta)/log(10)
  libis_rlog_d(a,10);            // a=log(10)
  libis_rdiv_rr(C_I(y),theta,a); // y=(log(r)+i*theta)/log(10)
  RF(r); RF(theta); RF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `log2(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_clog2_r(y, x);
 @endcode
 @see libis_cset_r(), libis_clog2_c()
 @else
 @brief スカラー関数の計算 `log2(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_clog2_r(y, x);
 @endcode
 @see libis_cset_r(), libis_clog2_c()
 @endif
 */
void libis_clog2_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_rget_prec(x));
  libis_cset_r(a,x);
  libis_clog2_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `log2(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_clog2_c(y, x);
 @endcode
 @see libis_cget_polar(), libis_rlog2_r(), libis_rlog_d(), libis_rdiv_rr()
 @else
 @brief スカラー関数の計算 `log2(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_clog2_c(y, x);
 @endcode
 @see libis_cget_polar(), libis_rlog2_r(), libis_rlog_d(), libis_rdiv_rr()
 @endif
 */
void libis_clog2_c(cmulti *y, cmulti *x)
{
  rmulti *r=NULL,*theta=NULL,*a=NULL;
  RAc(r,y); RAc(theta,y); RAc(a,y);
  libis_cget_polar(r,theta,x);   // x=r*exp(i*theta)
  libis_rlog2_r(C_R(y),r);         // y=(log(r)+i*theta)/log(2)
  libis_rlog_d(a,2);             // a=log(2)
  libis_rdiv_rr(C_I(y),theta,a); // y=(log(r)+i*theta)/log(2)
  RF(r); RF(theta); RF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `sin(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_csin_c(y, x);
 @endcode
 @see libis_rsin_r(), libis_rcos_r(), libis_rsinh_r(), libis_rcosh_r(), libis_rmul_rr()
 @else
 @brief スカラー関数の計算 `sin(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_csin_c(y, x);
 @endcode
 @see libis_rsin_r(), libis_rcos_r(), libis_rsinh_r(), libis_rcosh_r(), libis_rmul_rr()
 @endif
 */
void libis_csin_c(cmulti *y, cmulti *x)
{
  rmulti *c=NULL,*ch=NULL,*s=NULL,*sh=NULL;
  RAc(c,y); RAc(ch,y); RAc(s,y); RAc(sh,y);
  // z.r=sin(x.r)*cosh(x.i)
  // z.i=cos(x.r)*sinh(x.i)
  libis_rsin_r(s,C_R(x));
  libis_rcos_r(c,C_R(x));
  libis_rsinh_r(sh,C_I(x));
  libis_rcosh_r(ch,C_I(x));
  libis_rmul_rr(C_R(y),s,ch);
  libis_rmul_rr(C_I(y),c,sh);
  RF(c); RF(ch); RF(s); RF(sh);
}

/**
 @if en
 @brief Evaluate the scalar function `cos(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_ccos_c(y, x);
 @endcode
 @see libis_rsin_r(), libis_rcos_r(), libis_rsinh_r(), libis_rcosh_r(), libis_rmul_rr()
 @else
 @brief スカラー関数の計算 `cos(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_ccos_c(y, x);
 @endcode
 @see libis_rsin_r(), libis_rcos_r(), libis_rsinh_r(), libis_rcosh_r(), libis_rmul_rr()
 @endif
 */
void libis_ccos_c(cmulti *y, cmulti *x)
{
  rmulti *c=NULL,*ch=NULL,*s=NULL,*sh=NULL;
  RAc(c,y); RAc(ch,y); RAc(s,y); RAc(sh,y);
  // z.r=cos(x.r)*cosh(x.i)
  // z.i=-sin(x.r)*sinh(x.i)
  libis_rsin_r(s,C_R(x));
  libis_rcos_r(c,C_R(x));
  libis_rsinh_r(sh,C_I(x));
  libis_rcosh_r(ch,C_I(x));
  libis_rmul_rr(C_R(y),c,ch);
  libis_rmul_rr(C_I(y),s,sh);
  libis_rneg_r(C_I(y),C_I(y));
  RF(c); RF(ch); RF(s); RF(sh);
}

/**
 @if en
 @brief Evaluate the scalar function `tan(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_ctan_c(y, x);
 @endcode
 @see libis_csin_c(), libis_ccos_c(), libis_cdiv_cc()
 @else
 @brief スカラー関数の計算 `tan(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_ctan_c(y, x);
 @endcode
 @see libis_csin_c(), libis_ccos_c(), libis_cdiv_cc()
 @endif
 */
void libis_ctan_c(cmulti *y, cmulti *x)
{
  cmulti *c=NULL,*s=NULL;
  CAc(c,y); CAc(s,y);
  libis_csin_c(s,x);
  libis_ccos_c(c,x);
  libis_cdiv_cc(y,s,c); // y=sin(x)/cos(x)
  CF(c); CF(s);
}

/**
 @if en
 @brief Evaluate the scalar function `asin(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_casin_r(y, x);
 @endcode
 @see libis_cset_r(), libis_casin_c()
 @else
 @brief スカラー関数の計算 `asin(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_casin_r(y, x);
 @endcode
 @see libis_cset_r(), libis_casin_c()
 @endif
 */
void libis_casin_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_rget_prec(x));
  libis_cset_r(a,x);
  libis_casin_c(y,a);
  CF(a);
}

/* For z=sin(u+iv), the real part of sqrt(1-z)*sqrt(1+z)
 * is cos(u)*cosh(v). Conjugating the first root gives imaginary part sinh(v). */
static void inverse_sine_cosine(cmulti *y,cmulti *x,int cosine)
{
  cmulti *a=NULL,*b=NULL,*q=NULL;
  CAc(a,y); CAc(b,y); CAc(q,y);
  libis_csub_dc(a,1,x);
  libis_cadd_cd(b,x,1);
  libis_csqrt_c(a,a);
  libis_csqrt_c(b,b);
  if(cosine){
    libis_ratan2_rr(C_R(y),C_R(a),C_R(b));
    libis_rmul_2exp(C_R(y),C_R(y),1);
  }else{
    libis_cmul_cc(q,a,b);
    libis_ratan2_rr(C_R(y),C_R(x),C_R(q));
  }
  libis_cdot_cc(q,a,b);
  libis_rasinh_r(C_I(y),C_I(q));
  if(cosine) libis_rneg_r(C_I(y),C_I(y));
  CF(a); CF(b); CF(q);
}

/**
 @if en
 @brief Principal complex arcsine.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_casin_c(y, x);
 @endcode
 @see libis_csqrt_c(), libis_ratan2_rr(), libis_rasinh_r()
 @else
 @brief 複素逆正弦の主値。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_casin_c(y, x);
 @endcode
 @see libis_csqrt_c(), libis_ratan2_rr(), libis_rasinh_r()
 @endif
 */
void libis_casin_c(cmulti *y, cmulti *x)
{
  if(libis_cis_real(x) && libis_le_rd(C_R(x),1) && libis_ge_rd(C_R(x),-1)){
    libis_rasin_r(C_R(y),C_R(x));
    mpfr_set_zero(C_I(y),mpfr_signbit(C_I(x)) ? -1 : 1);
    return;
  }
  inverse_sine_cosine(y,x,0);
}

/**
 @if en
 @brief Evaluate the scalar function `acos(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cacos_r(y, x);
 @endcode
 @see libis_cset_r(), libis_cacos_c()
 @else
 @brief スカラー関数の計算 `acos(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cacos_r(y, x);
 @endcode
 @see libis_cset_r(), libis_cacos_c()
 @endif
 */
void libis_cacos_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_rget_prec(x));
  libis_cset_r(a,x);
  libis_cacos_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Principal complex arccosine.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cacos_c(y, x);
 @endcode
 @see libis_csqrt_c(), libis_ratan2_rr(), libis_rasinh_r()
 @else
 @brief 複素逆余弦の主値。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cacos_c(y, x);
 @endcode
 @see libis_csqrt_c(), libis_ratan2_rr(), libis_rasinh_r()
 @endif
 */
void libis_cacos_c(cmulti *y, cmulti *x)
{
  if(libis_cis_real(x) && libis_le_rd(C_R(x),1) && libis_ge_rd(C_R(x),-1)){
    libis_racos_r(C_R(y),C_R(x));
    mpfr_set_zero(C_I(y),mpfr_signbit(C_I(x)) ? 1 : -1);
    return;
  }
  inverse_sine_cosine(y,x,1);
}

/**
 @if en
 @brief Store the arctangent of a finite real input with a positive zero imaginary part.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_catan_r(y, x);
 @endcode
 @see libis_cset_r(), libis_catan_c()
 @else
 @brief 有限実数の逆正接を実部に、正のゼロを虚部に格納する。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_catan_r(y, x);
 @endcode
 @see libis_cset_r(), libis_catan_c()
 @endif
 */
void libis_catan_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_rget_prec(x));
  libis_cset_r(a,x);
  libis_catan_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Principal complex arctangent. Finite real inputs retain the sign of imaginary zero.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_catan_c(y, x);
 @endcode
 @see libis_ratan_r(), libis_clog_c()
 @else
 @brief 複素逆正接の主値。有限の実数入力では虚部のゼロの符号を保つ。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_catan_c(y, x);
 @endcode
 @see libis_ratan_r(), libis_clog_c()
 @endif
 */
void libis_catan_c(cmulti *y, cmulti *x)
{
  if(libis_cis_real(x)){
    libis_ratan_r(C_R(y),C_R(x));
    libis_rset_r(C_I(y),C_I(x));
    return;
  }
  /* atan(z) = (log(1+i*z) - log(1-i*z))/(2*i). */
  cmulti *a=NULL,*b=NULL;
  CAc(a,y); CAc(b,y);
  libis_rsub_dr(C_R(a),1,C_I(x));
  libis_rset_r(C_I(a),C_R(x));
  libis_radd_rd(C_R(b),C_I(x),1);
  libis_rneg_r(C_I(b),C_R(x));
  libis_clog_c(a,a);
  libis_clog_c(b,b);
  libis_rsub_rr(C_R(y),C_I(a),C_I(b));
  libis_rsub_rr(C_I(y),C_R(b),C_R(a));
  libis_cdiv_2exp(y,y,1,1);
  CF(a); CF(b);
}

/**
 @if en
 @brief Evaluate the scalar function `sinh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_csinh_c(y, x);
 @endcode
 @see libis_rsinh_r(), libis_rcosh_r(), libis_rsin_r(), libis_rcos_r(), libis_rmul_rr()
 @else
 @brief スカラー関数の計算 `sinh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_csinh_c(y, x);
 @endcode
 @see libis_rsinh_r(), libis_rcosh_r(), libis_rsin_r(), libis_rcos_r(), libis_rmul_rr()
 @endif
 */
void libis_csinh_c(cmulti *y, cmulti *x)
{
  rmulti *c=NULL,*ch=NULL,*s=NULL,*sh=NULL;
  RAc(c,y); RAc(ch,y); RAc(s,y); RAc(sh,y);
  // z.r=sinh(x.r)*cos(x.i)
  // z.i=cosh(x.r)*sin(x.i)
  libis_rsinh_r(sh,C_R(x));
  libis_rcosh_r(ch,C_R(x));
  libis_rsin_r(s,C_I(x));
  libis_rcos_r(c,C_I(x));
  libis_rmul_rr(C_R(y),sh,c);
  libis_rmul_rr(C_I(y),ch,s);
  RF(c); RF(ch); RF(s); RF(sh);
}

/**
 @if en
 @brief Evaluate the scalar function `cosh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_ccosh_c(y, x);
 @endcode
 @see libis_rsinh_r(), libis_rcosh_r(), libis_rsin_r(), libis_rcos_r(), libis_rmul_rr()
 @else
 @brief スカラー関数の計算 `cosh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_ccosh_c(y, x);
 @endcode
 @see libis_rsinh_r(), libis_rcosh_r(), libis_rsin_r(), libis_rcos_r(), libis_rmul_rr()
 @endif
 */
void libis_ccosh_c(cmulti *y, cmulti *x)
{
  rmulti *c=NULL,*ch=NULL,*s=NULL,*sh=NULL;
  RAc(c,y); RAc(ch,y); RAc(s,y); RAc(sh,y);
  // z.r=cosh(x.r)*cos(x.i)
  // z.i=sinh(x.r)*sin(x.i)
  libis_rsinh_r(sh,C_R(x));
  libis_rcosh_r(ch,C_R(x));
  libis_rsin_r(s,C_I(x));
  libis_rcos_r(c,C_I(x));
  libis_rmul_rr(C_R(y),ch,c);
  libis_rmul_rr(C_I(y),sh,s);
  RF(c); RF(ch); RF(s); RF(sh);
}

/**
 @if en
 @brief Evaluate the scalar function `tanh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_ctanh_c(y, x);
 @endcode
 @see libis_csinh_c(), libis_ccosh_c(), libis_cdiv_cc()
 @else
 @brief スカラー関数の計算 `tanh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_ctanh_c(y, x);
 @endcode
 @see libis_csinh_c(), libis_ccosh_c(), libis_cdiv_cc()
 @endif
 */
void libis_ctanh_c(cmulti *y, cmulti *x)
{
  cmulti *ch=NULL,*sh=NULL;
  CAc(ch,y); CAc(sh,y);
  libis_csinh_c(sh,x);
  libis_ccosh_c(ch,x);
  libis_cdiv_cc(y,sh,ch); // y=sinh(x)/cosh(x)
  CF(ch); CF(sh);
}

/**
 @if en
 @brief Evaluate the scalar function `asinh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_casinh_r(y, x);
 @endcode
 @see libis_cset_r(), libis_casinh_c()
 @else
 @brief スカラー関数の計算 `asinh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_casinh_r(y, x);
 @endcode
 @see libis_cset_r(), libis_casinh_c()
 @endif
 */
void libis_casinh_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_rget_prec(x));
  libis_cset_r(a,x);
  libis_casinh_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Principal inverse hyperbolic sine.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_casinh_c(y, x);
 @endcode
 @see libis_casin_c()
 @else
 @brief 複素逆双曲線正弦の主値。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_casinh_c(y, x);
 @endcode
 @see libis_casin_c()
 @endif
 */
void libis_casinh_c(cmulti *y, cmulti *x)
{
  if(libis_cis_real(x)){
    libis_rasinh_r(C_R(y),C_R(x));
    libis_rset_r(C_I(y),C_I(x));
    return;
  }
  cmulti *a=NULL;
  CAc(a,y);
  libis_rneg_r(C_R(a),C_I(x));
  libis_rset_r(C_I(a),C_R(x));
  libis_casin_c(a,a);
  libis_rset_r(C_R(y),C_I(a));
  libis_rneg_r(C_I(y),C_R(a));
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `acosh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cacosh_r(y, x);
 @endcode
 @see libis_cset_r(), libis_cacosh_c()
 @else
 @brief スカラー関数の計算 `acosh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cacosh_r(y, x);
 @endcode
 @see libis_cset_r(), libis_cacosh_c()
 @endif
 */
void libis_cacosh_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_rget_prec(x));
  libis_cset_r(a,x);
  libis_cacosh_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Principal inverse hyperbolic cosine with nonnegative real part.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cacosh_c(y, x);
 @endcode
 @see libis_cacos_c(), libis_racosh_r()
 @else
 @brief 実部が非負の複素逆双曲線余弦の主値。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cacosh_c(y, x);
 @endcode
 @see libis_cacos_c(), libis_racosh_r()
 @endif
 */
void libis_cacosh_c(cmulti *y, cmulti *x)
{
  if(libis_cis_real(x) && libis_ge_rd(C_R(x),1)){
    libis_racosh_r(C_R(y),C_R(x));
    libis_rset_r(C_I(y),C_I(x));
    return;
  }
  int below=mpfr_signbit(C_I(x));
  cmulti *a=NULL;
  CAc(a,y);
  libis_cacos_c(a,x);
  libis_rabs_r(C_R(y),C_I(a));
  mpfr_setsign(C_I(y),C_R(a),below,libis_get_round_mode());
  CF(a);
}

/**
 @if en
 @brief Evaluate the scalar function `atanh(x)`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_catanh_r(y, x);
 @endcode
 @see libis_cset_r(), libis_catanh_c()
 @else
 @brief スカラー関数の計算 `atanh(x)`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_catanh_r(y, x);
 @endcode
 @see libis_cset_r(), libis_catanh_c()
 @endif
 */
void libis_catanh_r(cmulti *y, rmulti *x)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_rget_prec(x));
  libis_cset_r(a,x);
  libis_catanh_c(y,a);
  CF(a);
}

/**
 @if en
 @brief Principal inverse hyperbolic tangent.
 @param[out] y Result storage.
 @param[in] x Input value.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_catanh_c(y, x);
 @endcode
 @see libis_catan_c()
 @else
 @brief 複素逆双曲線正接の主値。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_catanh_c(y, x);
 @endcode
 @see libis_catan_c()
 @endif
 */
void libis_catanh_c(cmulti *y, cmulti *x)
{
  if(libis_cis_real(x) && libis_le_rd(C_R(x),1) && libis_ge_rd(C_R(x),-1)){
    libis_ratanh_r(C_R(y),C_R(x));
    libis_rset_r(C_I(y),C_I(x));
    return;
  }
  cmulti *a=NULL;
  CAc(a,y);
  libis_rneg_r(C_R(a),C_I(x));
  libis_rset_r(C_I(a),C_R(x));
  libis_catan_c(a,a);
  libis_rset_r(C_R(y),C_I(a));
  libis_rneg_r(C_I(y),C_R(a));
  CF(a);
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
 libis_cadd_cc(z, x, y);
 @endcode
 @see libis_radd_rr()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_cc(z, x, y);
 @endcode
 @see libis_radd_rr()
 @endif
 */
void libis_cadd_cc(cmulti *z, cmulti *x, cmulti *y)
{
  NULL_EXC3(x,y,z);
  libis_radd_rr(C_R(z),C_R(x),C_R(y)); // z.r=x.r+y.r
  libis_radd_rr(C_I(z),C_I(x),C_I(y)); // z.i=x.i+y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cadd_cz(z, x, y);
 @endcode
 @see libis_radd_rd()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_cz(z, x, y);
 @endcode
 @see libis_radd_rd()
 @endif
 */
void libis_cadd_cz(cmulti *z, cmulti *x, dcomplex y)
{
  NULL_EXC2(x,z);
  libis_radd_rd(C_R(z),C_R(x),Z_R(y)); // z.r=x.r+y.r
  libis_radd_rd(C_I(z),C_I(x),Z_I(y)); // z.i=x.i+y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cadd_zc(z, x, y);
 @endcode
 @see libis_radd_dr()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_zc(z, x, y);
 @endcode
 @see libis_radd_dr()
 @endif
 */
void libis_cadd_zc(cmulti *z, dcomplex x, cmulti *y)
{
  NULL_EXC2(y,z);
  libis_radd_dr(C_R(z),Z_R(x),C_R(y)); // z.r=x.r+y.r
  libis_radd_dr(C_I(z),Z_I(x),C_I(y)); // z.i=x.i+y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cadd_cr(z, x, y);
 @endcode
 @see libis_radd_rr(), libis_rset_r()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_cr(z, x, y);
 @endcode
 @see libis_radd_rr(), libis_rset_r()
 @endif
 */
void libis_cadd_cr(cmulti *z, cmulti *x, rmulti *y)
{
  NULL_EXC3(x,y,z);
  libis_radd_rr(C_R(z),C_R(x),y); // z.r=x.r+y
  libis_rset_r(C_I(z),C_I(x)  ); // z.i=x.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cadd_rc(z, x, y);
 @endcode
 @see libis_radd_rr(), libis_rset_r()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_rc(z, x, y);
 @endcode
 @see libis_radd_rr(), libis_rset_r()
 @endif
 */
void libis_cadd_rc(cmulti *z, rmulti *x, cmulti *y)
{
  NULL_EXC3(x,y,z);
  libis_radd_rr(C_R(z),x,C_R(y)); // z.r=x+y.r
  libis_rset_r(C_I(z),  C_I(y)); // z.i=  y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cadd_rz(z, x, y);
 @endcode
 @see libis_radd_rd(), libis_rset_d()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_rz(z, x, y);
 @endcode
 @see libis_radd_rd(), libis_rset_d()
 @endif
 */
void libis_cadd_rz(cmulti *z, rmulti *x, dcomplex y)
{
  NULL_EXC2(x,z);
  libis_radd_rd(C_R(z),x,Z_R(y)); // z.r=x+y.r
  libis_rset_d(C_I(z),  Z_I(y)); // z.i=  y.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cadd_zr(z, x, y);
 @endcode
 @see libis_radd_dr(), libis_rset_d()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_zr(z, x, y);
 @endcode
 @see libis_radd_dr(), libis_rset_d()
 @endif
 */
void libis_cadd_zr(cmulti *z, dcomplex x, rmulti *y)
{
  NULL_EXC2(y,z);
  libis_radd_dr(C_R(z),Z_R(x),y); // z.r=x.r+y
  libis_rset_d(C_I(z),Z_I(x)  ); // z.i=x.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cadd_cd(z, x, y);
 @endcode
 @see libis_radd_rd(), libis_rset_r()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_cd(z, x, y);
 @endcode
 @see libis_radd_rd(), libis_rset_r()
 @endif
 */
void libis_cadd_cd(cmulti *z, cmulti *x, double y)
{
  NULL_EXC2(x,z);
  libis_radd_rd(C_R(z),C_R(x),y); // z.r=x.r+y
  libis_rset_r(C_I(z),C_I(x)  ); // z.i=x.i
}

/**
 @if en
 @brief Sum `x + y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cadd_dc(z, x, y);
 @endcode
 @see libis_radd_dr(), libis_rset_r()
 @else
 @brief 和 `x + y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_dc(z, x, y);
 @endcode
 @see libis_radd_dr(), libis_rset_r()
 @endif
 */
void libis_cadd_dc(cmulti *z, double x, cmulti *y)
{
  NULL_EXC2(y,z);
  libis_radd_dr(C_R(z),x,C_R(y)); // z.r=x+y.r
  libis_rset_r(C_I(z),  C_I(y)); // z.i=  y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_csub_cc(z, x, y);
 @endcode
 @see libis_rsub_rr()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_cc(z, x, y);
 @endcode
 @see libis_rsub_rr()
 @endif
 */
void libis_csub_cc(cmulti *z, cmulti *x, cmulti *y)
{
  NULL_EXC3(x,y,z);
  libis_rsub_rr(C_R(z),C_R(x),C_R(y)); // z.r=x.r-y.r
  libis_rsub_rr(C_I(z),C_I(x),C_I(y)); // z.i=x.i-y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_csub_zc(z, x, y);
 @endcode
 @see libis_rsub_dr()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_zc(z, x, y);
 @endcode
 @see libis_rsub_dr()
 @endif
 */
void libis_csub_zc(cmulti *z, dcomplex x, cmulti *y)
{
  NULL_EXC2(y,z);
  libis_rsub_dr(C_R(z),Z_R(x),C_R(y)); // z.r=x.r-y.r
  libis_rsub_dr(C_I(z),Z_I(x),C_I(y)); // z.i=x.i-y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_csub_cz(z, x, y);
 @endcode
 @see libis_rsub_rd()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_cz(z, x, y);
 @endcode
 @see libis_rsub_rd()
 @endif
 */
void libis_csub_cz(cmulti *z, cmulti *x, dcomplex y)
{
  NULL_EXC2(x,z);
  libis_rsub_rd(C_R(z),C_R(x),Z_R(y)); // z.r=x.r-y.r
  libis_rsub_rd(C_I(z),C_I(x),Z_I(y)); // z.i=x.i-y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_csub_rc(z, x, y);
 @endcode
 @see libis_rsub_rr(), libis_rneg_r()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_rc(z, x, y);
 @endcode
 @see libis_rsub_rr(), libis_rneg_r()
 @endif
 */
void libis_csub_rc(cmulti *z, rmulti *x, cmulti *y)
{
  NULL_EXC3(x,y,z);
  libis_rsub_rr(C_R(z),x,C_R(y)); // z.r=x-y.r
  libis_rneg_r(C_I(z),  C_I(y)); // z.i= -y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_csub_cr(z, x, y);
 @endcode
 @see libis_rsub_rr(), libis_rset_r()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_cr(z, x, y);
 @endcode
 @see libis_rsub_rr(), libis_rset_r()
 @endif
 */
void libis_csub_cr(cmulti *z, cmulti *x, rmulti *y)
{
  NULL_EXC3(x,y,z);
  libis_rsub_rr(C_R(z),C_R(x),y); // z.r=x.r-y
  libis_rset_r(C_I(z),C_I(x)  ); // z.i=x.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_csub_dc(z, x, y);
 @endcode
 @see libis_rsub_dr(), libis_rneg_r()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_dc(z, x, y);
 @endcode
 @see libis_rsub_dr(), libis_rneg_r()
 @endif
 */
void libis_csub_dc(cmulti *z, double x, cmulti *y)
{
  NULL_EXC2(y,z);
  libis_rsub_dr(C_R(z),x,C_R(y)); // z.r=x-y.r
  libis_rneg_r(C_I(z),  C_I(y)); // z.i= -y.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_csub_cd(z, x, y);
 @endcode
 @see libis_rsub_rd(), libis_rset_r()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_cd(z, x, y);
 @endcode
 @see libis_rsub_rd(), libis_rset_r()
 @endif
 */
void libis_csub_cd(cmulti *z, cmulti *x, double y)
{
  NULL_EXC2(x,z);
  libis_rsub_rd(C_R(z),C_R(x),y); // z.r=x.r-y
  libis_rset_r(C_I(z),C_I(x)  ); // z.i=x.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_csub_zr(z, x, y);
 @endcode
 @see libis_rsub_dr(), libis_rset_d()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_zr(z, x, y);
 @endcode
 @see libis_rsub_dr(), libis_rset_d()
 @endif
 */
void libis_csub_zr(cmulti *z, dcomplex x, rmulti *y)
{
  NULL_EXC2(y,z);
  libis_rsub_dr(C_R(z),Z_R(x),y); // z.r=x.r-y
  libis_rset_d(C_I(z),Z_I(x)  ); // z.i=x.i
}

/**
 @if en
 @brief Difference `x - y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_csub_rz(z, x, y);
 @endcode
 @see libis_rsub_rd(), libis_rneg_d()
 @else
 @brief 差 `x - y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_rz(z, x, y);
 @endcode
 @see libis_rsub_rd(), libis_rneg_d()
 @endif
 */
void libis_csub_rz(cmulti *z, rmulti *x, dcomplex y)
{
  NULL_EXC2(x,z);
  libis_rsub_rd(C_R(z),x,Z_R(y)); // z.r=x.r-y.r
  libis_rneg_d(C_I(z),  Z_I(y)); // z.i=   -y.i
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
 libis_cmul_cc_ws(z, x, y, n_rws, rws, n_cws, cws);
 @endcode
 @see libis_rmul_rr(), libis_rsub_mul_rr_ws(), libis_radd_mul_rr_ws(), libis_cset_c()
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
 libis_cmul_cc_ws(z, x, y, n_rws, rws, n_cws, cws);
 @endcode
 @see libis_rmul_rr(), libis_rsub_mul_rr_ws(), libis_radd_mul_rr_ws(), libis_cset_c()
 @endif
 */
void libis_cmul_cc_ws(cmulti *z, cmulti *x, cmulti *y, int n_rws, rmulti **rws, int n_cws, cmulti **cws)
{
  NULL_EXC3(x,y,z);
  if(n_rws<1){ ERROR_EXIT("Error `n_rws=%d<1' in libis_cmul_cc_ws().\n",n_rws); }
  if(n_cws<1){ ERROR_EXIT("Error `n_cws=%d<1' in libis_cmul_cc_ws().\n",n_cws); }
  libis_rmul_rr     (C_R(cws[0]),C_R(x),C_R(y));           // z.r =x.r*y.r
  libis_rsub_mul_rr_ws(C_R(cws[0]),C_I(x),C_I(y),n_rws,rws); // z.r-=x.i*y.i
  libis_rmul_rr     (C_I(cws[0]),C_I(x),C_R(y));           // z.i =x.i*y.r
  libis_radd_mul_rr_ws(C_I(cws[0]),C_R(x),C_I(y),n_rws,rws); // z.i+=x.r*y.i
  libis_cset_c(z,cws[0]);                                // z=cws[0]
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cmul_cc(z, x, y);
 @endcode
 @see libis_rmul_rr(), libis_rsub_mul_rr(), libis_radd_mul_rr(), libis_cset_c()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cmul_cc(z, x, y);
 @endcode
 @see libis_rmul_rr(), libis_rsub_mul_rr(), libis_radd_mul_rr(), libis_cset_c()
 @endif
 */
void libis_cmul_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  libis_rmul_rr  (C_R(a),C_R(x),C_R(y)); // z.r =x.r*y.r
  libis_rsub_mul_rr(C_R(a),C_I(x),C_I(y)); // z.r-=x.i*y.i
  libis_rmul_rr  (C_I(a),C_I(x),C_R(y)); // z.i =x.i*y.r
  libis_radd_mul_rr(C_I(a),C_R(x),C_I(y)); // z.i+=x.r*y.i
  libis_cset_c(z,a);                     // z=a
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
 libis_cmul_cz(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cmul_cc()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cmul_cz(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cmul_cc()
 @endif
 */
void libis_cmul_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  a=libis_callocate_prec(DBL_MANT_DIG);
  libis_cset_z(a,y);   // a=y
  libis_cmul_cc(z,x,a); // z=x*y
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
 libis_cmul_zc(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cmul_cc()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cmul_zc(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cmul_cc()
 @endif
 */
void libis_cmul_zc(cmulti *z, dcomplex x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC2(y,z);
  a=libis_callocate_prec(DBL_MANT_DIG);
  libis_cset_z(a,x);   // a=x
  libis_cmul_cc(z,a,y); // z=x*y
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
 libis_cmul_cr(z, x, y);
 @endcode
 @see libis_rmul_rr()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cmul_cr(z, x, y);
 @endcode
 @see libis_rmul_rr()
 @endif
 */
void libis_cmul_cr(cmulti *z, cmulti *x, rmulti *y)
{
  NULL_EXC3(x,y,z);
  libis_rmul_rr(C_R(z),C_R(x),y); // z.r=x.r*y
  libis_rmul_rr(C_I(z),C_I(x),y); // z.i=x.i*y
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cmul_rc(z, x, y);
 @endcode
 @see libis_rmul_rr()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cmul_rc(z, x, y);
 @endcode
 @see libis_rmul_rr()
 @endif
 */
void libis_cmul_rc(cmulti *z, rmulti *x, cmulti *y)
{
  NULL_EXC3(x,y,z);
  libis_rmul_rr(C_R(z),x,C_R(y)); // z.r=x*y.r
  libis_rmul_rr(C_I(z),x,C_I(y)); // z.i=x*y.i
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cmul_cd(z, x, y);
 @endcode
 @see libis_rmul_rd()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cmul_cd(z, x, y);
 @endcode
 @see libis_rmul_rd()
 @endif
 */
void libis_cmul_cd(cmulti *z, cmulti *x, double y)
{
  NULL_EXC2(x,z);
  libis_rmul_rd(C_R(z),C_R(x),y); // z.r=x.r*y
  libis_rmul_rd(C_I(z),C_I(x),y); // z.i=x.i*y
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cmul_dc(z, x, y);
 @endcode
 @see libis_rmul_dr()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cmul_dc(z, x, y);
 @endcode
 @see libis_rmul_dr()
 @endif
 */
void libis_cmul_dc(cmulti *z, double x, cmulti *y)
{
  NULL_EXC2(y,z);
  libis_rmul_dr(C_R(z),x,C_R(y)); // z.r=x*y.r
  libis_rmul_dr(C_I(z),x,C_I(y)); // z.i=x*y.i
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cmul_rz(z, x, y);
 @endcode
 @see libis_rmul_rd()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cmul_rz(z, x, y);
 @endcode
 @see libis_rmul_rd()
 @endif
 */
void libis_cmul_rz(cmulti *z, rmulti *x, dcomplex y)
{
  NULL_EXC2(x,z);
  libis_rmul_rd(C_R(z),x,Z_R(y)); // z.r=x*y.r
  libis_rmul_rd(C_I(z),x,Z_I(y)); // z.i=x*y.i
}

/**
 @if en
 @brief Product `x * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cmul_zr(z, x, y);
 @endcode
 @see libis_rmul_dr()
 @else
 @brief 積 `x * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cmul_zr(z, x, y);
 @endcode
 @see libis_rmul_dr()
 @endif
 */
void libis_cmul_zr(cmulti *z, dcomplex x, rmulti *y)
{
  NULL_EXC2(y,z);
  libis_rmul_dr(C_R(z),Z_R(x),y); // z.r=x.r*y
  libis_rmul_dr(C_I(z),Z_I(x),y); // z.i=x.i*y
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cdot_cc(z, x, y);
 @endcode
 @see libis_rmul_rr(), libis_radd_mul_rr(), libis_rsub_mul_rr(), libis_cset_c()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdot_cc(z, x, y);
 @endcode
 @see libis_rmul_rr(), libis_radd_mul_rr(), libis_rsub_mul_rr(), libis_cset_c()
 @endif
 */
void libis_cdot_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  libis_rmul_rr  (C_R(a),C_R(x),C_R(y)); // z.r =x.r*y.r
  libis_radd_mul_rr(C_R(a),C_I(x),C_I(y)); // z.r+=x.i*y.i
  libis_rmul_rr  (C_I(a),C_R(x),C_I(y)); // z.i =x.r*y.i
  libis_rsub_mul_rr(C_I(a),C_I(x),C_R(y)); // z.i-=x.i*y.r
  libis_cset_c(z,a);                     // z=a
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
 libis_cdot_cz(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cdot_cc()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdot_cz(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cdot_cc()
 @endif
 */
void libis_cdot_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  a=libis_callocate_prec(DBL_MANT_DIG);
  libis_cset_z(a,y); // a=y
  libis_cdot_cc(z,x,a); // z=conj(x)*y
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
 libis_cdot_zc(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cdot_cc()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdot_zc(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cdot_cc()
 @endif
 */
void libis_cdot_zc(cmulti *z, dcomplex x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC2(y,z);
  a=libis_callocate_prec(DBL_MANT_DIG);
  libis_cset_z(a,x); // a=x
  libis_cdot_cc(z,a,y); // z=conj(x)*y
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
 libis_cdot_cr(z, x, y);
 @endcode
 @see libis_rmul_rr(), libis_rneg_r()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdot_cr(z, x, y);
 @endcode
 @see libis_rmul_rr(), libis_rneg_r()
 @endif
 */
void libis_cdot_cr(cmulti *z, cmulti *x, rmulti *y)
{
  NULL_EXC3(x,y,z);
  libis_rmul_rr(C_R(z),C_R(x),y);                        // z.r= x.r*y
  libis_rmul_rr(C_I(z),C_I(x),y); libis_rneg_r(C_I(z),C_I(z)); // z.i=-x.i*y
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cdot_rc(z, x, y);
 @endcode
 @see libis_rmul_rr()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdot_rc(z, x, y);
 @endcode
 @see libis_rmul_rr()
 @endif
 */
void libis_cdot_rc(cmulti *z, rmulti *x, cmulti *y)
{
  NULL_EXC3(x,y,z);
  libis_rmul_rr(C_R(z),x,C_R(y)); // z.r=x*y.r
  libis_rmul_rr(C_I(z),x,C_I(y)); // z.i=x*y.i
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cdot_cd(z, x, y);
 @endcode
 @see libis_rmul_rd(), libis_rneg_r()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdot_cd(z, x, y);
 @endcode
 @see libis_rmul_rd(), libis_rneg_r()
 @endif
 */
void libis_cdot_cd(cmulti *z, cmulti *x, double y)
{
  NULL_EXC2(x,z);
  libis_rmul_rd(C_R(z),C_R(x),y);                        // z.r= x.r*y
  libis_rmul_rd(C_I(z),C_I(x),y); libis_rneg_r(C_I(z),C_I(z)); // z.i=-x.i*y
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cdot_dc(z, x, y);
 @endcode
 @see libis_rmul_dr()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdot_dc(z, x, y);
 @endcode
 @see libis_rmul_dr()
 @endif
 */
void libis_cdot_dc(cmulti *z, double x, cmulti *y)
{
  NULL_EXC2(y,z);
  libis_rmul_dr(C_R(z),x,C_R(y)); // z.r=x*y.r
  libis_rmul_dr(C_I(z),x,C_I(y)); // z.i=x*y.i
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cdot_rz(z, x, y);
 @endcode
 @see libis_rmul_rd()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdot_rz(z, x, y);
 @endcode
 @see libis_rmul_rd()
 @endif
 */
void libis_cdot_rz(cmulti *z, rmulti *x, dcomplex y)
{
  NULL_EXC2(x,z);
  libis_rmul_rd(C_R(z),x,Z_R(y)); // z.r=x*y.r
  libis_rmul_rd(C_I(z),x,Z_I(y)); // z.i=x*y.i
}

/**
 @if en
 @brief Conjugate product `conj(x) * y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cdot_zr(z, x, y);
 @endcode
 @see libis_rmul_dr()
 @else
 @brief 第1因子を共役にした積 `conj(x) * y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdot_zr(z, x, y);
 @endcode
 @see libis_rmul_dr()
 @endif
 */
void libis_cdot_zr(cmulti *z, dcomplex x, rmulti *y)
{
  NULL_EXC2(y,z);
  libis_rmul_dr(C_R(z), Z_R(x),y); // z.r= x.r*y
  libis_rmul_dr(C_I(z),-Z_I(x),y); // z.i=-x.i*y
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cdiv_cc(z, x, y);
 @endcode
 @see libis_rabs2_c(), libis_cdot_cc(), libis_cdiv_cr(), libis_cset_c()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdiv_cc(z, x, y);
 @endcode
 @see libis_rabs2_c(), libis_cdot_cc(), libis_cdiv_cr(), libis_cset_c()
 @endif
 */
void libis_cdiv_cc(cmulti *z, cmulti *x, cmulti *y)
{
  rmulti *den=NULL;
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  RAc(den,z); CAc(a,z);
  libis_rabs2_c(den,y);    // den=|y|^2
  libis_cdot_cc(a,y,x);   // z=conj(y)*x
  libis_cdiv_cr(a,a,den); // z/=den
  libis_cset_c(z,a);    // z=a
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
 libis_cdiv_zc(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cdiv_cc()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdiv_zc(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cdiv_cc()
 @endif
 */
void libis_cdiv_zc(cmulti *z, dcomplex x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC2(y,z);
  a=libis_callocate_prec(DBL_MANT_DIG);
  libis_cset_z(a,x);   // a=x
  libis_cdiv_cc(z,a,y); // z=x/y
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
 libis_cdiv_cz(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cdiv_cc()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdiv_cz(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cdiv_cc()
 @endif
 */
void libis_cdiv_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  a=libis_callocate_prec(DBL_MANT_DIG);
  libis_cset_z(a,y);   // a=y
  libis_cdiv_cc(z,x,a); // z=x/y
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
 libis_cdiv_rc(z, x, y);
 @endcode
 @see libis_rabs2_c(), libis_cconj_c(), libis_cmul_cr(), libis_cdiv_cr(), libis_cset_c()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdiv_rc(z, x, y);
 @endcode
 @see libis_rabs2_c(), libis_cconj_c(), libis_cmul_cr(), libis_cdiv_cr(), libis_cset_c()
 @endif
 */
void libis_cdiv_rc(cmulti *z, rmulti *x, cmulti *y)
{
  rmulti *den=NULL;
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  RAc(den,z); CAc(a,z);
  libis_rabs2_c(den,y);      // den=|y|^2
  libis_cconj_c(a,y);        // z=conj(y)
  libis_cmul_cr(a,a,x);     // z*=x
  libis_cdiv_cr(a,a,den);   // z/=den
  libis_cset_c(z,a);      // z=a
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
 libis_cdiv_cr(z, x, y);
 @endcode
 @see libis_rdiv_rr()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdiv_cr(z, x, y);
 @endcode
 @see libis_rdiv_rr()
 @endif
 */
void libis_cdiv_cr(cmulti *z, cmulti *x, rmulti *y)
{
  NULL_EXC3(x,y,z);
  libis_rdiv_rr(C_R(z),C_R(x),y); // z.r=x.r/y
  libis_rdiv_rr(C_I(z),C_I(x),y); // z.i=x.i/y
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cdiv_dc(z, x, y);
 @endcode
 @see libis_rset_d(), libis_cdiv_rc()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdiv_dc(z, x, y);
 @endcode
 @see libis_rset_d(), libis_cdiv_rc()
 @endif
 */
void libis_cdiv_dc(cmulti *z, double x, cmulti *y)
{
  rmulti *a=NULL;
  NULL_EXC2(y,z);
  a=libis_rallocate_prec(DBL_MANT_DIG);
  libis_rset_d(a,x);   // a=x
  libis_cdiv_rc(z,a,y); // z=x/y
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
 libis_cdiv_cd(z, x, y);
 @endcode
 @see libis_rdiv_rd()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdiv_cd(z, x, y);
 @endcode
 @see libis_rdiv_rd()
 @endif
 */
void libis_cdiv_cd(cmulti *z, cmulti *x, double y)
{
  NULL_EXC2(x,z);
  libis_rdiv_rd(C_R(z),C_R(x),y); // z.r=x.r/y
  libis_rdiv_rd(C_I(z),C_I(x),y); // z.i=x.i/y
}


/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cdiv_zr(z, x, y);
 @endcode
 @see libis_rdiv_dr()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdiv_zr(z, x, y);
 @endcode
 @see libis_rdiv_dr()
 @endif
 */
void libis_cdiv_zr(cmulti *z, dcomplex x, rmulti *y)
{
  NULL_EXC2(z,y);
  libis_rdiv_dr(C_R(z),Z_R(x),y); // z.r=x.r/y
  libis_rdiv_dr(C_I(z),Z_I(x),y); // z.i=x.i/y
}

/**
 @if en
 @brief Quotient `x / y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_cdiv_rz(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cdiv_rc()
 @else
 @brief 商 `x / y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cdiv_rz(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cdiv_rc()
 @endif
 */
void libis_cdiv_rz(cmulti *z, rmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  a=libis_callocate_prec(DBL_MANT_DIG);
  libis_cset_z(a,y);   // a=y
  libis_cdiv_rc(z,x,a); // z=x/y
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
 libis_rabs_sub_cc(z, x, y);
 @endcode
 @see libis_csub_cc(), libis_rabs_c()
 @else
 @brief 差の絶対値 `|x-y|`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rabs_sub_cc(z, x, y);
 @endcode
 @see libis_csub_cc(), libis_rabs_c()
 @endif
 */
void libis_rabs_sub_cc(rmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a;
  NULL_EXC3(x,y,z);
  CAr(a,z);
  libis_csub_cc(a,x,y); // a=x-y
  libis_rabs_c(z,a);    // z=abs(x-y)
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
 libis_rabs_sub_cr(z, x, y);
 @endcode
 @see libis_csub_cr(), libis_rabs_c()
 @else
 @brief 差の絶対値 `|x-y|`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_rabs_sub_cr(z, x, y);
 @endcode
 @see libis_csub_cr(), libis_rabs_c()
 @endif
 */
void libis_rabs_sub_cr(rmulti *z, cmulti *x, rmulti *y)
{
  cmulti *a;
  NULL_EXC3(x,y,z);
  CAr(a,z);
  libis_csub_cr(a,x,y); // a=x-y
  libis_rabs_c(z,a);     // z=abs(x-y)
  CF(a);
}


/**
 @if en
 @brief Power `x^y`. Integer exponents in int range use libis_cpow_ci(). A zero exponent gives one.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cpow_cc(z, x, y);
 @endcode
 @see libis_clog_c(), libis_cmul_cc(), libis_cexp_c()
 @else
 @brief べき乗 `x^y`。int 範囲の整数指数は libis_cpow_ci() で計算。指数零では 1。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cpow_cc(z, x, y);
 @endcode
 @see libis_clog_c(), libis_cmul_cc(), libis_cexp_c()
 @endif
 */
void libis_cpow_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  if(libis_cis_real(y)){
    if(mpfr_integer_p(C_R(y)) && mpfr_fits_sint_p(C_R(y),MPFR_RNDZ)){
      libis_cpow_ci(z,x,(int)mpfr_get_si(C_R(y),MPFR_RNDZ));
      return;
    }
    if(libis_cis_zero(x) && libis_ris_positive(C_R(y))){
      libis_cset_zero(z);
      return;
    }
  }
  CAc(a,z);
  libis_clog_c(a,x);    // a=log(x)
  libis_cmul_cc(a,y,a); // a=y*log(x)
  libis_cexp_c(z,a);    // z=exp(y*log(x))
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
 libis_cpow_cz(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cpow_cz(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cpow_cc()
 @endif
 */
void libis_cpow_cz(cmulti *z, cmulti  *x, dcomplex y){ cmulti         *b=NULL;           b=libis_callocate_prec(DBL_MANT_DIG);              libis_cset_z(b,y); libis_cpow_cc(z,x,b);        CF(b); }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cpow_zc(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cpow_zc(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cpow_cc()
 @endif
 */
void libis_cpow_zc(cmulti *z, dcomplex x, cmulti  *y){ cmulti *a=NULL;         a=libis_callocate_prec(DBL_MANT_DIG);           libis_cset_z(a,x);              libis_cpow_cc(z,a,y); CF(a);        }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cpow_cr(z, x, y);
 @endcode
 @see libis_cset_r(), libis_cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cpow_cr(z, x, y);
 @endcode
 @see libis_cset_r(), libis_cpow_cc()
 @endif
 */
void libis_cpow_cr(cmulti *z, cmulti  *x, rmulti  *y){ cmulti         *b=NULL;           b=libis_callocate_prec(libis_rget_prec(y));              libis_cset_r(b,y); libis_cpow_cc(z,x,b);        CF(b); }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cpow_rc(z, x, y);
 @endcode
 @see libis_cset_r(), libis_cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cpow_rc(z, x, y);
 @endcode
 @see libis_cset_r(), libis_cpow_cc()
 @endif
 */
void libis_cpow_rc(cmulti *z, rmulti  *x, cmulti  *y){ cmulti *a=NULL;         a=libis_callocate_prec(libis_rget_prec(x));           libis_cset_r(a,x);              libis_cpow_cc(z,a,y); CF(a);        }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cpow_rr(z, x, y);
 @endcode
 @see libis_cset_r(), libis_cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cpow_rr(z, x, y);
 @endcode
 @see libis_cset_r(), libis_cpow_cc()
 @endif
 */
void libis_cpow_rr(cmulti *z, rmulti  *x, rmulti  *y){ cmulti *a=NULL,*b=NULL; a=libis_callocate_prec(libis_rget_prec(x)); b=libis_callocate_prec(libis_rget_prec(y)); libis_cset_r(a,x); libis_cset_r(b,y); libis_cpow_cc(z,a,b); CF(a); CF(b); }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cpow_cd(z, x, y);
 @endcode
 @see libis_cset_d(), libis_cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cpow_cd(z, x, y);
 @endcode
 @see libis_cset_d(), libis_cpow_cc()
 @endif
 */
void libis_cpow_cd(cmulti *z, cmulti  *x, double   y){ cmulti         *b=NULL;           b=libis_callocate_prec(DBL_MANT_DIG);              libis_cset_d(b,y); libis_cpow_cc(z,x,b);        CF(b); }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cpow_dc(z, x, y);
 @endcode
 @see libis_cset_d(), libis_cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cpow_dc(z, x, y);
 @endcode
 @see libis_cset_d(), libis_cpow_cc()
 @endif
 */
void libis_cpow_dc(cmulti *z, double   x, cmulti  *y){ cmulti *a=NULL;         a=libis_callocate_prec(DBL_MANT_DIG);           libis_cset_d(a,x);              libis_cpow_cc(z,a,y); CF(a);        }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cpow_rz(z, x, y);
 @endcode
 @see libis_cset_r(), libis_cset_z(), libis_cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cpow_rz(z, x, y);
 @endcode
 @see libis_cset_r(), libis_cset_z(), libis_cpow_cc()
 @endif
 */
void libis_cpow_rz(cmulti *z, rmulti  *x, dcomplex y){ cmulti *a=NULL,*b=NULL; a=libis_callocate_prec(libis_rget_prec(x)); b=libis_callocate_prec(DBL_MANT_DIG); libis_cset_r(a,x); libis_cset_z(b,y); libis_cpow_cc(z,a,b); CF(a); CF(b); }
/**
 @if en
 @brief Power `x^y`.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cpow_zr(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cset_r(), libis_cpow_cc()
 @else
 @brief べき乗 `x^y`。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cpow_zr(z, x, y);
 @endcode
 @see libis_cset_z(), libis_cset_r(), libis_cpow_cc()
 @endif
 */
void libis_cpow_zr(cmulti *z, dcomplex x, rmulti  *y){ cmulti *a=NULL,*b=NULL; a=libis_callocate_prec(DBL_MANT_DIG); b=libis_callocate_prec(libis_rget_prec(y)); libis_cset_z(a,x); libis_cset_r(b,y); libis_cpow_cc(z,a,b); CF(a); CF(b); }

/**
 @if en
 @brief Power `x^n`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] n Signed integer exponent, including INT_MIN.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cpow_ci(y, x, n);
 @endcode
 @see libis_cset_one(), libis_cis_real(), libis_rpow_ri(), libis_rset_zero(), libis_cset_c()
 @else
 @brief べき乗 `x^n`。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] n INT_MIN を含む整数指数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cpow_ci(y, x, n);
 @endcode
 @see libis_cset_one(), libis_cis_real(), libis_rpow_ri(), libis_rset_zero(), libis_cset_c()
 @endif
 */
void libis_cpow_ci(cmulti *y, cmulti *x, int n)
{
  cmulti *a=NULL;
  if(n==0){
    libis_cset_one(y);
  }else if(libis_cis_real(x)){
    libis_rpow_ri(C_R(y),C_R(x),n);
    libis_rset_zero(C_I(y));
  }else{
    unsigned int remaining=n<0 ? 0u-(unsigned int)n : (unsigned int)n;
    CAc(a,y);
    libis_cset_c(a,x);
    libis_cset_one(y);
    while(remaining){
      if(remaining & 1u) libis_cmul_cc(y,y,a);
      remaining>>=1;
      if(remaining) libis_cmul_cc(a,a,a);
    }
    if(n<0) libis_cinv_c(y,y);
    CF(a);
  }
}

/**
 @if en
 @brief Scale the components independently as `Re(y) = Re(x) * 2^nr` and `Im(y) = Im(x) * 2^ni`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] nr Real-component exponent.
 @param[in] ni Imaginary-component exponent.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cmul_2exp(y, x, nr, ni);
 @endcode
 @see libis_rmul_2exp()
 @else
 @brief 実部を `Re(y) = Re(x) * 2^nr`、虚部を `Im(y) = Im(x) * 2^ni` として個別に計算する。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] nr 実部の指数。
 @param[in] ni 虚部の指数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cmul_2exp(y, x, nr, ni);
 @endcode
 @see libis_rmul_2exp()
 @endif
 */
void libis_cmul_2exp(cmulti *y, cmulti *x, int nr, int ni)
{
  libis_rmul_2exp(C_R(y),C_R(x),nr);
  libis_rmul_2exp(C_I(y),C_I(x),ni);
}

/**
 @if en
 @brief Scale the components independently as `Re(y) = Re(x) / 2^nr` and `Im(y) = Im(x) / 2^ni`.
 @param[out] y Result storage.
 @param[in] x Input value.
 @param[in] nr Real-component exponent.
 @param[in] ni Imaginary-component exponent.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cdiv_2exp(y, x, nr, ni);
 @endcode
 @see libis_rdiv_2exp()
 @else
 @brief 実部を `Re(y) = Re(x) / 2^nr`、虚部を `Im(y) = Im(x) / 2^ni` として個別に計算する。
 @param[out] y 結果の格納先。
 @param[in] x 入力値。
 @param[in] nr 実部の指数。
 @param[in] ni 虚部の指数。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cdiv_2exp(y, x, nr, ni);
 @endcode
 @see libis_rdiv_2exp()
 @endif
 */
void libis_cdiv_2exp(cmulti *y, cmulti *x, int nr, int ni)
{
  libis_rdiv_2exp(C_R(y),C_R(x),nr);
  libis_rdiv_2exp(C_I(y),C_I(x),ni);
}

/**
 @if en
 @brief For each component t of x, store `10^floor(log10(|t|)-y)` in z and update x.
 @param[out] z Result storage.
 @param[in,out] x Replace each component t by log10(|t|)−y and return 10 raised to the floor of that value in the corresponding output component.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cexp10_floor_log10_abs_sub_cd(z, x, y);
 @endcode
 @see libis_rabs_r(), libis_rlog10_r(), libis_rsub_rd(), libis_rfloor_r(), libis_rexp10_r()
 @else
 @brief x の各成分 t について `10^floor(log10(|t|)-y)` を z に格納し、x も更新する。
 @param[out] z 結果の格納先。
 @param[in,out] x 実部・虚部の各 t を log10(|t|)−y に更新し、結果成分に 10^floor(log10(|t|)−y) を格納。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cexp10_floor_log10_abs_sub_cd(z, x, y);
 @endcode
 @see libis_rabs_r(), libis_rlog10_r(), libis_rsub_rd(), libis_rfloor_r(), libis_rexp10_r()
 @endif
 */
void libis_cexp10_floor_log10_abs_sub_cd(cmulti *z, cmulti *x, double y)
{
  rmulti *exp1=NULL,*exp2=NULL;
  RAc(exp1,x); RAc(exp2,x);
  libis_rabs_r(C_R(x),C_R(x));
  libis_rabs_r(C_I(x),C_I(x));
  libis_rlog10_r(C_R(x),C_R(x));
  libis_rlog10_r(C_I(x),C_I(x));
  libis_rsub_rd(C_R(x),C_R(x),y);
  libis_rsub_rd(C_I(x),C_I(x),y);
  libis_rfloor_r(exp1,C_R(x));
  libis_rfloor_r(exp2,C_I(x));
  libis_rexp10_r(C_R(z),exp1);
  libis_rexp10_r(C_I(z),exp2);
  RF(exp1);RF(exp2);
}

/**
 @if en
 @brief For each component t of x, store `2^floor(log2(|t|)-y)` in z and update x.
 @param[out] z Result storage.
 @param[in,out] x Replace each component t by log2(|t|)−y and return 2 raised to the floor of that value in the corresponding output component.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. Native floating-point values use double.
 @code{.c}
 libis_cexp2_floor_log2_abs_sub_cd(z, x, y);
 @endcode
 @see libis_rabs_r(), libis_rlog2_r(), libis_rsub_rd(), libis_rfloor_r(), libis_rexp2_r()
 @else
 @brief x の各成分 t について `2^floor(log2(|t|)-y)` を z に格納し、x も更新する。
 @param[out] z 結果の格納先。
 @param[in,out] x 実部・虚部の各 t を log2(|t|)−y に更新し、結果成分に 2^floor(log2(|t|)−y) を格納。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。
 @code{.c}
 libis_cexp2_floor_log2_abs_sub_cd(z, x, y);
 @endcode
 @see libis_rabs_r(), libis_rlog2_r(), libis_rsub_rd(), libis_rfloor_r(), libis_rexp2_r()
 @endif
 */
void libis_cexp2_floor_log2_abs_sub_cd(cmulti *z, cmulti *x, double y)
{
  rmulti *exp1=NULL,*exp2=NULL;
  RAc(exp1,x); RAc(exp2,x);
  libis_rabs_r(C_R(x),C_R(x));
  libis_rabs_r(C_I(x),C_I(x));
  libis_rlog2_r(C_R(x),C_R(x));
  libis_rlog2_r(C_I(x),C_I(x));
  libis_rsub_rd(C_R(x),C_R(x),y);
  libis_rsub_rd(C_I(x),C_I(x),y);
  libis_rfloor_r(exp1,C_R(x));
  libis_rfloor_r(exp2,C_I(x));
  libis_rexp2_r(C_R(z),exp1);
  libis_rexp2_r(C_I(z),exp2);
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
 libis_cmax2_cc(z, x, y);
 @endcode
 @see libis_ge_cc(), libis_cset_c()
 @else
 @brief 大きい方の選択。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cmax2_cc(z, x, y);
 @endcode
 @see libis_ge_cc(), libis_cset_c()
 @endif
 */
void libis_cmax2_cc(cmulti *z, cmulti *x, cmulti *y)
{
  if(libis_ge_cc(x,y)){ libis_cset_c(z,x); }
  else          { libis_cset_c(z,y); }
}

/**
 @if en
 @brief Select the smaller operand.
 @param[out] z Result storage.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round.
 @code{.c}
 libis_cmin2_cc(z, x, y);
 @endcode
 @see libis_le_cc(), libis_cset_c()
 @else
 @brief 小さい方の選択。
 @param[out] z 結果の格納先。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。
 @code{.c}
 libis_cmin2_cc(z, x, y);
 @endcode
 @see libis_le_cc(), libis_cset_c()
 @endif
 */
void libis_cmin2_cc(cmulti *z, cmulti *x, cmulti *y)
{
  if(libis_le_cc(x,y)){ libis_cset_c(z,x); }
  else          { libis_cset_c(z,y); }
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
 libis_cadd_mul_cc(z, x, y);
 @endcode
 @see libis_cmul_cc(), libis_cadd_cc()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_mul_cc(z, x, y);
 @endcode
 @see libis_cmul_cc(), libis_cadd_cc()
 @endif
 */
void libis_cadd_mul_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  libis_cmul_cc(a,x,y);   // a=x*y
  libis_cadd_cc(z,z,a);   // z=z+a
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
 libis_cadd_mul_cr(z, x, y);
 @endcode
 @see libis_cmul_cr(), libis_cadd_cc()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_mul_cr(z, x, y);
 @endcode
 @see libis_cmul_cr(), libis_cadd_cc()
 @endif
 */
void libis_cadd_mul_cr(cmulti *z, cmulti *x, rmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  libis_cmul_cr(a,x,y); // a=x*y
  libis_cadd_cc(z,z,a); // z=z+a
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
 libis_cadd_mul_cz(z, x, y);
 @endcode
 @see libis_cmul_cz(), libis_cadd_cc()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_mul_cz(z, x, y);
 @endcode
 @see libis_cmul_cz(), libis_cadd_cc()
 @endif
 */
void libis_cadd_mul_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  libis_cmul_cz(a,x,y); // a=x*y
  libis_cadd_cc(z,z,a); // z=z+a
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
 libis_cadd_mul_cd(z, x, y);
 @endcode
 @see libis_cmul_cd(), libis_cadd_cc()
 @else
 @brief 積の加算 `z + x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_mul_cd(z, x, y);
 @endcode
 @see libis_cmul_cd(), libis_cadd_cc()
 @endif
 */
void libis_cadd_mul_cd(cmulti *z, cmulti *x, double y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  libis_cmul_cd(a,x,y); // a=x*y
  libis_cadd_cc(z,z,a); // z=z+a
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
 libis_csub_mul_cc(z, x, y);
 @endcode
 @see libis_cmul_cc(), libis_csub_cc()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_mul_cc(z, x, y);
 @endcode
 @see libis_cmul_cc(), libis_csub_cc()
 @endif
 */
void libis_csub_mul_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  libis_cmul_cc(a,x,y);   // a=x*y
  libis_csub_cc(z,z,a);   // z=z-a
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
 libis_csub_mul_cc_ws(z, x, y, n_rws, rws, n_cws, cws);
 @endcode
 @see libis_cmul_cc_ws(), libis_csub_cc()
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
 libis_csub_mul_cc_ws(z, x, y, n_rws, rws, n_cws, cws);
 @endcode
 @see libis_cmul_cc_ws(), libis_csub_cc()
 @endif
 */
void libis_csub_mul_cc_ws(cmulti *z, cmulti *x, cmulti *y, int n_rws, rmulti **rws, int n_cws, cmulti **cws)
{
  NULL_EXC3(x,y,z);
  if(n_rws<1){ ERROR_EXIT("Error `n_rws=%d<1' in libis_csub_mul_cc_ws().\n",n_rws); }
  if(n_cws<2){ ERROR_EXIT("Error `n_cws=%d<2' in libis_csub_mul_cc_ws().\n",n_cws); }
  libis_cmul_cc_ws(cws[0],x,y,n_rws,rws,n_cws-1,cws+1); // cws[0]=x*y
  libis_csub_cc(z,z,cws[0]);                            // z=z-cws[0]
}

/**
 @if en
 @brief Subtract a product `z - x * y`.
 @param[in,out] z Value to update.
 @param[in] x Input value.
 @param[in] y Operand y.
 @details Use caller-owned initialized objects. Keep writable storage distinct. No return value. The destination sets the storage precision. Intermediate steps may round. NULL_EXC checks the designated pointers.
 @code{.c}
 libis_csub_mul_cr(z, x, y);
 @endcode
 @see libis_cmul_cr(), libis_csub_cc()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_mul_cr(z, x, y);
 @endcode
 @see libis_cmul_cr(), libis_csub_cc()
 @endif
 */
void libis_csub_mul_cr(cmulti *z, cmulti *x, rmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  libis_cmul_cr(a,x,y); // a=x*y
  libis_csub_cc(z,z,a); // z=z-a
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
 libis_csub_mul_cz(z, x, y);
 @endcode
 @see libis_cmul_cz(), libis_csub_cc()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_mul_cz(z, x, y);
 @endcode
 @see libis_cmul_cz(), libis_csub_cc()
 @endif
 */
void libis_csub_mul_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  libis_cmul_cz(a,x,y); // a=x*y
  libis_csub_cc(z,z,a); // z=z-a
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
 libis_csub_mul_cd(z, x, y);
 @endcode
 @see libis_cmul_cd(), libis_csub_cc()
 @else
 @brief 積の減算 `z - x * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_mul_cd(z, x, y);
 @endcode
 @see libis_cmul_cd(), libis_csub_cc()
 @endif
 */
void libis_csub_mul_cd(cmulti *z, cmulti *x, double y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  libis_cmul_cd(a,x,y); // a=x*y
  libis_csub_cc(z,z,a); // z=z-a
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
 libis_cadd_dot_cc(z, x, y);
 @endcode
 @see libis_cdot_cc(), libis_cadd_cc()
 @else
 @brief 共役積の加算 `z + conj(x) * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_dot_cc(z, x, y);
 @endcode
 @see libis_cdot_cc(), libis_cadd_cc()
 @endif
 */
void libis_cadd_dot_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  libis_cdot_cc(a,x,y);   // a=conj(x)*y
  libis_cadd_cc(z,z,a);   // z=z+a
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
 libis_cadd_dot_zc(z, x, y);
 @endcode
 @see libis_cdot_zc(), libis_cadd_cc()
 @else
 @brief 共役積の加算 `z + conj(x) * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_dot_zc(z, x, y);
 @endcode
 @see libis_cdot_zc(), libis_cadd_cc()
 @endif
 */
void libis_cadd_dot_zc(cmulti *z, dcomplex x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC2(y,z);
  CAc(a,z);
  libis_cdot_zc(a,x,y); // a=conj(x)*y
  libis_cadd_cc(z,z,a); // z=z+a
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
 libis_cadd_dot_cz(z, x, y);
 @endcode
 @see libis_cdot_cz(), libis_cadd_cc()
 @else
 @brief 共役積の加算 `z + conj(x) * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_cadd_dot_cz(z, x, y);
 @endcode
 @see libis_cdot_cz(), libis_cadd_cc()
 @endif
 */
void libis_cadd_dot_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  libis_cdot_cz(a,x,y); // a=conj(x)*y
  libis_cadd_cc(z,z,a); // z=z+a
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
 libis_csub_dot_cc(z, x, y);
 @endcode
 @see libis_cdot_cc(), libis_csub_cc()
 @else
 @brief 共役積の減算 `z - conj(x) * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_dot_cc(z, x, y);
 @endcode
 @see libis_cdot_cc(), libis_csub_cc()
 @endif
 */
void libis_csub_dot_cc(cmulti *z, cmulti *x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC3(x,y,z);
  CAc(a,z);
  libis_cdot_cc(a,x,y);   // a=conj(x)*y
  libis_csub_cc(z,z,a);   // z=z-a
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
 libis_csub_dot_zc(z, x, y);
 @endcode
 @see libis_cdot_zc(), libis_csub_cc()
 @else
 @brief 共役積の減算 `z - conj(x) * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_dot_zc(z, x, y);
 @endcode
 @see libis_cdot_zc(), libis_csub_cc()
 @endif
 */
void libis_csub_dot_zc(cmulti *z, dcomplex x, cmulti *y)
{
  cmulti *a=NULL;
  NULL_EXC2(y,z);
  CAc(a,z);
  libis_cdot_zc(a,x,y);   // a=conj(x)*y
  libis_csub_cc(z,z,a);   // z=z-a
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
 libis_csub_dot_cz(z, x, y);
 @endcode
 @see libis_cdot_cz(), libis_csub_cc()
 @else
 @brief 共役積の減算 `z - conj(x) * y`。
 @param[in,out] z 更新対象。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 戻り値なし。 格納精度は出力先に従う。途中の演算で丸めが生じ得る。 通常の浮動小数点値は double 精度。 指定のポインタを NULL_EXC で検査する。
 @code{.c}
 libis_csub_dot_cz(z, x, y);
 @endcode
 @see libis_cdot_cz(), libis_csub_cc()
 @endif
 */
void libis_csub_dot_cz(cmulti *z, cmulti *x, dcomplex y)
{
  cmulti *a=NULL;
  NULL_EXC2(x,z);
  CAc(a,z);
  libis_cdot_cz(a,x,y);   // a=conj(x)*y
  libis_csub_cc(z,z,a);   // z=z-a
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
 libis_ccmp_set_real_imag();
 @endcode
 @see cmulti.c
 @else
 @brief 実部、虚部の順で比較する設定。
 @details 引数なし。 戻り値なし。
 @code{.c}
 libis_ccmp_set_real_imag();
 @endcode
 @see cmulti.c
 @endif
 */
void libis_ccmp_set_real_imag(void)
{
  __cmulti_cmp_order=0;
}

/**
 @if en
 @brief Order by magnitude then angle.
 @details No arguments. No return value.
 @code{.c}
 libis_ccmp_set_abs_arg();
 @endcode
 @see cmulti.c
 @else
 @brief 絶対値、偏角の順で比較する設定。
 @details 引数なし。 戻り値なし。
 @code{.c}
 libis_ccmp_set_abs_arg();
 @endcode
 @see cmulti.c
 @endif
 */
void libis_ccmp_set_abs_arg(void)
{
  __cmulti_cmp_order=1;
}

/**
 @if en
 @brief Comparison mode, zero for Cartesian order.
 @return Comparison mode, zero for Cartesian order (int).
 @details No arguments.
 @code{.c}
 int result = libis_ccmp_get_type();
 @endcode
 @see cmulti.c
 @else
 @brief 比較モード（ゼロは直交座標順）。
 @return 比較モード（ゼロは直交座標順）（int）。
 @details 引数なし。
 @code{.c}
 int result = libis_ccmp_get_type();
 @endcode
 @see cmulti.c
 @endif
 */
int libis_ccmp_get_type(void)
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
 int result = libis_cmp_cc(x, y);
 @endcode
 @see libis_ccmp_get_type(), libis_cget_polar(), libis_cmp_rr()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cmp_cc(x, y);
 @endcode
 @see libis_ccmp_get_type(), libis_cget_polar(), libis_cmp_rr()
 @endif
 */
int libis_cmp_cc(cmulti *x, cmulti *y)
{
  rmulti *xr=NULL,*yr=NULL,*xt=NULL,*yt=NULL;
  int value;
  int p=MAX2(libis_cget_prec(x),libis_cget_prec(y));
  if(libis_ccmp_get_type()){
    xr=libis_rallocate_prec(p); yr=libis_rallocate_prec(p); xt=libis_rallocate_prec(p); yt=libis_rallocate_prec(p);
    libis_cget_polar(xr,xt,x);
    libis_cget_polar(yr,yt,y);
    value=libis_cmp_rr(xr,yr);
    if(value==0){ value=libis_cmp_rr(xt,yt); }
    RF(xr); RF(yr); RF(xt); RF(yt);
    return value;
  }else{
    value=libis_cmp_rr(C_R(x),C_R(y));
    if(value!=0){ return value; }
    return libis_cmp_rr(C_I(x),C_I(y));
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
 int result = libis_cmp_cz(x, y);
 @endcode
 @see libis_cset_z(), libis_cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_cmp_cz(x, y);
 @endcode
 @see libis_cset_z(), libis_cmp_cc()
 @endif
 */
int libis_cmp_cz(cmulti *x, dcomplex y)
{
  int value;
  cmulti *a=NULL;
  a=libis_callocate_prec(MAX2(libis_cget_prec(x),DBL_MANT_DIG));
  libis_cset_z(a,y); // a=y
  value=libis_cmp_cc(x,a);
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
 int result = libis_cmp_zc(x, y);
 @endcode
 @see libis_cset_z(), libis_cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_cmp_zc(x, y);
 @endcode
 @see libis_cset_z(), libis_cmp_cc()
 @endif
 */
int libis_cmp_zc(dcomplex x, cmulti *y)
{
  int value;
  cmulti *a=NULL;
  a=libis_callocate_prec(MAX2(libis_cget_prec(y),DBL_MANT_DIG));
  libis_cset_z(a,x); // a=x
  value=libis_cmp_cc(a,y);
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
 int result = libis_cmp_cr(x, y);
 @endcode
 @see libis_cset_r(), libis_cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cmp_cr(x, y);
 @endcode
 @see libis_cset_r(), libis_cmp_cc()
 @endif
 */
int libis_cmp_cr(cmulti *x, rmulti *y)
{
  int value;
  cmulti *a=NULL;
  a=libis_callocate_prec(MAX2(libis_cget_prec(x),libis_rget_prec(y)));
  libis_cset_r(a,y); // a=y
  value=libis_cmp_cc(x,a);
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
 int result = libis_cmp_rc(x, y);
 @endcode
 @see libis_cset_r(), libis_cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cmp_rc(x, y);
 @endcode
 @see libis_cset_r(), libis_cmp_cc()
 @endif
 */
int libis_cmp_rc(rmulti *x, cmulti *y)
{
  int value;
  cmulti *a=NULL;
  a=libis_callocate_prec(MAX2(libis_cget_prec(y),libis_rget_prec(x)));
  libis_cset_r(a,x); // a=x
  value=libis_cmp_cc(a,y);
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
 int result = libis_cmp_cd(x, y);
 @endcode
 @see libis_cset_d(), libis_cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_cmp_cd(x, y);
 @endcode
 @see libis_cset_d(), libis_cmp_cc()
 @endif
 */
int libis_cmp_cd(cmulti *x, double y)
{
  int value;
  cmulti *a=NULL;
  a=libis_callocate_prec(MAX2(libis_cget_prec(x),DBL_MANT_DIG));
  libis_cset_d(a,y); // a=y
  value=libis_cmp_cc(x,a);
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
 int result = libis_cmp_dc(x, y);
 @endcode
 @see libis_cset_d(), libis_cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_cmp_dc(x, y);
 @endcode
 @see libis_cset_d(), libis_cmp_cc()
 @endif
 */
int libis_cmp_dc(double x, cmulti *y)
{
  int value;
  cmulti *a=NULL;
  a=libis_callocate_prec(MAX2(libis_cget_prec(y),DBL_MANT_DIG));
  libis_cset_d(a,x); // a=x
  value=libis_cmp_cc(a,y);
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
 int result = libis_cmp_rz(x, y);
 @endcode
 @see libis_cset_r(), libis_cset_z(), libis_cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_cmp_rz(x, y);
 @endcode
 @see libis_cset_r(), libis_cset_z(), libis_cmp_cc()
 @endif
 */
int libis_cmp_rz(rmulti *x, dcomplex y)
{
  int value;
  cmulti *a=NULL,*b=NULL;
  int prec=MAX2(libis_rget_prec(x),DBL_MANT_DIG);
  a=libis_callocate_prec(prec); b=libis_callocate_prec(prec);
  libis_cset_r(a,x); // a=x
  libis_cset_z(b,y); // b=y
  value=libis_cmp_cc(a,b);
  CF(a); CF(b);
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
 int result = libis_cmp_zr(x, y);
 @endcode
 @see libis_cset_z(), libis_cset_r(), libis_cmp_cc()
 @else
 @brief 直交座標順なら実部と虚部、極座標順なら絶対値と偏角を順に比較。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。 通常の浮動小数点値は double 精度。
 @code{.c}
 int result = libis_cmp_zr(x, y);
 @endcode
 @see libis_cset_z(), libis_cset_r(), libis_cmp_cc()
 @endif
 */
int libis_cmp_zr(dcomplex x, rmulti *y)
{
  int value;
  cmulti *a=NULL,*b=NULL;
  int prec=MAX2(libis_rget_prec(y),DBL_MANT_DIG);
  a=libis_callocate_prec(prec); b=libis_callocate_prec(prec);
  libis_cset_z(a,x); // a=x
  libis_cset_r(b,y); // b=y
  value=libis_cmp_cc(a,b);
  CF(a); CF(b);
  return value;
}

/**
 @if en
 @brief Test `x == y` using libis_cmp_cc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_cc(x, y);
 @endcode
 @see libis_cmp_cc()
 @else
 @brief libis_cmp_cc() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_cc(x, y);
 @endcode
 @see libis_cmp_cc()
 @endif
 */
int libis_eq_cc(cmulti *x, cmulti *y)    { return (!libis_cis_nan(x) && !libis_cis_nan(y) && libis_cmp_cc(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_cz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_cz(x, y);
 @endcode
 @see libis_cmp_cz()
 @else
 @brief libis_cmp_cz() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_cz(x, y);
 @endcode
 @see libis_cmp_cz()
 @endif
 */
int libis_eq_cz(cmulti *x, dcomplex y)   { return (!libis_cis_nan(x) && !libis_zis_nan(y) && libis_cmp_cz(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_zc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_zc(x, y);
 @endcode
 @see libis_cmp_zc()
 @else
 @brief libis_cmp_zc() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_zc(x, y);
 @endcode
 @see libis_cmp_zc()
 @endif
 */
int libis_eq_zc(dcomplex x, cmulti *y)   { return (!libis_zis_nan(x) && !libis_cis_nan(y) && libis_cmp_zc(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_cr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_cr(x, y);
 @endcode
 @see libis_cmp_cr()
 @else
 @brief libis_cmp_cr() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_cr(x, y);
 @endcode
 @see libis_cmp_cr()
 @endif
 */
int libis_eq_cr(cmulti *x, rmulti *y)    { return (!libis_cis_nan(x) && !libis_ris_nan(y) && libis_cmp_cr(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_rc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_rc(x, y);
 @endcode
 @see libis_cmp_rc()
 @else
 @brief libis_cmp_rc() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_rc(x, y);
 @endcode
 @see libis_cmp_rc()
 @endif
 */
int libis_eq_rc(rmulti *x, cmulti *y)    { return (!libis_ris_nan(x) && !libis_cis_nan(y) && libis_cmp_rc(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_cd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_cd(x, y);
 @endcode
 @see libis_cmp_cd()
 @else
 @brief libis_cmp_cd() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_cd(x, y);
 @endcode
 @see libis_cmp_cd()
 @endif
 */
int libis_eq_cd(cmulti *x, double y)     { return (!libis_cis_nan(x) && !libis_dis_nan(y) && libis_cmp_cd(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_dc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_dc(x, y);
 @endcode
 @see libis_cmp_dc()
 @else
 @brief libis_cmp_dc() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_dc(x, y);
 @endcode
 @see libis_cmp_dc()
 @endif
 */
int libis_eq_dc(double x, cmulti *y)     { return (!libis_dis_nan(x) && !libis_cis_nan(y) && libis_cmp_dc(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_rz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_rz(x, y);
 @endcode
 @see libis_cmp_rz()
 @else
 @brief libis_cmp_rz() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_rz(x, y);
 @endcode
 @see libis_cmp_rz()
 @endif
 */
int libis_eq_rz(rmulti *x, dcomplex y)   { return (!libis_ris_nan(x) && !libis_zis_nan(y) && libis_cmp_rz(x,y)==0); }
/**
 @if en
 @brief Test `x == y` using libis_cmp_zr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_zr(x, y);
 @endcode
 @see libis_cmp_zr()
 @else
 @brief libis_cmp_zr() により `x == y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_zr(x, y);
 @endcode
 @see libis_cmp_zr()
 @endif
 */
int libis_eq_zr(dcomplex x, rmulti *y)   { return (!libis_zis_nan(x) && !libis_ris_nan(y) && libis_cmp_zr(x,y)==0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_cc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ne_cc(x, y);
 @endcode
 @see libis_cmp_cc()
 @else
 @brief libis_cmp_cc() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ne_cc(x, y);
 @endcode
 @see libis_cmp_cc()
 @endif
 */
int libis_ne_cc(cmulti *x, cmulti *y)    { return (!libis_cis_nan(x) && !libis_cis_nan(y) && libis_cmp_cc(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_cz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ne_cz(x, y);
 @endcode
 @see libis_cmp_cz()
 @else
 @brief libis_cmp_cz() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ne_cz(x, y);
 @endcode
 @see libis_cmp_cz()
 @endif
 */
int libis_ne_cz(cmulti *x, dcomplex y)   { return (!libis_cis_nan(x) && !libis_zis_nan(y) && libis_cmp_cz(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_zc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ne_zc(x, y);
 @endcode
 @see libis_cmp_zc()
 @else
 @brief libis_cmp_zc() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ne_zc(x, y);
 @endcode
 @see libis_cmp_zc()
 @endif
 */
int libis_ne_zc(dcomplex x, cmulti *y)   { return (!libis_zis_nan(x) && !libis_cis_nan(y) && libis_cmp_zc(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_cr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ne_cr(x, y);
 @endcode
 @see libis_cmp_cr()
 @else
 @brief libis_cmp_cr() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ne_cr(x, y);
 @endcode
 @see libis_cmp_cr()
 @endif
 */
int libis_ne_cr(cmulti *x, rmulti *y)    { return (!libis_cis_nan(x) && !libis_ris_nan(y) && libis_cmp_cr(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_rc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ne_rc(x, y);
 @endcode
 @see libis_cmp_rc()
 @else
 @brief libis_cmp_rc() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ne_rc(x, y);
 @endcode
 @see libis_cmp_rc()
 @endif
 */
int libis_ne_rc(rmulti *x, cmulti *y)    { return (!libis_ris_nan(x) && !libis_cis_nan(y) && libis_cmp_rc(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_cd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ne_cd(x, y);
 @endcode
 @see libis_cmp_cd()
 @else
 @brief libis_cmp_cd() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ne_cd(x, y);
 @endcode
 @see libis_cmp_cd()
 @endif
 */
int libis_ne_cd(cmulti *x, double y)     { return (!libis_cis_nan(x) && !libis_dis_nan(y) && libis_cmp_cd(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_dc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ne_dc(x, y);
 @endcode
 @see libis_cmp_dc()
 @else
 @brief libis_cmp_dc() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ne_dc(x, y);
 @endcode
 @see libis_cmp_dc()
 @endif
 */
int libis_ne_dc(double x, cmulti *y)     { return (!libis_dis_nan(x) && !libis_cis_nan(y) && libis_cmp_dc(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_rz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ne_rz(x, y);
 @endcode
 @see libis_cmp_rz()
 @else
 @brief libis_cmp_rz() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ne_rz(x, y);
 @endcode
 @see libis_cmp_rz()
 @endif
 */
int libis_ne_rz(rmulti *x, dcomplex y)   { return (!libis_ris_nan(x) && !libis_zis_nan(y) && libis_cmp_rz(x,y)!=0); }
/**
 @if en
 @brief Test `x != y` using libis_cmp_zr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ne_zr(x, y);
 @endcode
 @see libis_cmp_zr()
 @else
 @brief libis_cmp_zr() により `x != y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ne_zr(x, y);
 @endcode
 @see libis_cmp_zr()
 @endif
 */
int libis_ne_zr(dcomplex x, rmulti *y)   { return (!libis_zis_nan(x) && !libis_ris_nan(y) && libis_cmp_zr(x,y)!=0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_cc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_cc(x, y);
 @endcode
 @see libis_cmp_cc()
 @else
 @brief libis_cmp_cc() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_cc(x, y);
 @endcode
 @see libis_cmp_cc()
 @endif
 */
int libis_gt_cc(cmulti *x, cmulti *y)    { return (!libis_cis_nan(x) && !libis_cis_nan(y) && libis_cmp_cc(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_cz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_cz(x, y);
 @endcode
 @see libis_cmp_cz()
 @else
 @brief libis_cmp_cz() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_cz(x, y);
 @endcode
 @see libis_cmp_cz()
 @endif
 */
int libis_gt_cz(cmulti *x, dcomplex y)   { return (!libis_cis_nan(x) && !libis_zis_nan(y) && libis_cmp_cz(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_zc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_zc(x, y);
 @endcode
 @see libis_cmp_zc()
 @else
 @brief libis_cmp_zc() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_zc(x, y);
 @endcode
 @see libis_cmp_zc()
 @endif
 */
int libis_gt_zc(dcomplex x, cmulti *y)   { return (!libis_zis_nan(x) && !libis_cis_nan(y) && libis_cmp_zc(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_cr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_cr(x, y);
 @endcode
 @see libis_cmp_cr()
 @else
 @brief libis_cmp_cr() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_cr(x, y);
 @endcode
 @see libis_cmp_cr()
 @endif
 */
int libis_gt_cr(cmulti *x, rmulti *y)    { return (!libis_cis_nan(x) && !libis_ris_nan(y) && libis_cmp_cr(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_rc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_rc(x, y);
 @endcode
 @see libis_cmp_rc()
 @else
 @brief libis_cmp_rc() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_rc(x, y);
 @endcode
 @see libis_cmp_rc()
 @endif
 */
int libis_gt_rc(rmulti *x, cmulti *y)    { return (!libis_ris_nan(x) && !libis_cis_nan(y) && libis_cmp_rc(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_cd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_cd(x, y);
 @endcode
 @see libis_cmp_cd()
 @else
 @brief libis_cmp_cd() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_cd(x, y);
 @endcode
 @see libis_cmp_cd()
 @endif
 */
int libis_gt_cd(cmulti *x, double y)     { return (!libis_cis_nan(x) && !libis_dis_nan(y) && libis_cmp_cd(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_dc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_dc(x, y);
 @endcode
 @see libis_cmp_dc()
 @else
 @brief libis_cmp_dc() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_dc(x, y);
 @endcode
 @see libis_cmp_dc()
 @endif
 */
int libis_gt_dc(double x, cmulti *y)     { return (!libis_dis_nan(x) && !libis_cis_nan(y) && libis_cmp_dc(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_rz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_rz(x, y);
 @endcode
 @see libis_cmp_rz()
 @else
 @brief libis_cmp_rz() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_rz(x, y);
 @endcode
 @see libis_cmp_rz()
 @endif
 */
int libis_gt_rz(rmulti *x, dcomplex y)   { return (!libis_ris_nan(x) && !libis_zis_nan(y) && libis_cmp_rz(x,y)>0); }
/**
 @if en
 @brief Test `x > y` using libis_cmp_zr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_zr(x, y);
 @endcode
 @see libis_cmp_zr()
 @else
 @brief libis_cmp_zr() により `x > y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_zr(x, y);
 @endcode
 @see libis_cmp_zr()
 @endif
 */
int libis_gt_zr(dcomplex x, rmulti *y)   { return (!libis_zis_nan(x) && !libis_ris_nan(y) && libis_cmp_zr(x,y)>0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_cc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_cc(x, y);
 @endcode
 @see libis_cmp_cc()
 @else
 @brief libis_cmp_cc() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_cc(x, y);
 @endcode
 @see libis_cmp_cc()
 @endif
 */
int libis_ge_cc(cmulti *x, cmulti *y)    { return (!libis_cis_nan(x) && !libis_cis_nan(y) && libis_cmp_cc(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_cz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_cz(x, y);
 @endcode
 @see libis_cmp_cz()
 @else
 @brief libis_cmp_cz() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_cz(x, y);
 @endcode
 @see libis_cmp_cz()
 @endif
 */
int libis_ge_cz(cmulti *x, dcomplex y)   { return (!libis_cis_nan(x) && !libis_zis_nan(y) && libis_cmp_cz(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_zc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_zc(x, y);
 @endcode
 @see libis_cmp_zc()
 @else
 @brief libis_cmp_zc() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_zc(x, y);
 @endcode
 @see libis_cmp_zc()
 @endif
 */
int libis_ge_zc(dcomplex x, cmulti *y)   { return (!libis_zis_nan(x) && !libis_cis_nan(y) && libis_cmp_zc(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_cr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_cr(x, y);
 @endcode
 @see libis_cmp_cr()
 @else
 @brief libis_cmp_cr() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_cr(x, y);
 @endcode
 @see libis_cmp_cr()
 @endif
 */
int libis_ge_cr(cmulti *x, rmulti *y)    { return (!libis_cis_nan(x) && !libis_ris_nan(y) && libis_cmp_cr(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_rc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_rc(x, y);
 @endcode
 @see libis_cmp_rc()
 @else
 @brief libis_cmp_rc() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_rc(x, y);
 @endcode
 @see libis_cmp_rc()
 @endif
 */
int libis_ge_rc(rmulti *x, cmulti *y)    { return (!libis_ris_nan(x) && !libis_cis_nan(y) && libis_cmp_rc(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_cd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_cd(x, y);
 @endcode
 @see libis_cmp_cd()
 @else
 @brief libis_cmp_cd() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_cd(x, y);
 @endcode
 @see libis_cmp_cd()
 @endif
 */
int libis_ge_cd(cmulti *x, double y)     { return (!libis_cis_nan(x) && !libis_dis_nan(y) && libis_cmp_cd(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_dc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_dc(x, y);
 @endcode
 @see libis_cmp_dc()
 @else
 @brief libis_cmp_dc() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_dc(x, y);
 @endcode
 @see libis_cmp_dc()
 @endif
 */
int libis_ge_dc(double x, cmulti *y)     { return (!libis_dis_nan(x) && !libis_cis_nan(y) && libis_cmp_dc(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_rz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_rz(x, y);
 @endcode
 @see libis_cmp_rz()
 @else
 @brief libis_cmp_rz() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_rz(x, y);
 @endcode
 @see libis_cmp_rz()
 @endif
 */
int libis_ge_rz(rmulti *x, dcomplex y)   { return (!libis_ris_nan(x) && !libis_zis_nan(y) && libis_cmp_rz(x,y)>=0); }
/**
 @if en
 @brief Test `x >= y` using libis_cmp_zr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_zr(x, y);
 @endcode
 @see libis_cmp_zr()
 @else
 @brief libis_cmp_zr() により `x >= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_zr(x, y);
 @endcode
 @see libis_cmp_zr()
 @endif
 */
int libis_ge_zr(dcomplex x, rmulti *y)   { return (!libis_zis_nan(x) && !libis_ris_nan(y) && libis_cmp_zr(x,y)>=0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_cc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_cc(x, y);
 @endcode
 @see libis_cmp_cc()
 @else
 @brief libis_cmp_cc() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_cc(x, y);
 @endcode
 @see libis_cmp_cc()
 @endif
 */
int libis_lt_cc(cmulti *x, cmulti *y)    { return (!libis_cis_nan(x) && !libis_cis_nan(y) && libis_cmp_cc(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_cz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_cz(x, y);
 @endcode
 @see libis_cmp_cz()
 @else
 @brief libis_cmp_cz() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_cz(x, y);
 @endcode
 @see libis_cmp_cz()
 @endif
 */
int libis_lt_cz(cmulti *x, dcomplex y)   { return (!libis_cis_nan(x) && !libis_zis_nan(y) && libis_cmp_cz(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_zc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_zc(x, y);
 @endcode
 @see libis_cmp_zc()
 @else
 @brief libis_cmp_zc() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_zc(x, y);
 @endcode
 @see libis_cmp_zc()
 @endif
 */
int libis_lt_zc(dcomplex x, cmulti *y)   { return (!libis_zis_nan(x) && !libis_cis_nan(y) && libis_cmp_zc(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_cr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_cr(x, y);
 @endcode
 @see libis_cmp_cr()
 @else
 @brief libis_cmp_cr() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_cr(x, y);
 @endcode
 @see libis_cmp_cr()
 @endif
 */
int libis_lt_cr(cmulti *x, rmulti *y)    { return (!libis_cis_nan(x) && !libis_ris_nan(y) && libis_cmp_cr(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_rc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_rc(x, y);
 @endcode
 @see libis_cmp_rc()
 @else
 @brief libis_cmp_rc() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_rc(x, y);
 @endcode
 @see libis_cmp_rc()
 @endif
 */
int libis_lt_rc(rmulti *x, cmulti *y)    { return (!libis_ris_nan(x) && !libis_cis_nan(y) && libis_cmp_rc(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_cd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_cd(x, y);
 @endcode
 @see libis_cmp_cd()
 @else
 @brief libis_cmp_cd() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_cd(x, y);
 @endcode
 @see libis_cmp_cd()
 @endif
 */
int libis_lt_cd(cmulti *x, double y)     { return (!libis_cis_nan(x) && !libis_dis_nan(y) && libis_cmp_cd(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_dc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_dc(x, y);
 @endcode
 @see libis_cmp_dc()
 @else
 @brief libis_cmp_dc() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_dc(x, y);
 @endcode
 @see libis_cmp_dc()
 @endif
 */
int libis_lt_dc(double x, cmulti *y)     { return (!libis_dis_nan(x) && !libis_cis_nan(y) && libis_cmp_dc(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_rz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_rz(x, y);
 @endcode
 @see libis_cmp_rz()
 @else
 @brief libis_cmp_rz() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_rz(x, y);
 @endcode
 @see libis_cmp_rz()
 @endif
 */
int libis_lt_rz(rmulti *x, dcomplex y)   { return (!libis_ris_nan(x) && !libis_zis_nan(y) && libis_cmp_rz(x,y)<0); }
/**
 @if en
 @brief Test `x < y` using libis_cmp_zr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_zr(x, y);
 @endcode
 @see libis_cmp_zr()
 @else
 @brief libis_cmp_zr() により `x < y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_zr(x, y);
 @endcode
 @see libis_cmp_zr()
 @endif
 */
int libis_lt_zr(dcomplex x, rmulti *y)   { return (!libis_zis_nan(x) && !libis_ris_nan(y) && libis_cmp_zr(x,y)<0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_cc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_cc(x, y);
 @endcode
 @see libis_cmp_cc()
 @else
 @brief libis_cmp_cc() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_cc(x, y);
 @endcode
 @see libis_cmp_cc()
 @endif
 */
int libis_le_cc(cmulti *x, cmulti *y)    { return (!libis_cis_nan(x) && !libis_cis_nan(y) && libis_cmp_cc(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_cz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_cz(x, y);
 @endcode
 @see libis_cmp_cz()
 @else
 @brief libis_cmp_cz() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_cz(x, y);
 @endcode
 @see libis_cmp_cz()
 @endif
 */
int libis_le_cz(cmulti *x, dcomplex y)   { return (!libis_cis_nan(x) && !libis_zis_nan(y) && libis_cmp_cz(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_zc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_zc(x, y);
 @endcode
 @see libis_cmp_zc()
 @else
 @brief libis_cmp_zc() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_zc(x, y);
 @endcode
 @see libis_cmp_zc()
 @endif
 */
int libis_le_zc(dcomplex x, cmulti *y)   { return (!libis_zis_nan(x) && !libis_cis_nan(y) && libis_cmp_zc(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_cr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_cr(x, y);
 @endcode
 @see libis_cmp_cr()
 @else
 @brief libis_cmp_cr() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_cr(x, y);
 @endcode
 @see libis_cmp_cr()
 @endif
 */
int libis_le_cr(cmulti *x, rmulti *y)    { return (!libis_cis_nan(x) && !libis_ris_nan(y) && libis_cmp_cr(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_rc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_rc(x, y);
 @endcode
 @see libis_cmp_rc()
 @else
 @brief libis_cmp_rc() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_rc(x, y);
 @endcode
 @see libis_cmp_rc()
 @endif
 */
int libis_le_rc(rmulti *x, cmulti *y)    { return (!libis_ris_nan(x) && !libis_cis_nan(y) && libis_cmp_rc(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_cd().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_cd(x, y);
 @endcode
 @see libis_cmp_cd()
 @else
 @brief libis_cmp_cd() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_cd(x, y);
 @endcode
 @see libis_cmp_cd()
 @endif
 */
int libis_le_cd(cmulti *x, double y)     { return (!libis_cis_nan(x) && !libis_dis_nan(y) && libis_cmp_cd(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_dc().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_dc(x, y);
 @endcode
 @see libis_cmp_dc()
 @else
 @brief libis_cmp_dc() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_dc(x, y);
 @endcode
 @see libis_cmp_dc()
 @endif
 */
int libis_le_dc(double x, cmulti *y)     { return (!libis_dis_nan(x) && !libis_cis_nan(y) && libis_cmp_dc(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_rz().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_rz(x, y);
 @endcode
 @see libis_cmp_rz()
 @else
 @brief libis_cmp_rz() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_rz(x, y);
 @endcode
 @see libis_cmp_rz()
 @endif
 */
int libis_le_rz(rmulti *x, dcomplex y)   { return (!libis_ris_nan(x) && !libis_zis_nan(y) && libis_cmp_rz(x,y)<=0); }
/**
 @if en
 @brief Test `x <= y` using libis_cmp_zr().
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 if the comparison holds, 0 otherwise. Any NaN input gives 0.
 @details libis_ccmp_get_type() selects real then imaginary (zero) or magnitude then angle (nonzero). Conversion and polar coordinates may round. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_zr(x, y);
 @endcode
 @see libis_cmp_zr()
 @else
 @brief libis_cmp_zr() により `x <= y` を判定する。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 条件を満たせば 1、それ以外は 0。入力に NaN が含まれる場合は 0。
 @details libis_ccmp_get_type() がゼロなら実部、虚部の順、非ゼロなら絶対値、偏角の順で比較する。型変換や極座標計算には丸めが生じ得る。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_zr(x, y);
 @endcode
 @see libis_cmp_zr()
 @endif
 */
int libis_le_zr(dcomplex x, rmulti *y)   { return (!libis_zis_nan(x) && !libis_ris_nan(y) && libis_cmp_zr(x,y)<=0); }

/**
 @if en
 @brief Three-way comparison `|x| vs |y|`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Sign of the comparison for ordered inputs.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cmp_abs_cc(x, y);
 @endcode
 @see libis_rabs2_c(), libis_cmp_rr()
 @else
 @brief 三方向比較 `|x| vs |y|`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 順序が定まるとき、比較の結果を符号で返す。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cmp_abs_cc(x, y);
 @endcode
 @see libis_rabs2_c(), libis_cmp_rr()
 @endif
 */
int libis_cmp_abs_cc(cmulti *x, cmulti *y)
{
  int value;
  int p=MAX2(libis_cget_prec(x),libis_cget_prec(y));
  rmulti *ax=NULL,*ay=NULL;
  ax=libis_rallocate_prec(p); ay=libis_rallocate_prec(p);
  libis_rabs2_c(ax,x); // ax=abs(x)^2
  libis_rabs2_c(ay,y); // ay=abs(y)^2
  value=libis_cmp_rr(ax,ay);
  RF(ax); RF(ay);  
  return value;
}

/**
 @if en
 @brief Test `libis_cis_number(x)&&libis_cis_number(y)&&libis_cmp_abs_cc(x,y)==0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare squared magnitudes at the maximum precision of all four components. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_eq_abs_cc(x, y);
 @endcode
 @see libis_cmp_abs_cc()
 @else
 @brief 判定式は `libis_cis_number(x)&&libis_cis_number(y)&&libis_cmp_abs_cc(x,y)==0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 入力の全4成分の最大精度で絶対値の二乗を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_eq_abs_cc(x, y);
 @endcode
 @see libis_cmp_abs_cc()
 @endif
 */
int libis_eq_abs_cc(cmulti *x, cmulti *y) { return libis_cis_number(x) && libis_cis_number(y) && libis_cmp_abs_cc(x,y)==0; }
/**
 @if en
 @brief Test `libis_cis_number(x)&&libis_cis_number(y)&&libis_cmp_abs_cc(x,y)>0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare squared magnitudes at the maximum precision of all four components. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_gt_abs_cc(x, y);
 @endcode
 @see libis_cmp_abs_cc()
 @else
 @brief 判定式は `libis_cis_number(x)&&libis_cis_number(y)&&libis_cmp_abs_cc(x,y)>0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 入力の全4成分の最大精度で絶対値の二乗を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_gt_abs_cc(x, y);
 @endcode
 @see libis_cmp_abs_cc()
 @endif
 */
int libis_gt_abs_cc(cmulti *x, cmulti *y) { return libis_cis_number(x) && libis_cis_number(y) && libis_cmp_abs_cc(x,y)>0;  }
/**
 @if en
 @brief Test `libis_cis_number(x)&&libis_cis_number(y)&&libis_cmp_abs_cc(x,y)>=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare squared magnitudes at the maximum precision of all four components. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_ge_abs_cc(x, y);
 @endcode
 @see libis_cmp_abs_cc()
 @else
 @brief 判定式は `libis_cis_number(x)&&libis_cis_number(y)&&libis_cmp_abs_cc(x,y)>=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 入力の全4成分の最大精度で絶対値の二乗を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_ge_abs_cc(x, y);
 @endcode
 @see libis_cmp_abs_cc()
 @endif
 */
int libis_ge_abs_cc(cmulti *x, cmulti *y) { return libis_cis_number(x) && libis_cis_number(y) && libis_cmp_abs_cc(x,y)>=0; }
/**
 @if en
 @brief Test `libis_cis_number(x)&&libis_cis_number(y)&&libis_cmp_abs_cc(x,y)<0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare squared magnitudes at the maximum precision of all four components. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_lt_abs_cc(x, y);
 @endcode
 @see libis_cmp_abs_cc()
 @else
 @brief 判定式は `libis_cis_number(x)&&libis_cis_number(y)&&libis_cmp_abs_cc(x,y)<0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 入力の全4成分の最大精度で絶対値の二乗を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_lt_abs_cc(x, y);
 @endcode
 @see libis_cmp_abs_cc()
 @endif
 */
int libis_lt_abs_cc(cmulti *x, cmulti *y) { return libis_cis_number(x) && libis_cis_number(y) && libis_cmp_abs_cc(x,y)<0;  }
/**
 @if en
 @brief Test `libis_cis_number(x)&&libis_cis_number(y)&&libis_cmp_abs_cc(x,y)<=0`.
 @param[in] x Left operand.
 @param[in] y Right operand.
 @return 1 when true, 0 otherwise.
 @details Compare squared magnitudes at the maximum precision of all four components. Inputs are borrowed and may coincide. Supply valid initialized objects.
 @code{.c}
 libis_le_abs_cc(x, y);
 @endcode
 @see libis_cmp_abs_cc()
 @else
 @brief 判定式は `libis_cis_number(x)&&libis_cis_number(y)&&libis_cmp_abs_cc(x,y)<=0`。
 @param[in] x 左辺。
 @param[in] y 右辺。
 @return 真なら 1、偽なら 0。
 @details 入力の全4成分の最大精度で絶対値の二乗を求めて比較する。 入力は呼出側所有で同一の値を参照可。初期化済みの有効な値を渡す。
 @code{.c}
 libis_le_abs_cc(x, y);
 @endcode
 @see libis_cmp_abs_cc()
 @endif
 */
int libis_le_abs_cc(cmulti *x, cmulti *y) { return libis_cis_number(x) && libis_cis_number(y) && libis_cmp_abs_cc(x,y)<=0; }
/**
 @if en
 @brief Evaluate the predicate `libis_cis_number(x)&&libis_cis_number(y)&&libis_eq_rr(C_R(x),C_R(y))&&libis_eq_rr(C_I(x),C_I(y))`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_ceq_cc(x, y);
 @endcode
 @see libis_cis_number(), libis_eq_rr()
 @else
 @brief 条件判定 `libis_cis_number(x)&&libis_cis_number(y)&&libis_eq_rr(C_R(x),C_R(y))&&libis_eq_rr(C_I(x),C_I(y))`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_ceq_cc(x, y);
 @endcode
 @see libis_cis_number(), libis_eq_rr()
 @endif
 */
int libis_ceq_cc(cmulti *x, cmulti *y){ return libis_cis_number(x) && libis_cis_number(y) && libis_eq_rr(C_R(x),C_R(y)) && libis_eq_rr(C_I(x),C_I(y)); }
/**
 @if en
 @brief Evaluate the predicate `libis_cis_number(x)&&libis_cis_number(y)&&libis_gt_rr(C_R(x),C_R(y))&&libis_gt_rr(C_I(x),C_I(y))`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cgt_cc(x, y);
 @endcode
 @see libis_cis_number(), libis_gt_rr()
 @else
 @brief 条件判定 `libis_cis_number(x)&&libis_cis_number(y)&&libis_gt_rr(C_R(x),C_R(y))&&libis_gt_rr(C_I(x),C_I(y))`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cgt_cc(x, y);
 @endcode
 @see libis_cis_number(), libis_gt_rr()
 @endif
 */
int libis_cgt_cc(cmulti *x, cmulti *y){ return libis_cis_number(x) && libis_cis_number(y) && libis_gt_rr(C_R(x),C_R(y)) && libis_gt_rr(C_I(x),C_I(y)); }
/**
 @if en
 @brief Evaluate the predicate `libis_cis_number(x)&&libis_cis_number(y)&&libis_ge_rr(C_R(x),C_R(y))&&libis_ge_rr(C_I(x),C_I(y))`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cge_cc(x, y);
 @endcode
 @see libis_cis_number(), libis_ge_rr()
 @else
 @brief 条件判定 `libis_cis_number(x)&&libis_cis_number(y)&&libis_ge_rr(C_R(x),C_R(y))&&libis_ge_rr(C_I(x),C_I(y))`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cge_cc(x, y);
 @endcode
 @see libis_cis_number(), libis_ge_rr()
 @endif
 */
int libis_cge_cc(cmulti *x, cmulti *y){ return libis_cis_number(x) && libis_cis_number(y) && libis_ge_rr(C_R(x),C_R(y)) && libis_ge_rr(C_I(x),C_I(y)); }
/**
 @if en
 @brief Evaluate the predicate `libis_cis_number(x)&&libis_cis_number(y)&&libis_lt_rr(C_R(x),C_R(y))&&libis_lt_rr(C_I(x),C_I(y))`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_clt_cc(x, y);
 @endcode
 @see libis_cis_number(), libis_lt_rr()
 @else
 @brief 条件判定 `libis_cis_number(x)&&libis_cis_number(y)&&libis_lt_rr(C_R(x),C_R(y))&&libis_lt_rr(C_I(x),C_I(y))`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_clt_cc(x, y);
 @endcode
 @see libis_cis_number(), libis_lt_rr()
 @endif
 */
int libis_clt_cc(cmulti *x, cmulti *y){ return libis_cis_number(x) && libis_cis_number(y) && libis_lt_rr(C_R(x),C_R(y)) && libis_lt_rr(C_I(x),C_I(y)); }
/**
 @if en
 @brief Evaluate the predicate `libis_cis_number(x)&&libis_cis_number(y)&&libis_le_rr(C_R(x),C_R(y))&&libis_le_rr(C_I(x),C_I(y))`.
 @param[in] x Input value.
 @param[in] y Operand y.
 @return Nonzero if true, zero if false.
 @details Use caller-owned initialized objects. Keep writable storage distinct.
 @code{.c}
 int result = libis_cle_cc(x, y);
 @endcode
 @see libis_cis_number(), libis_le_rr()
 @else
 @brief 条件判定 `libis_cis_number(x)&&libis_cis_number(y)&&libis_le_rr(C_R(x),C_R(y))&&libis_le_rr(C_I(x),C_I(y))`。
 @param[in] x 入力値。
 @param[in] y 被演算数 y。
 @return 真なら非ゼロ、偽なら 0。
 @details 呼出側所有の初期化済み領域を使い、書き込み先は他の領域と分ける。
 @code{.c}
 int result = libis_cle_cc(x, y);
 @endcode
 @see libis_cis_number(), libis_le_rr()
 @endif
 */
int libis_cle_cc(cmulti *x, cmulti *y){ return libis_cis_number(x) && libis_cis_number(y) && libis_le_rr(C_R(x),C_R(y)) && libis_le_rr(C_I(x),C_I(y)); }

/** @} */

//EOF
