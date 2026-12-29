/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_svec.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_cvec.h"
#include"is_rvec.h"
#include"is_zvec.h"
#include"is_dvec.h"
#include"is_ivec.h"
#include"is_func.h"


#include "libis_storage.h"

/**
 @file  cvec.c
 @brief 多倍長精度複素数型cmultiのベクトルに関する関数の定義.
 @details cmulti型の関数に関する定義は @ref cmulti.c を参照のこと.
          cmulti型の行列の関数に関する定義は @ref cmat.c を参照のこと.
 */

/////////////////////////////////////////////////////

#define FR(F)     (func_retain(F))

/////////////////////////////////////////////////////

#define FILE_NAME_LENGTH_MAX 100000

/////////////////////////////////////////////////////

/** @name cmulti型のベクトルの初期化に関する関数 */
/** @{ */

/**
 @if en
 @brief Allocate element storage.
 @param[in] n Dimension n.
 @return Owned storage. Check for NULL and release with cvec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Failure path: LIBIS_FAIL. Return expressions include `x`.
 @code{.c}
 cmulti ** result = cvec_allocate(n);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief 要素領域を確保。
 @param[in] n 寸法 n。
 @return 呼出側所有。NULL を確認し、cvec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `x`。
 @code{.c}
 cmulti ** result = cvec_allocate(n);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
cmulti **cvec_allocate(int n)
{
  cmulti **x=libis_try_complexes(n,mpfr_get_default_prec(),NULL,NULL);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate element storage.
 @param[in] n Dimension n.
 @param[in] prec Valid significand precision in bits.
 @return Owned storage. Check for NULL and release with cvec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Failure path: LIBIS_FAIL. Return expressions include `x`.
 @details The precision of each allocated entry is prec bits.
 @code{.c}
 cmulti ** result = cvec_allocate_prec(n, prec);
 @endcode
 @see cvec.c
 @else
 @brief 要素領域を確保。
 @param[in] n 寸法 n。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側所有。NULL を確認し、cvec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `x`。
 @details 各要素の確保時の精度は prec ビット。
 @code{.c}
 cmulti ** result = cvec_allocate_prec(n, prec);
 @endcode
 @see cvec.c
 @endif
 */
cmulti **cvec_allocate_prec(int n, int prec)
{
  cmulti **x=libis_try_complexes(n,prec,NULL,NULL);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Dimension n.
 @param[in] y Input y.
 @return Owned storage. Check for NULL and release with cvec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Failure path: LIBIS_FAIL. Return expressions include `x`.
 @code{.c}
 cmulti ** result = cvec_allocate_clone_cvec(n, y);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief 独立した複製を確保。
 @param[in] n 寸法 n。
 @param[in] y 入力 y。
 @return 呼出側所有。NULL を確認し、cvec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `x`。
 @code{.c}
 cmulti ** result = cvec_allocate_clone_cvec(n, y);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
cmulti **cvec_allocate_clone_cvec(int n, cmulti **y)
{
  if(n && !y) LIBIS_FAIL();
  cmulti **x=libis_try_complexes(n,mpfr_get_default_prec(),y,NULL);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Dimension n.
 @param[in] y Input y.
 @return Owned storage. Check for NULL and release with cvec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Failure path: LIBIS_FAIL. Return expressions include `x`.
 @code{.c}
 cmulti ** result = cvec_allocate_clone_rvec(n, y);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief 独立した複製を確保。
 @param[in] n 寸法 n。
 @param[in] y 入力 y。
 @return 呼出側所有。NULL を確認し、cvec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `x`。
 @code{.c}
 cmulti ** result = cvec_allocate_clone_rvec(n, y);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
cmulti **cvec_allocate_clone_rvec(int n, rmulti **y)
{
  if(n && !y) LIBIS_FAIL();
  cmulti **x=libis_try_complexes(n,mpfr_get_default_prec(),NULL,y);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Release the allocation.
 @param[in] n Dimension n.
 @param[in] x Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation and its original dimensions where required. No rounding. Return expressions include `NULL`, `x`.
 @code{.c}
 cmulti ** result = cvec_free(n, x);
 @endcode
 @see cmfree()
 @else
 @brief 確保した領域を解放。
 @param[in] n 寸法 n。
 @param[in] x 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保時のポインタと、必要に応じて確保時の寸法を渡す。丸めなし。 戻り式の例は `NULL`, `x`。
 @code{.c}
 cmulti ** result = cvec_free(n, x);
 @endcode
 @see cmfree()
 @endif
 */
cmulti **cvec_free(int n, cmulti **x)
{
  int i;
  if(x==NULL) return NULL;
  for(i=0; i<n; i++){ x[i]=cmfree(x[i]); }
  free(x);
  x=NULL;
  return x;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cround(x[i],prec)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] x Initial value and updated result.
 @param[in] prec New precision in bits.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cround().
 @code{.c}
 cvec_round_cvec(n, x, prec);
 @endcode
 @see cround()
 @else
 @brief `0 <= i < n` の各添字で `cround(x[i],prec)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] x 初期値と更新結果。
 @param[in] prec 変更後の精度（ビット）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cround() に従う。
 @code{.c}
 cvec_round_cvec(n, x, prec);
 @endcode
 @see cround()
 @endif
 */
void cvec_round_cvec(int n, cmulti **x, int prec)
{
  int i;
  for(i=0; i<n; i++){ cround(x[i],prec); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cclone_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cclone_c().
 @code{.c}
 cvec_clone_cvec(n, y, x);
 @endcode
 @see cclone_c()
 @else
 @brief `0 <= i < n` の各添字で `cclone_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cclone_c() に従う。
 @code{.c}
 cvec_clone_cvec(n, y, x);
 @endcode
 @see cclone_c()
 @endif
 */
void cvec_clone_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cclone_c(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cclone_c(y[i],x[I[i]])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] I Valid zero-based indices.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cclone_c().
 @code{.c}
 cvec_clone_cvec_index(n, y, x, I);
 @endcode
 @see cclone_c()
 @else
 @brief `0 <= i < n` の各添字で `cclone_c(y[i],x[I[i]])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] I 範囲内の添字列（0 始まり）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cclone_c() に従う。
 @code{.c}
 cvec_clone_cvec_index(n, y, x, I);
 @endcode
 @see cclone_c()
 @endif
 */
void cvec_clone_cvec_index(int n, cmulti **y, cmulti **x, int *I)
{
  int i;
  for(i=0; i<n; i++){ cclone_c(y[i],x[I[i]]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cclone_c(y[I[i]],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] I Valid zero-based indices.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cclone_c().
 @code{.c}
 cvec_index_clone_cvec(n, y, I, x);
 @endcode
 @see cclone_c()
 @else
 @brief `0 <= i < n` の各添字で `cclone_c(y[I[i]],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cclone_c() に従う。
 @code{.c}
 cvec_index_clone_cvec(n, y, I, x);
 @endcode
 @see cclone_c()
 @endif
 */
void cvec_index_clone_cvec(int n, cmulti **y, int *I, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cclone_c(y[I[i]],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cclone_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cclone_r().
 @code{.c}
 cvec_clone_rvec(n, y, x);
 @endcode
 @see cclone_r()
 @else
 @brief `0 <= i < n` の各添字で `cclone_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cclone_r() に従う。
 @code{.c}
 cvec_clone_rvec(n, y, x);
 @endcode
 @see cclone_r()
 @endif
 */
void cvec_clone_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cclone_r(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cclone_rr(y[i],x_r[i],x_i[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x_r Input array indexed in the expression.
 @param[in] x_i Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cclone_rr().
 @code{.c}
 cvec_clone_rvec_rvec(n, y, x_r, x_i);
 @endcode
 @see cclone_rr()
 @else
 @brief `0 <= i < n` の各添字で `cclone_rr(y[i],x_r[i],x_i[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x_r 式中の添字で参照する入力配列。
 @param[in] x_i 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cclone_rr() に従う。
 @code{.c}
 cvec_clone_rvec_rvec(n, y, x_r, x_i);
 @endcode
 @see cclone_rr()
 @endif
 */
void cvec_clone_rvec_rvec(int n, cmulti **y, rmulti **x_r, rmulti **x_i)
{
  int i;
  for(i=0; i<n; i++){ cclone_rr(y[i],x_r[i],x_i[i]); }
}

/**
 @if en
 @brief Exchange. For `0 <= i < n`, evaluate `cswap(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] x Initial value and updated result.
 @param[in,out] y Initial value and updated result.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cswap().
 @code{.c}
 cvec_swap(n, x, y);
 @endcode
 @see cswap()
 @else
 @brief 交換。`0 <= i < n` の各添字で `cswap(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] x 初期値と更新結果。
 @param[in,out] y 初期値と更新結果。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cswap() に従う。
 @code{.c}
 cvec_swap(n, x, y);
 @endcode
 @see cswap()
 @endif
 */
void cvec_swap(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ cswap(x[i],y[i]); }
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型のベクトルのメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=cget_prec(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cget_prec().
 @code{.c}
 cvec_get_prec(n, p, x);
 @endcode
 @see cget_prec()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=cget_prec(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cget_prec() に従う。
 @code{.c}
 cvec_get_prec(n, p, x);
 @endcode
 @see cget_prec()
 @endif
 */
void cvec_get_prec(int n, int *p, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ p[i]=cget_prec(x[i]); }
}

/**
 @if en
 @brief Largest significand precision in bits.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Largest significand precision in bits (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `value`.
 @code{.c}
 int result = cvec_get_prec_max(n, x);
 @endcode
 @see cget_prec()
 @else
 @brief 仮数精度の最大値（ビット）。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 仮数精度の最大値（ビット）（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `value`。
 @code{.c}
 int result = cvec_get_prec_max(n, x);
 @endcode
 @see cget_prec()
 @endif
 */
int cvec_get_prec_max(int n, cmulti **x)
{
  int value,p,i=0;
  value=cget_prec(x[i]);
  for(i=1; i<n; i++){
    p=cget_prec(x[i]);
    if(p>=value){ value=p; }
  }
  return value;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=rget_sgn(C_R(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rget_sgn().
 @code{.c}
 cvec_get_sgn(n, p, x);
 @endcode
 @see rget_sgn()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=rget_sgn(C_R(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rget_sgn() に従う。
 @code{.c}
 cvec_get_sgn(n, p, x);
 @endcode
 @see rget_sgn()
 @endif
 */
void cvec_get_sgn(int n, int *p, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ p[i]=rget_sgn(C_R(x[i])); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=cget_exp(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cget_exp().
 @code{.c}
 cvec_get_exp(n, p, x);
 @endcode
 @see cget_exp()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=cget_exp(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cget_exp() に従う。
 @code{.c}
 cvec_get_exp(n, p, x);
 @endcode
 @see cget_exp()
 @endif
 */
void cvec_get_exp(int n, int *p, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ p[i]=cget_exp(x[i]); }
}

/**
 @if en
 @brief Largest element exponent.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Largest element exponent (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `value`.
 @code{.c}
 int result = cvec_get_exp_max(n, x);
 @endcode
 @see cget_exp()
 @else
 @brief 要素の指数の最大値。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 要素の指数の最大値（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `value`。
 @code{.c}
 int result = cvec_get_exp_max(n, x);
 @endcode
 @see cget_exp()
 @endif
 */
int cvec_get_exp_max(int n, cmulti **x)
{
  int value,p,i=0;
  value=cget_exp(x[i]);
  for(i=1; i<n; i++){
    p=cget_exp(x[i]);
    if(p>=value){ value=p; }
  }
  return value;
}

/**
 @if en
 @brief Test all entries using the scalar number predicate.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Test all entries using the scalar number predicate (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cvec_is_number(n, x);
 @endcode
 @see cis_number()
 @else
 @brief 全要素の数値判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 全要素の数値判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cvec_is_number(n, x);
 @endcode
 @see cis_number()
 @endif
 */
int cvec_is_number(int n, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(!cis_number(x[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Detect NaN.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Detect NaN (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `1`, `0`.
 @code{.c}
 int result = cvec_has_nan(n, x);
 @endcode
 @see cis_nan()
 @else
 @brief NaN を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return NaN を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = cvec_has_nan(n, x);
 @endcode
 @see cis_nan()
 @endif
 */
int cvec_has_nan(int n, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(cis_nan(x[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Find a NaN in x paired with a finite y.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Find a NaN in x paired with a finite y (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `1`, `0`.
 @code{.c}
 int result = cvec_has_nan_finite(n, x, y);
 @endcode
 @see cis_nan(), cis_finite()
 @else
 @brief x が NaN で y が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return x が NaN で y が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = cvec_has_nan_finite(n, x, y);
 @endcode
 @see cis_nan(), cis_finite()
 @endif
 */
int cvec_has_nan_finite(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(cis_nan(x[i]) && cis_finite(y[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Find a NaN in x paired with finite y and z.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @param[in] z Input z.
 @return Find a NaN in x paired with finite y and z (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `1`, `0`.
 @code{.c}
 int result = cvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see cis_nan(), cis_finite()
 @else
 @brief x が NaN で y と z が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @param[in] z 入力 z。
 @return x が NaN で y と z が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = cvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see cis_nan(), cis_finite()
 @endif
 */
int cvec_has_nan_finite_finite(int n, cmulti **x, cmulti **y, cmulti **z)
{
  int i;
  for(i=0; i<n; i++){ if(cis_nan(x[i]) && cis_finite(y[i]) && cis_finite(z[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Check real-valued entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Check real-valued entries (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cvec_is_real(n, x);
 @endcode
 @see cis_real()
 @else
 @brief 実数値の判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 実数値の判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cvec_is_real(n, x);
 @endcode
 @see cis_real()
 @endif
 */
int cvec_is_real(int n, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(!cis_real(x[i])){ return 0; } }
  return 1;
}

/** @} */

/////////////////////////////////////////////////////

/** @name cmulti型のベクトルの入出力に関する関数 */
/** @{ */

/**
 @if en
 @brief Print formatted entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] name Display label.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_print(n, x, name, format, digits);
 @endcode
 @see svec_allocate(), cvec_get_svec(), svec_print(), svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_print(n, x, name, format, digits);
 @endcode
 @see svec_allocate(), cvec_get_svec(), svec_print(), svec_free()
 @endif
 */
void cvec_print(int n, cmulti **x, char *name, char format, int digits)
{
  char **s=NULL;
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=svec_allocate(n);
  cvec_get_svec(n,s,x,format,digits);
  svec_print(n,s,name);
  s=svec_free(n,s);
}

/**
 @if en
 @brief Print element precisions.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] name Display label.
 @param[in] f Input f.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_print_prec(n, x, name, f, digits);
 @endcode
 @see mpfr_printf(), rget_prec()
 @else
 @brief 要素精度を表示。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。
 @param[in] f 入力 f。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_print_prec(n, x, name, f, digits);
 @endcode
 @see mpfr_printf(), rget_prec()
 @endif
 */
void cvec_print_prec(int n, cmulti **x, char *name, char *f, int digits)
{
  int i,k;
  char format[128];
  if(STR_EQ(f,"f") || STR_EQ(f,"F")){ k=3; }
  else if((strcmp(f,"e")==0) || (strcmp(f,"E")==0)){ k=8; }
  else{ k=3; }
  LIBIS_FORMAT(format,"%%%d.%dR%s %%%d.%dR%s [%%d] [%%d]\n",digits+k,digits,f,digits+k,digits,f);
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  if(name!=NULL){ printf("%s\n",name); }
  if(x==NULL) return;
  for(i=0; i<n; i++){
    mpfr_printf(format,C_R(x[i]),C_I(x[i]),rget_prec(C_R(x[i])),rget_prec(C_I(x[i])));
  }
}

/**
 @if en
 @brief Print exponents.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] name Display label.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_print_exp(n, x, name);
 @endcode
 @see ris_zero(), mpfr_printf(), rget_exp()
 @else
 @brief 指数を表示。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_print_exp(n, x, name);
 @endcode
 @see ris_zero(), mpfr_printf(), rget_exp()
 @endif
 */
void cvec_print_exp(int n, cmulti **x, char *name)
{
  int i;
  if(x==NULL){
    printf("%s=NULL\n",name);
    return;
  }
  printf("%s\n",name);
  for(i=0; i<n; i++){
    if(ris_zero(C_R(x[i]))){
      mpfr_printf("-Inf ");
    }else{
      mpfr_printf("%4d ",rget_exp(C_R(x[i])));
    }
    if(ris_zero(C_I(x[i]))){
      mpfr_printf("-Inf\n");
    }else{
      mpfr_printf("%4d\n",rget_exp(C_I(x[i])));
    }
  }
}


/**
 @if en
 @brief Save text data.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] digits Digit count.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 cvec_save(n, x, offset, digits, "%s", "data.bin");
 @endcode
 @see mpfr_fprintf()
 @else
 @brief テキスト形式で保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] digits 桁数。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cvec_save(n, x, offset, digits, "%s", "data.bin");
 @endcode
 @see mpfr_fprintf()
 @endif
 */
void cvec_save(int n, cmulti **x, int offset, int digits, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  char format[128];
  // file name
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); }
  // write
  LIBIS_FORMAT(format,"%%d %%+.%dRe %%+.%dRe\n",digits,digits);
  for(i=0;i<n;i++){ if(mpfr_fprintf(fid,format,i+offset,C_R(x[i]),C_I(x[i]))<0){ ERROR_AT; LIBIS_FAIL(); } }
  // close
  fclose(fid);
}

/**
 @if en
 @brief Save text data.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] digits Digit count.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 cvec_save_cplane(n, x, digits, "%s", "data.bin");
 @endcode
 @see mpfr_fprintf()
 @else
 @brief テキスト形式で保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] digits 桁数。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cvec_save_cplane(n, x, digits, "%s", "data.bin");
 @endcode
 @see mpfr_fprintf()
 @endif
 */
void cvec_save_cplane(int n, cmulti **x, int digits, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  char format[128];
  // file name
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); }
  // write
  LIBIS_FORMAT(format,"%%+.%dRe %%+.%dRe\n",digits,digits);
  for(i=0;i<n;i++){ if(mpfr_fprintf(fid,format,C_R(x[i]),C_I(x[i]))<0){ ERROR_AT; LIBIS_FAIL(); } }
  // close
  fclose(fid);
}

/**
 @if en
 @brief Read text data into existing storage.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 cvec_load(n, x, "%s", "data.bin");
 @endcode
 @see cset_s()
 @else
 @brief 既存領域へテキストデータを読込。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cvec_load(n, x, "%s", "data.bin");
 @endcode
 @see cset_s()
 @endif
 */
void cvec_load(int n, cmulti **x, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  char str[100000];
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"r"))==0){ ERROR_EXIT("Cant't open file: %s\n",fname); }
  // real
  for(i=0;i<n;i++){
    if(fgets(str,100000,fid)==NULL){ ERROR_EXIT("Error in cvec_read(), fscanf(), fname=%s\n",fname); }
    cset_s(x[i],str);
  }
  // close
  fclose(fid);
  fprintf(stderr,"loaded: %s\n",fname);
}

/**
 @if en
 @brief Save binary data.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 cvec_bin_save(n, x, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @else
 @brief バイナリ形式で保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cvec_bin_save(n, x, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void cvec_bin_save(int n, cmulti **x, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  if(libis_binary_save(path,'c',0,n,1,x,n)) LIBIS_FAIL();
}

/**
 @if en
 @brief Allocate and load binary data.
 @param[out] n Dimension read from file.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return Owned storage. Check for NULL and release with cvec_free().
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. Precision comes from prec, the cloned entries or the allocation default as applicable. Failure path: LIBIS_FAIL. Return expressions include `out`.
 @code{.c}
 cmulti ** result = cvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、cvec_free() で解放する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 精度は指定値、複製元の要素、または確保時の既定値に従う。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `out`。
 @code{.c}
 cmulti ** result = cvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
cmulti **cvec_bin_load(int *n, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  int cols;
  void *out;
  if(libis_binary_load(path,'c',0,n,&cols,&out)==2) LIBIS_FAIL();
  return out;
}

/** @} */

/////////////////////////////////////////////////////

/** @name cmulti型のベクトルの値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_nan(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_nan().
 @code{.c}
 cvec_set_nan(n, x);
 @endcode
 @see cset_nan()
 @else
 @brief `0 <= i < n` の各添字で `cset_nan(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_nan() に従う。
 @code{.c}
 cvec_set_nan(n, x);
 @endcode
 @see cset_nan()
 @endif
 */
void cvec_set_nan(int n, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cset_nan(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_inf(x[i],rsgn,isgn)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] rsgn Shared across iterations.
 @param[in] isgn Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_inf().
 @code{.c}
 cvec_set_inf(n, x, rsgn, isgn);
 @endcode
 @see cset_inf()
 @else
 @brief `0 <= i < n` の各添字で `cset_inf(x[i],rsgn,isgn)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] rsgn 全反復で共通の入力。
 @param[in] isgn 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_inf() に従う。
 @code{.c}
 cvec_set_inf(n, x, rsgn, isgn);
 @endcode
 @see cset_inf()
 @endif
 */
void cvec_set_inf(int n, cmulti **x, int rsgn, int isgn)
{
  int i;
  for(i=0; i<n; i++){ cset_inf(x[i],rsgn,isgn); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_s(x[i],str[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] str Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_s().
 @code{.c}
 cvec_set_svec(n, x, str);
 @endcode
 @see cset_s()
 @else
 @brief `0 <= i < n` の各添字で `cset_s(x[i],str[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] str 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_s() に従う。
 @code{.c}
 cvec_set_svec(n, x, str);
 @endcode
 @see cset_s()
 @endif
 */
void cvec_set_svec(int n, cmulti **x, char **str)
{
  int i;
  for(i=0; i<n; i++){ cset_s(x[i],str[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_c().
 @code{.c}
 cvec_set_cvec(n, y, x);
 @endcode
 @see cset_c()
 @else
 @brief `0 <= i < n` の各添字で `cset_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_c() に従う。
 @code{.c}
 cvec_set_cvec(n, y, x);
 @endcode
 @see cset_c()
 @endif
 */
void cvec_set_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cset_c(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_z(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_z().
 @code{.c}
 cvec_set_zvec(n, y, x);
 @endcode
 @see cset_z()
 @else
 @brief `0 <= i < n` の各添字で `cset_z(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_z() に従う。
 @code{.c}
 cvec_set_zvec(n, y, x);
 @endcode
 @see cset_z()
 @endif
 */
void cvec_set_zvec(int n, cmulti **y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ cset_z(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_d(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_d().
 @code{.c}
 cvec_set_dvec(n, y, x);
 @endcode
 @see cset_d()
 @else
 @brief `0 <= i < n` の各添字で `cset_d(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_d() に従う。
 @code{.c}
 cvec_set_dvec(n, y, x);
 @endcode
 @see cset_d()
 @endif
 */
void cvec_set_dvec(int n, cmulti **y, double *x)
{
  int i;
  for(i=0; i<n; i++){ cset_d(y[i],x[i]); }
}

// y=x
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=rget_d(C_R(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rget_d().
 @code{.c}
 dvec_set_cvec(n, y, x);
 @endcode
 @see rget_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=rget_d(C_R(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rget_d() に従う。
 @code{.c}
 dvec_set_cvec(n, y, x);
 @endcode
 @see rget_d()
 @endif
 */
void dvec_set_cvec(int n, double *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=rget_d(C_R(x[i])); }
}

// y=x
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=cget_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cget_z().
 @code{.c}
 zvec_set_cvec(n, y, x);
 @endcode
 @see cget_z()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=cget_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cget_z() に従う。
 @code{.c}
 zvec_set_cvec(n, y, x);
 @endcode
 @see cget_z()
 @endif
 */
void zvec_set_cvec(int n, dcomplex *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=cget_z(x[i]); }
}


/**
 @if en
 @brief For `0 <= i < n`, evaluate `rset_r(y[i],C_R(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_r().
 @code{.c}
 rvec_set_cvec(n, y, x);
 @endcode
 @see rset_r()
 @else
 @brief `0 <= i < n` の各添字で `rset_r(y[i],C_R(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_r() に従う。
 @code{.c}
 rvec_set_cvec(n, y, x);
 @endcode
 @see rset_r()
 @endif
 */
void rvec_set_cvec(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rset_r(y[i],C_R(x[i])); }
}


/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_r().
 @code{.c}
 cvec_set_rvec(n, y, x);
 @endcode
 @see cset_r()
 @else
 @brief `0 <= i < n` の各添字で `cset_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_r() に従う。
 @code{.c}
 cvec_set_rvec(n, y, x);
 @endcode
 @see cset_r()
 @endif
 */
void cvec_set_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cset_r(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_dd(y[i],x_r[i],x_i[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x_r Input array indexed in the expression.
 @param[in] x_i Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_dd().
 @code{.c}
 cvec_set_dvec_dvec(n, y, x_r, x_i);
 @endcode
 @see cset_dd()
 @else
 @brief `0 <= i < n` の各添字で `cset_dd(y[i],x_r[i],x_i[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x_r 式中の添字で参照する入力配列。
 @param[in] x_i 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_dd() に従う。
 @code{.c}
 cvec_set_dvec_dvec(n, y, x_r, x_i);
 @endcode
 @see cset_dd()
 @endif
 */
void cvec_set_dvec_dvec(int n, cmulti **y, double *x_r, double *x_i)
{
  int i;
  for(i=0; i<n; i++){ cset_dd(y[i],x_r[i],x_i[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_z(x[i],a)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_z().
 @code{.c}
 cvec_set_all_z(n, x, a);
 @endcode
 @see cset_z()
 @else
 @brief `0 <= i < n` の各添字で `cset_z(x[i],a)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_z() に従う。
 @code{.c}
 cvec_set_all_z(n, x, a);
 @endcode
 @see cset_z()
 @endif
 */
void cvec_set_all_z(int n, cmulti **x, dcomplex a)
{
  int i;
  for(i=0; i<n; i++){ cset_z(x[i],a); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_d(x[i],a)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_d().
 @code{.c}
 cvec_set_all_d(n, x, a);
 @endcode
 @see cset_d()
 @else
 @brief `0 <= i < n` の各添字で `cset_d(x[i],a)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_d() に従う。
 @code{.c}
 cvec_set_all_d(n, x, a);
 @endcode
 @see cset_d()
 @endif
 */
void cvec_set_all_d(int n, cmulti **x, double a)
{
  int i;
  for(i=0; i<n; i++){ cset_d(x[i],a); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_dd(x[i],a_r,a_i)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a_r Shared across iterations.
 @param[in] a_i Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_dd().
 @code{.c}
 cvec_set_all_dd(n, x, a_r, a_i);
 @endcode
 @see cset_dd()
 @else
 @brief `0 <= i < n` の各添字で `cset_dd(x[i],a_r,a_i)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a_r 全反復で共通の入力。
 @param[in] a_i 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_dd() に従う。
 @code{.c}
 cvec_set_all_dd(n, x, a_r, a_i);
 @endcode
 @see cset_dd()
 @endif
 */
void cvec_set_all_dd(int n, cmulti **x, double a_r, double a_i)
{
  int i;
  for(i=0; i<n; i++){ cset_dd(x[i],a_r,a_i); }
}

/**
 @if en
 @brief Fill with zeros.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_set_zeros(n, x);
 @endcode
 @see cvec_set_all_d()
 @else
 @brief ゼロで埋める。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_set_zeros(n, x);
 @endcode
 @see cvec_set_all_d()
 @endif
 */
void cvec_set_zeros(int n, cmulti **x)
{
  cvec_set_all_d(n,x,0);
}

/**
 @if en
 @brief Fill with ones.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_set_ones(n, x);
 @endcode
 @see cvec_set_all_d()
 @else
 @brief 1 で埋める。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_set_ones(n, x);
 @endcode
 @see cvec_set_all_d()
 @endif
 */
void cvec_set_ones(int n, cmulti **x)
{
  cvec_set_all_d(n,x,1);
}

/**
 @if en
 @brief Set coordinate vector e_k.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] k Zero-based position, 0 ≤ k < n.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_set_unit(n, x, k);
 @endcode
 @see cvec_set_zeros(), cset_d()
 @else
 @brief 第 k 基本ベクトルを設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] k 1 を置く位置。0 ≤ k < n。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_set_unit(n, x, k);
 @endcode
 @see cvec_set_zeros(), cset_d()
 @endif
 */
void cvec_set_unit(int n, cmulti **x, int k)
{
  cvec_set_zeros(n,x);
  cset_d(x[k],1);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_d(x[i],i)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_d().
 @code{.c}
 cvec_set_grid(n, x);
 @endcode
 @see cset_d()
 @else
 @brief `0 <= i < n` の各添字で `cset_d(x[i],i)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_d() に従う。
 @code{.c}
 cvec_set_grid(n, x);
 @endcode
 @see cset_d()
 @endif
 */
void cvec_set_grid(int n, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cset_d(x[i],i); }
}

/**
 @if en
 @brief Generate pseudorandom entries with scale a and offset b.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] a Input a.
 @param[in] b Input b.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_set_rand(n, x, a, b);
 @endcode
 @see cset_rand(), cmul_cd(), cadd_cz()
 @else
 @brief 倍率 a、オフセット b で疑似乱数を設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_set_rand(n, x, a, b);
 @endcode
 @see cset_rand(), cmul_cd(), cadd_cz()
 @endif
 */
void cvec_set_rand(int n, cmulti **x, double a, double b)
{
  dcomplex bz;
  Z_SET(bz,b,b);
  int i;
  for(i=0; i<n; i++){
    cset_rand(x[i]);
    cmul_cd(x[i],x[i],a);
    cadd_cz(x[i],x[i],bz);
  }
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型のベクトルの型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=cget_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cget_z().
 @code{.c}
 cvec_get_zvec(n, y, x);
 @endcode
 @see cget_z()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=cget_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cget_z() に従う。
 @code{.c}
 cvec_get_zvec(n, y, x);
 @endcode
 @see cget_z()
 @endif
 */
void cvec_get_zvec(int n, dcomplex *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=cget_z(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=cget_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cget_d().
 @code{.c}
 cvec_get_dvec(n, y, x);
 @endcode
 @see cget_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=cget_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cget_d() に従う。
 @code{.c}
 cvec_get_dvec(n, y, x);
 @endcode
 @see cget_d()
 @endif
 */
void cvec_get_dvec(int n, double *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=cget_d(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=cget_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cget_d().
 @code{.c}
 cvec_get_ivec(n, y, x);
 @endcode
 @see cget_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=cget_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cget_d() に従う。
 @code{.c}
 cvec_get_ivec(n, y, x);
 @endcode
 @see cget_d()
 @endif
 */
void cvec_get_ivec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=cget_d(x[i]); }
}

/**
 @if en
 @brief Format entries as strings.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 cvec_get_svec(n, y, x, format, digits);
 @endcode
 @see char_renew()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 cvec_get_svec(n, y, x, format, digits);
 @endcode
 @see char_renew()
 @endif
 */
void cvec_get_svec(int n, char **y, cmulti **x, char format, int digits)
{
  char f[1024],buf[1<<13];
  int i;
//  sprintf(f,"%%-.%dR%c%%+.%dR%ci",digits,format,digits,format);
  if(format=='e'){ LIBIS_FORMAT(f,"(%%+.%dRe, %%+.%dRe)",digits,digits); }
  else           { LIBIS_FORMAT(f,"%%-.%dR%c%%+.%dR%ci",digits,format,digits,format); }
	  for(i=0; i<n; i++){
    LIBIS_MPFR_FORMAT(buf,f,C_R(x[i]),C_I(x[i]));
    y[i]=char_renew(y[i],buf,NULL);
  }
}

/** @} */

////////////////////////////////////////////////////////////////////

/** @name cmulti型のベクトルの要素の配置に関する関数 */
/** @{ */

/**
 @if en
 @brief Reverse the element order in place.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_reverse(n, x);
 @endcode
 @see cswap()
 @else
 @brief 要素順を反転。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_reverse(n, x);
 @endcode
 @see cswap()
 @endif
 */
void cvec_reverse(int n, cmulti **x)
{
  int i;
  for(i=0; i<n/2; i++){
    cswap(x[i],x[n-i-1]);
  }
}

/**
 @if en
 @brief Exchange entries at two indices.
 @param[in,out] x Initial data and updated result.
 @param[in] i Zero-based index.
 @param[in] j Second zero-based index.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_swap_at(x, i, j);
 @endcode
 @see cswap()
 @else
 @brief 指定した二つの要素を交換。
 @param[in,out] x 初期値と更新後の値。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_swap_at(x, i, j);
 @endcode
 @see cswap()
 @endif
 */
void cvec_swap_at(cmulti **x, int i, int j)
{
  cswap(x[i],x[j]);
}

/**
 @if en
 @brief Permute entries using I.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_swap_index(n, x, I);
 @endcode
 @see cvec_allocate_prec(), cswap(), cvec_swap(), cvec_free()
 @else
 @brief I に従って要素を並べ替え。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_swap_index(n, x, I);
 @endcode
 @see cvec_allocate_prec(), cswap(), cvec_swap(), cvec_free()
 @endif
 */
void cvec_swap_index(int n, cmulti **x, const int *I)
{
  int i;
  cmulti **y=NULL;
  y=cvec_allocate_prec(n,53);
  for(i=0; i<n; i++){ cswap(y[i],x[I[i]]); }
  cvec_swap(n,x,y);
  y=cvec_free(n,y);
}

/**
 @if en
 @brief Sort entries in place.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_sort(n, x, I);
 @endcode
 @see ivec_set_grid(), cvec_quick_sort()
 @else
 @brief 要素をその場で整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_sort(n, x, I);
 @endcode
 @see ivec_set_grid(), cvec_quick_sort()
 @endif
 */
void cvec_sort(int n, cmulti **x, int *I)
{
  if(I!=NULL){ ivec_set_grid(n,I); }
  cvec_quick_sort(n,x,I,0,n-1);
}

/**
 @if en
 @brief Partition and sort the range left through right.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @param[in] left Left limit.
 @param[in] right Right limit.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_quick_sort(n, x, I, left, right);
 @endcode
 @see cswap(), ivec_swap_at(), lt_cc()
 @else
 @brief left から right の範囲を分割して整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @param[in] left 左端。
 @param[in] right 右端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_quick_sort(n, x, I, left, right);
 @endcode
 @see cswap(), ivec_swap_at(), lt_cc()
 @endif
 */
void cvec_quick_sort(int n, cmulti **x, int *I, int left, int right)
{
  int i,last;
  if(left>=right) return;
  cswap(x[left],x[(left+right)/2]);
  if(I!=NULL) ivec_swap_at(I,left,(left+right)/2);
  last=left;
  for(i=left+1; i<=right; i++){
    if(lt_cc(x[i],x[left])){
      ++last;
      cswap(x[last],x[i]);
      if(I!=NULL) ivec_swap_at(I,last,i);      
    }
  }
  cswap(x[left],x[last]);
  if(I!=NULL) ivec_swap_at(I,left,last);
  cvec_quick_sort(n,x,I,left,last-1);
  cvec_quick_sort(n,x,I,last+1,right);
}

/**
 @if en
 @brief Return the sorting permutation in I.
 @param[out] I Result storage for I.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_sort_index(I, n, X);
 @endcode
 @see cvec_allocate_clone_cvec(), cvec_sort(), cvec_free()
 @else
 @brief 整列順の添字を I に格納。
 @param[out] I 結果 I の格納先。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_sort_index(I, n, X);
 @endcode
 @see cvec_allocate_clone_cvec(), cvec_sort(), cvec_free()
 @endif
 */
void cvec_sort_index(int *I, int n, cmulti **X)
{
  cmulti **Y=NULL;
  Y=cvec_allocate_clone_cvec(n,X);
  cvec_sort(n,Y,I);
  Y=cvec_free(n,Y);
}


/** @} */

///////////////////////////////////////////////////////////////////////

/** @name cmulti型のベクトルの数学関数に関する関数 */
/** @{ */

/**
 @if en
 @brief Copy entries from the source.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_copy_cvec(n, y, x);
 @endcode
 @see cset_c()
 @else
 @brief 入力から各要素をコピー。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_copy_cvec(n, y, x);
 @endcode
 @see cset_c()
 @endif
 */
void cvec_copy_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  if(y==x){ return; }
  for(i=0; i<n; i++){ cset_c(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_rr(y[i],x_r[i],x_i[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x_r Input array indexed in the expression.
 @param[in] x_i Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_rr().
 @code{.c}
 cvec_set_rvec_rvec(n, y, x_r, x_i);
 @endcode
 @see cset_rr()
 @else
 @brief `0 <= i < n` の各添字で `cset_rr(y[i],x_r[i],x_i[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x_r 式中の添字で参照する入力配列。
 @param[in] x_i 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_rr() に従う。
 @code{.c}
 cvec_set_rvec_rvec(n, y, x_r, x_i);
 @endcode
 @see cset_rr()
 @endif
 */
void cvec_set_rvec_rvec(int n, cmulti **y, rmulti **x_r, rmulti **x_i)
{
  int i;
  for(i=0; i<n; i++){ cset_rr(y[i],x_r[i],x_i[i]); }
}

/**
 @if en
 @brief Copy from the indexed source.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_copy_cvec_index(n, y, x, I);
 @endcode
 @see cvec_swap_index(), cset_c()
 @else
 @brief 添字で指定した入力から複製。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_copy_cvec_index(n, y, x, I);
 @endcode
 @see cvec_swap_index(), cset_c()
 @endif
 */
void cvec_copy_cvec_index(int n, cmulti **y, cmulti **x, int *I)
{
  int i;
  if(y==x){ cvec_swap_index(n,x,I); return; }
  for(i=0; i<n; i++){ cset_c(y[i],x[I[i]]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_c(y[I[i]],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] I Valid zero-based indices.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_c().
 @code{.c}
 cvec_index_copy_cvec(n, y, I, x);
 @endcode
 @see cset_c()
 @else
 @brief `0 <= i < n` の各添字で `cset_c(y[I[i]],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_c() に従う。
 @code{.c}
 cvec_index_copy_cvec(n, y, I, x);
 @endcode
 @see cset_c()
 @endif
 */
void cvec_index_copy_cvec(int n, cmulti **y, int *I, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cset_c(y[I[i]],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cset_r(y[I[i]],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] I Valid zero-based indices.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cset_r().
 @code{.c}
 cvec_index_copy_rvec(n, y, I, x);
 @endcode
 @see cset_r()
 @else
 @brief `0 <= i < n` の各添字で `cset_r(y[I[i]],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cset_r() に従う。
 @code{.c}
 cvec_index_copy_rvec(n, y, I, x);
 @endcode
 @see cset_r()
 @endif
 */
void cvec_index_copy_rvec(int n, cmulti **y, int *I, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cset_r(y[I[i]],x[i]); }
}

/**
 @if en
 @brief Real part. For `0 <= i < n`, evaluate `rset_r(y[i],C_R(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_r().
 @code{.c}
 rvec_real_cvec(n, y, x);
 @endcode
 @see rset_r()
 @else
 @brief 実部。`0 <= i < n` の各添字で `rset_r(y[i],C_R(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_r() に従う。
 @code{.c}
 rvec_real_cvec(n, y, x);
 @endcode
 @see rset_r()
 @endif
 */
void rvec_real_cvec(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rset_r(y[i],C_R(x[i])); }
}

/**
 @if en
 @brief Real part. For `0 <= i < n`, evaluate `rclone_r(y[i],C_R(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rclone_r().
 @code{.c}
 rvec_real_cvec_clone(n, y, x);
 @endcode
 @see rclone_r()
 @else
 @brief 実部。`0 <= i < n` の各添字で `rclone_r(y[i],C_R(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rclone_r() に従う。
 @code{.c}
 rvec_real_cvec_clone(n, y, x);
 @endcode
 @see rclone_r()
 @endif
 */
void rvec_real_cvec_clone(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rclone_r(y[i],C_R(x[i])); }
}

/**
 @if en
 @brief Imaginary part. For `0 <= i < n`, evaluate `rset_r(y[i],C_I(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_r().
 @code{.c}
 rvec_imag_cvec(n, y, x);
 @endcode
 @see rset_r()
 @else
 @brief 虚部。`0 <= i < n` の各添字で `rset_r(y[i],C_I(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_r() に従う。
 @code{.c}
 rvec_imag_cvec(n, y, x);
 @endcode
 @see rset_r()
 @endif
 */
void rvec_imag_cvec(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rset_r(y[i],C_I(x[i])); }
}

/**
 @if en
 @brief Imaginary part. For `0 <= i < n`, evaluate `rclone_r(y[i],C_I(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rclone_r().
 @code{.c}
 rvec_imag_cvec_clone(n, y, x);
 @endcode
 @see rclone_r()
 @else
 @brief 虚部。`0 <= i < n` の各添字で `rclone_r(y[i],C_I(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rclone_r() に従う。
 @code{.c}
 rvec_imag_cvec_clone(n, y, x);
 @endcode
 @see rclone_r()
 @endif
 */
void rvec_imag_cvec_clone(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rclone_r(y[i],C_I(x[i])); }
}

/**
 @if en
 @brief Complex conjugation. For `0 <= i < n`, evaluate `cconj_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cconj_c().
 @code{.c}
 cvec_conj_cvec(n, y, x);
 @endcode
 @see cconj_c()
 @else
 @brief 複素共役。`0 <= i < n` の各添字で `cconj_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cconj_c() に従う。
 @code{.c}
 cvec_conj_cvec(n, y, x);
 @endcode
 @see cconj_c()
 @endif
 */
void cvec_conj_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cconj_c(y[i],x[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_2exp(y[i],x[i],pr,pi)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] pr Shared across iterations.
 @param[in] pi Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_2exp().
 @code{.c}
 cvec_mul_2exp_cvec(n, y, x, pr, pi);
 @endcode
 @see cmul_2exp()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_2exp(y[i],x[i],pr,pi)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] pr 全反復で共通の入力。
 @param[in] pi 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_2exp() に従う。
 @code{.c}
 cvec_mul_2exp_cvec(n, y, x, pr, pi);
 @endcode
 @see cmul_2exp()
 @endif
 */
void cvec_mul_2exp_cvec(int n, cmulti **y, cmulti **x, int pr, int pi)
{
  int i;
  for(i=0; i<n; i++){ cmul_2exp(y[i],x[i],pr,pi); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_2exp(y[i],x[i],pr,pi)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] pr Shared across iterations.
 @param[in] pi Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_2exp().
 @code{.c}
 cvec_div_2exp_cvec(n, y, x, pr, pi);
 @endcode
 @see cdiv_2exp()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_2exp(y[i],x[i],pr,pi)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] pr 全反復で共通の入力。
 @param[in] pi 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_2exp() に従う。
 @code{.c}
 cvec_div_2exp_cvec(n, y, x, pr, pi);
 @endcode
 @see cdiv_2exp()
 @endif
 */
void cvec_div_2exp_cvec(int n, cmulti **y, cmulti **x, int pr, int pi)
{
  int i;
  for(i=0; i<n; i++){ cdiv_2exp(y[i],x[i],pr,pi); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cintfloor_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cintfloor_c().
 @code{.c}
 cvec_intfloor_cvec(n, y, x);
 @endcode
 @see cintfloor_c()
 @else
 @brief `0 <= i < n` の各添字で `cintfloor_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cintfloor_c() に従う。
 @code{.c}
 cvec_intfloor_cvec(n, y, x);
 @endcode
 @see cintfloor_c()
 @endif
 */
void cvec_intfloor_cvec(int n, cmulti **y, cmulti **x){ int i; for(i=0; i<n; i++){ cintfloor_c(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `cintceil_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cintceil_c().
 @code{.c}
 cvec_intceil_cvec(n, y, x);
 @endcode
 @see cintceil_c()
 @else
 @brief `0 <= i < n` の各添字で `cintceil_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cintceil_c() に従う。
 @code{.c}
 cvec_intceil_cvec(n, y, x);
 @endcode
 @see cintceil_c()
 @endif
 */
void cvec_intceil_cvec (int n, cmulti **y, cmulti **x){ int i; for(i=0; i<n; i++){ cintceil_c(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `cintround_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cintround_c().
 @code{.c}
 cvec_intround_cvec(n, y, x);
 @endcode
 @see cintround_c()
 @else
 @brief `0 <= i < n` の各添字で `cintround_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cintround_c() に従う。
 @code{.c}
 cvec_intround_cvec(n, y, x);
 @endcode
 @see cintround_c()
 @endif
 */
void cvec_intround_cvec(int n, cmulti **y, cmulti **x){ int i; for(i=0; i<n; i++){ cintround_c(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `cinttrunc_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cinttrunc_c().
 @code{.c}
 cvec_inttrunc_cvec(n, y, x);
 @endcode
 @see cinttrunc_c()
 @else
 @brief `0 <= i < n` の各添字で `cinttrunc_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cinttrunc_c() に従う。
 @code{.c}
 cvec_inttrunc_cvec(n, y, x);
 @endcode
 @see cinttrunc_c()
 @endif
 */
void cvec_inttrunc_cvec(int n, cmulti **y, cmulti **x){ int i; for(i=0; i<n; i++){ cinttrunc_c(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `ctrunc10_c(y[i],x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ctrunc10_c().
 @code{.c}
 cvec_trunc10_cvec(n, y, x, digits);
 @endcode
 @see ctrunc10_c()
 @else
 @brief `0 <= i < n` の各添字で `ctrunc10_c(y[i],x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ctrunc10_c() に従う。
 @code{.c}
 cvec_trunc10_cvec(n, y, x, digits);
 @endcode
 @see ctrunc10_c()
 @endif
 */
void cvec_trunc10_cvec(int n, cmulti **y, cmulti **x, int digits){ int i; for(i=0; i<n; i++){ ctrunc10_c(y[i],x[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `ctrunc2_c(y[i],x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ctrunc2_c().
 @code{.c}
 cvec_trunc2_cvec(n, y, x, digits);
 @endcode
 @see ctrunc2_c()
 @else
 @brief `0 <= i < n` の各添字で `ctrunc2_c(y[i],x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ctrunc2_c() に従う。
 @code{.c}
 cvec_trunc2_cvec(n, y, x, digits);
 @endcode
 @see ctrunc2_c()
 @endif
 */
void cvec_trunc2_cvec (int n, cmulti **y, cmulti **x, int digits){ int i; for(i=0; i<n; i++){ ctrunc2_c (y[i],x[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `ctrunc10_c(y[i],x[i],digits[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ctrunc10_c().
 @code{.c}
 cvec_trunc10_cvec_dvec(n, y, x, digits);
 @endcode
 @see ctrunc10_c()
 @else
 @brief `0 <= i < n` の各添字で `ctrunc10_c(y[i],x[i],digits[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ctrunc10_c() に従う。
 @code{.c}
 cvec_trunc10_cvec_dvec(n, y, x, digits);
 @endcode
 @see ctrunc10_c()
 @endif
 */
void cvec_trunc10_cvec_dvec(int n, cmulti **y, cmulti **x, double *digits){ int i; for(i=0; i<n; i++){ ctrunc10_c(y[i],x[i],digits[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `ctrunc2_c(y[i],x[i],digits[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ctrunc2_c().
 @code{.c}
 cvec_trunc2_cvec_dvec(n, y, x, digits);
 @endcode
 @see ctrunc2_c()
 @else
 @brief `0 <= i < n` の各添字で `ctrunc2_c(y[i],x[i],digits[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ctrunc2_c() に従う。
 @code{.c}
 cvec_trunc2_cvec_dvec(n, y, x, digits);
 @endcode
 @see ctrunc2_c()
 @endif
 */
void cvec_trunc2_cvec_dvec (int n, cmulti **y, cmulti **x, double *digits){ int i; for(i=0; i<n; i++){ ctrunc2_c (y[i],x[i],digits[i]); }}

/**
 @if en
 @brief Negation. For `0 <= i < n`, evaluate `cneg_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cneg_c().
 @code{.c}
 cvec_neg_cvec(n, y, x);
 @endcode
 @see cneg_c()
 @else
 @brief 符号反転。`0 <= i < n` の各添字で `cneg_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cneg_c() に従う。
 @code{.c}
 cvec_neg_cvec(n, y, x);
 @endcode
 @see cneg_c()
 @endif
 */
void cvec_neg_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cneg_c(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cabsc_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cabsc_c().
 @code{.c}
 cvec_absc_cvec(n, y, x);
 @endcode
 @see cabsc_c()
 @else
 @brief `0 <= i < n` の各添字で `cabsc_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cabsc_c() に従う。
 @code{.c}
 cvec_absc_cvec(n, y, x);
 @endcode
 @see cabsc_c()
 @endif
 */
void cvec_absc_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cabsc_c(y[i],x[i]); }
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `csqrt_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csqrt_c().
 @code{.c}
 cvec_sqrt_cvec(n, y, x);
 @endcode
 @see csqrt_c()
 @else
 @brief 平方根。`0 <= i < n` の各添字で `csqrt_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csqrt_c() に従う。
 @code{.c}
 cvec_sqrt_cvec(n, y, x);
 @endcode
 @see csqrt_c()
 @endif
 */
void cvec_sqrt_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ csqrt_c(y[i],x[i]); }
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `csqrt_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csqrt_r().
 @code{.c}
 cvec_sqrt_rvec(n, y, x);
 @endcode
 @see csqrt_r()
 @else
 @brief 平方根。`0 <= i < n` の各添字で `csqrt_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csqrt_r() に従う。
 @code{.c}
 cvec_sqrt_rvec(n, y, x);
 @endcode
 @see csqrt_r()
 @endif
 */
void cvec_sqrt_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ csqrt_r(y[i],x[i]); }
}

/**
 @if en
 @brief Exponential. For `0 <= i < n`, evaluate `cexp_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cexp_c().
 @code{.c}
 cvec_exp_cvec(n, y, x);
 @endcode
 @see cexp_c()
 @else
 @brief 指数関数。`0 <= i < n` の各添字で `cexp_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cexp_c() に従う。
 @code{.c}
 cvec_exp_cvec(n, y, x);
 @endcode
 @see cexp_c()
 @endif
 */
void cvec_exp_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cexp_c(y[i],x[i]); }
}

/**
 @if en
 @brief Exponential. For `0 <= i < n`, evaluate `cexp_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cexp_r().
 @code{.c}
 cvec_exp_rvec(n, y, x);
 @endcode
 @see cexp_r()
 @else
 @brief 指数関数。`0 <= i < n` の各添字で `cexp_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cexp_r() に従う。
 @code{.c}
 cvec_exp_rvec(n, y, x);
 @endcode
 @see cexp_r()
 @endif
 */
void cvec_exp_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ cexp_r(y[i],x[i]); }
}

/**
 @if en
 @brief Natural logarithm. For `0 <= i < n`, evaluate `clog_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow clog_c().
 @code{.c}
 cvec_log_cvec(n, y, x);
 @endcode
 @see clog_c()
 @else
 @brief 自然対数。`0 <= i < n` の各添字で `clog_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは clog_c() に従う。
 @code{.c}
 cvec_log_cvec(n, y, x);
 @endcode
 @see clog_c()
 @endif
 */
void cvec_log_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ clog_c(y[i],x[i]); }
}

/**
 @if en
 @brief Natural logarithm. For `0 <= i < n`, evaluate `clog_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow clog_r().
 @code{.c}
 cvec_log_rvec(n, y, x);
 @endcode
 @see clog_r()
 @else
 @brief 自然対数。`0 <= i < n` の各添字で `clog_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは clog_r() に従う。
 @code{.c}
 cvec_log_rvec(n, y, x);
 @endcode
 @see clog_r()
 @endif
 */
void cvec_log_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ clog_r(y[i],x[i]); }
}

/**
 @if en
 @brief Base-10 logarithm. For `0 <= i < n`, evaluate `clog10_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow clog10_c().
 @code{.c}
 cvec_log10_cvec(n, y, x);
 @endcode
 @see clog10_c()
 @else
 @brief 常用対数。`0 <= i < n` の各添字で `clog10_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは clog10_c() に従う。
 @code{.c}
 cvec_log10_cvec(n, y, x);
 @endcode
 @see clog10_c()
 @endif
 */
void cvec_log10_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ clog10_c(y[i],x[i]); }
}

/**
 @if en
 @brief Base-10 logarithm. For `0 <= i < n`, evaluate `clog10_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow clog10_r().
 @code{.c}
 cvec_log10_rvec(n, y, x);
 @endcode
 @see clog10_r()
 @else
 @brief 常用対数。`0 <= i < n` の各添字で `clog10_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは clog10_r() に従う。
 @code{.c}
 cvec_log10_rvec(n, y, x);
 @endcode
 @see clog10_r()
 @endif
 */
void cvec_log10_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ clog10_r(y[i],x[i]); }
}

/**
 @if en
 @brief Base-2 logarithm. For `0 <= i < n`, evaluate `clog2_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow clog2_c().
 @code{.c}
 cvec_log2_cvec(n, y, x);
 @endcode
 @see clog2_c()
 @else
 @brief 底 2 の対数。`0 <= i < n` の各添字で `clog2_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは clog2_c() に従う。
 @code{.c}
 cvec_log2_cvec(n, y, x);
 @endcode
 @see clog2_c()
 @endif
 */
void cvec_log2_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ clog2_c(y[i],x[i]); }
}

/**
 @if en
 @brief Base-2 logarithm. For `0 <= i < n`, evaluate `clog2_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow clog2_r().
 @code{.c}
 cvec_log2_rvec(n, y, x);
 @endcode
 @see clog2_r()
 @else
 @brief 底 2 の対数。`0 <= i < n` の各添字で `clog2_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは clog2_r() に従う。
 @code{.c}
 cvec_log2_rvec(n, y, x);
 @endcode
 @see clog2_r()
 @endif
 */
void cvec_log2_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ clog2_r(y[i],x[i]); }
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cc().
 @code{.c}
 cvec_add_cvec_cvec(n, z, x, y);
 @endcode
 @see cadd_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cc() に従う。
 @code{.c}
 cvec_add_cvec_cvec(n, z, x, y);
 @endcode
 @see cadd_cc()
 @endif
 */
void cvec_add_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cr().
 @code{.c}
 cvec_add_cvec_rvec(n, z, x, y);
 @endcode
 @see cadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cr() に従う。
 @code{.c}
 cvec_add_cvec_rvec(n, z, x, y);
 @endcode
 @see cadd_cr()
 @endif
 */
void cvec_add_cvec_rvec(int n, cmulti **z, cmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cr(z[i],y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cr().
 @code{.c}
 cvec_add_rvec_cvec(n, z, x, y);
 @endcode
 @see cadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cr(z[i],y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cr() に従う。
 @code{.c}
 cvec_add_rvec_cvec(n, z, x, y);
 @endcode
 @see cadd_cr()
 @endif
 */
void cvec_add_rvec_cvec(int n, cmulti **z, rmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cr(z[i],y[i],x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cz().
 @code{.c}
 cvec_add_cvec_zvec(n, z, x, y);
 @endcode
 @see cadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cz() に従う。
 @code{.c}
 cvec_add_cvec_zvec(n, z, x, y);
 @endcode
 @see cadd_cz()
 @endif
 */
void cvec_add_cvec_zvec(int n, cmulti **z, cmulti **x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cz(z[i],y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cz().
 @code{.c}
 cvec_add_zvec_cvec(n, z, x, y);
 @endcode
 @see cadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cz(z[i],y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cz() に従う。
 @code{.c}
 cvec_add_zvec_cvec(n, z, x, y);
 @endcode
 @see cadd_cz()
 @endif
 */
void cvec_add_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cz(z[i],y[i],x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cd().
 @code{.c}
 cvec_add_cvec_dvec(n, z, x, y);
 @endcode
 @see cadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cd() に従う。
 @code{.c}
 cvec_add_cvec_dvec(n, z, x, y);
 @endcode
 @see cadd_cd()
 @endif
 */
void cvec_add_cvec_dvec(int n, cmulti **z, cmulti **x, double *y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cd(z[i],y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cd().
 @code{.c}
 cvec_add_dvec_cvec(n, z, x, y);
 @endcode
 @see cadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cd(z[i],y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cd() に従う。
 @code{.c}
 cvec_add_dvec_cvec(n, z, x, y);
 @endcode
 @see cadd_cd()
 @endif
 */
void cvec_add_dvec_cvec(int n, cmulti **z, double *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cd(z[i],y[i],x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_rz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_rz().
 @code{.c}
 cvec_add_rvec_zvec(n, z, x, y);
 @endcode
 @see cadd_rz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_rz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_rz() に従う。
 @code{.c}
 cvec_add_rvec_zvec(n, z, x, y);
 @endcode
 @see cadd_rz()
 @endif
 */
void cvec_add_rvec_zvec(int n, cmulti **z, rmulti **x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ cadd_rz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_zr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_zr().
 @code{.c}
 cvec_add_zvec_rvec(n, z, x, y);
 @endcode
 @see cadd_zr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_zr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_zr() に従う。
 @code{.c}
 cvec_add_zvec_rvec(n, z, x, y);
 @endcode
 @see cadd_zr()
 @endif
 */
void cvec_add_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ cadd_zr(z[i],x[i],y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cc().
 @code{.c}
 cvec_add_cvec_cscalar(n, z, x, y);
 @endcode
 @see cadd_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cc() に従う。
 @code{.c}
 cvec_add_cvec_cscalar(n, z, x, y);
 @endcode
 @see cadd_cc()
 @endif
 */
void cvec_add_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cr().
 @code{.c}
 cvec_add_cvec_rscalar(n, z, x, y);
 @endcode
 @see cadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cr() に従う。
 @code{.c}
 cvec_add_cvec_rscalar(n, z, x, y);
 @endcode
 @see cadd_cr()
 @endif
 */
void cvec_add_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cr(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cr(z[i],y,x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cr().
 @code{.c}
 cvec_add_rvec_cscalar(n, z, x, y);
 @endcode
 @see cadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cr(z[i],y,x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cr() に従う。
 @code{.c}
 cvec_add_rvec_cscalar(n, z, x, y);
 @endcode
 @see cadd_cr()
 @endif
 */
void cvec_add_rvec_cscalar(int n, cmulti **z, rmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cr(z[i],y,x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cz().
 @code{.c}
 cvec_add_cvec_zscalar(n, z, x, y);
 @endcode
 @see cadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cz() に従う。
 @code{.c}
 cvec_add_cvec_zscalar(n, z, x, y);
 @endcode
 @see cadd_cz()
 @endif
 */
void cvec_add_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cz(z[i],y,x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cz().
 @code{.c}
 cvec_add_zvec_cscalar(n, z, x, y);
 @endcode
 @see cadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cz(z[i],y,x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cz() に従う。
 @code{.c}
 cvec_add_zvec_cscalar(n, z, x, y);
 @endcode
 @see cadd_cz()
 @endif
 */
void cvec_add_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cz(z[i],y,x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cd().
 @code{.c}
 cvec_add_cvec_dscalar(n, z, x, y);
 @endcode
 @see cadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cd() に従う。
 @code{.c}
 cvec_add_cvec_dscalar(n, z, x, y);
 @endcode
 @see cadd_cd()
 @endif
 */
void cvec_add_cvec_dscalar(int n, cmulti **z, cmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cd(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cd(z[i],y,x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cd().
 @code{.c}
 cvec_add_dvec_cscalar(n, z, x, y);
 @endcode
 @see cadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cd(z[i],y,x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cd() に従う。
 @code{.c}
 cvec_add_dvec_cscalar(n, z, x, y);
 @endcode
 @see cadd_cd()
 @endif
 */
void cvec_add_dvec_cscalar(int n, cmulti **z, double *x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ cadd_cd(z[i],y,x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_rz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_rz().
 @code{.c}
 cvec_add_rvec_zscalar(n, z, x, y);
 @endcode
 @see cadd_rz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_rz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_rz() に従う。
 @code{.c}
 cvec_add_rvec_zscalar(n, z, x, y);
 @endcode
 @see cadd_rz()
 @endif
 */
void cvec_add_rvec_zscalar(int n, cmulti **z, rmulti **x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ cadd_rz(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_zr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_zr().
 @code{.c}
 cvec_add_zvec_rscalar(n, z, x, y);
 @endcode
 @see cadd_zr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_zr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_zr() に従う。
 @code{.c}
 cvec_add_zvec_rscalar(n, z, x, y);
 @endcode
 @see cadd_zr()
 @endif
 */
void cvec_add_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ cadd_zr(z[i],x[i],y); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cc().
 @code{.c}
 cvec_add_cscalar_cvec(n, z, x, y);
 @endcode
 @see cadd_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cc() に従う。
 @code{.c}
 cvec_add_cscalar_cvec(n, z, x, y);
 @endcode
 @see cadd_cc()
 @endif
 */
void cvec_add_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cadd_cc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cr().
 @code{.c}
 cvec_add_cscalar_rvec(n, z, x, y);
 @endcode
 @see cadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cr() に従う。
 @code{.c}
 cvec_add_cscalar_rvec(n, z, x, y);
 @endcode
 @see cadd_cr()
 @endif
 */
void cvec_add_cscalar_rvec(int n, cmulti **z, cmulti *x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cadd_cr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_rc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_rc().
 @code{.c}
 cvec_add_rscalar_cvec(n, z, x, y);
 @endcode
 @see cadd_rc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_rc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_rc() に従う。
 @code{.c}
 cvec_add_rscalar_cvec(n, z, x, y);
 @endcode
 @see cadd_rc()
 @endif
 */
void cvec_add_rscalar_cvec(int n, cmulti **z, rmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cadd_rc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cz().
 @code{.c}
 cvec_add_cscalar_zvec(n, z, x, y);
 @endcode
 @see cadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cz() に従う。
 @code{.c}
 cvec_add_cscalar_zvec(n, z, x, y);
 @endcode
 @see cadd_cz()
 @endif
 */
void cvec_add_cscalar_zvec(int n, cmulti **z, cmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ cadd_cz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_zc().
 @code{.c}
 cvec_add_zscalar_cvec(n, z, x, y);
 @endcode
 @see cadd_zc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_zc() に従う。
 @code{.c}
 cvec_add_zscalar_cvec(n, z, x, y);
 @endcode
 @see cadd_zc()
 @endif
 */
void cvec_add_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cadd_zc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_cd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_cd().
 @code{.c}
 cvec_add_cscalar_dvec(n, z, x, y);
 @endcode
 @see cadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_cd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_cd() に従う。
 @code{.c}
 cvec_add_cscalar_dvec(n, z, x, y);
 @endcode
 @see cadd_cd()
 @endif
 */
void cvec_add_cscalar_dvec(int n, cmulti **z, cmulti *x, double *y)
{
    int i;
    for(i=0; i<n; i++){ cadd_cd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_dc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_dc().
 @code{.c}
 cvec_add_dscalar_cvec(n, z, x, y);
 @endcode
 @see cadd_dc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_dc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_dc() に従う。
 @code{.c}
 cvec_add_dscalar_cvec(n, z, x, y);
 @endcode
 @see cadd_dc()
 @endif
 */
void cvec_add_dscalar_cvec(int n, cmulti **z, double x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cadd_dc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_rz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_rz().
 @code{.c}
 cvec_add_rscalar_zvec(n, z, x, y);
 @endcode
 @see cadd_rz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_rz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_rz() に従う。
 @code{.c}
 cvec_add_rscalar_zvec(n, z, x, y);
 @endcode
 @see cadd_rz()
 @endif
 */
void cvec_add_rscalar_zvec(int n, cmulti **z, rmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ cadd_rz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `cadd_zr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_zr().
 @code{.c}
 cvec_add_zscalar_rvec(n, z, x, y);
 @endcode
 @see cadd_zr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `cadd_zr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_zr() に従う。
 @code{.c}
 cvec_add_zscalar_rvec(n, z, x, y);
 @endcode
 @see cadd_zr()
 @endif
 */
void cvec_add_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cadd_zr(z[i],x,y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_cc().
 @code{.c}
 cvec_sub_cvec_cvec(n, z, x, y);
 @endcode
 @see csub_cc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_cc() に従う。
 @code{.c}
 cvec_sub_cvec_cvec(n, z, x, y);
 @endcode
 @see csub_cc()
 @endif
 */
void cvec_sub_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ csub_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_cr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_cr().
 @code{.c}
 cvec_sub_cvec_rvec(n, z, x, y);
 @endcode
 @see csub_cr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_cr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_cr() に従う。
 @code{.c}
 cvec_sub_cvec_rvec(n, z, x, y);
 @endcode
 @see csub_cr()
 @endif
 */
void cvec_sub_cvec_rvec(int n, cmulti **z, cmulti **x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ csub_cr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_rc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_rc().
 @code{.c}
 cvec_sub_rvec_cvec(n, z, x, y);
 @endcode
 @see csub_rc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_rc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_rc() に従う。
 @code{.c}
 cvec_sub_rvec_cvec(n, z, x, y);
 @endcode
 @see csub_rc()
 @endif
 */
void cvec_sub_rvec_cvec(int n, cmulti **z, rmulti **x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ csub_rc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_cz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_cz().
 @code{.c}
 cvec_sub_cvec_zvec(n, z, x, y);
 @endcode
 @see csub_cz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_cz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_cz() に従う。
 @code{.c}
 cvec_sub_cvec_zvec(n, z, x, y);
 @endcode
 @see csub_cz()
 @endif
 */
void cvec_sub_cvec_zvec(int n, cmulti **z, cmulti **x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ csub_cz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_zc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_zc().
 @code{.c}
 cvec_sub_zvec_cvec(n, z, x, y);
 @endcode
 @see csub_zc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_zc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_zc() に従う。
 @code{.c}
 cvec_sub_zvec_cvec(n, z, x, y);
 @endcode
 @see csub_zc()
 @endif
 */
void cvec_sub_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ csub_zc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_cd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_cd().
 @code{.c}
 cvec_sub_cvec_dvec(n, z, x, y);
 @endcode
 @see csub_cd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_cd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_cd() に従う。
 @code{.c}
 cvec_sub_cvec_dvec(n, z, x, y);
 @endcode
 @see csub_cd()
 @endif
 */
void cvec_sub_cvec_dvec(int n, cmulti **z, cmulti **x, double *y)
{
  int i;
  for(i=0; i<n; i++){ csub_cd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_dc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_dc().
 @code{.c}
 cvec_sub_dvec_cvec(n, z, x, y);
 @endcode
 @see csub_dc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_dc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_dc() に従う。
 @code{.c}
 cvec_sub_dvec_cvec(n, z, x, y);
 @endcode
 @see csub_dc()
 @endif
 */
void cvec_sub_dvec_cvec(int n, cmulti **z, double *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ csub_dc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_rz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_rz().
 @code{.c}
 cvec_sub_rvec_zvec(n, z, x, y);
 @endcode
 @see csub_rz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_rz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_rz() に従う。
 @code{.c}
 cvec_sub_rvec_zvec(n, z, x, y);
 @endcode
 @see csub_rz()
 @endif
 */
void cvec_sub_rvec_zvec(int n, cmulti **z, rmulti **x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ csub_rz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_zr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_zr().
 @code{.c}
 cvec_sub_zvec_rvec(n, z, x, y);
 @endcode
 @see csub_zr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_zr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_zr() に従う。
 @code{.c}
 cvec_sub_zvec_rvec(n, z, x, y);
 @endcode
 @see csub_zr()
 @endif
 */
void cvec_sub_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ csub_zr(z[i],x[i],y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_cc().
 @code{.c}
 cvec_sub_cvec_cscalar(n, z, x, y);
 @endcode
 @see csub_cc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_cc() に従う。
 @code{.c}
 cvec_sub_cvec_cscalar(n, z, x, y);
 @endcode
 @see csub_cc()
 @endif
 */
void cvec_sub_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ csub_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_cr().
 @code{.c}
 cvec_sub_cvec_rscalar(n, z, x, y);
 @endcode
 @see csub_cr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_cr() に従う。
 @code{.c}
 cvec_sub_cvec_rscalar(n, z, x, y);
 @endcode
 @see csub_cr()
 @endif
 */
void cvec_sub_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y)
{
    int i;
    for(i=0; i<n; i++){ csub_cr(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_rc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_rc().
 @code{.c}
 cvec_sub_rvec_cscalar(n, z, x, y);
 @endcode
 @see csub_rc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_rc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_rc() に従う。
 @code{.c}
 cvec_sub_rvec_cscalar(n, z, x, y);
 @endcode
 @see csub_rc()
 @endif
 */
void cvec_sub_rvec_cscalar(int n, cmulti **z, rmulti **x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ csub_rc(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_cz().
 @code{.c}
 cvec_sub_cvec_zscalar(n, z, x, y);
 @endcode
 @see csub_cz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_cz() に従う。
 @code{.c}
 cvec_sub_cvec_zscalar(n, z, x, y);
 @endcode
 @see csub_cz()
 @endif
 */
void cvec_sub_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
    int i;
    for(i=0; i<n; i++){ csub_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_zc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_zc().
 @code{.c}
 cvec_sub_zvec_cscalar(n, z, x, y);
 @endcode
 @see csub_zc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_zc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_zc() に従う。
 @code{.c}
 cvec_sub_zvec_cscalar(n, z, x, y);
 @endcode
 @see csub_zc()
 @endif
 */
void cvec_sub_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ csub_zc(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_cd().
 @code{.c}
 cvec_sub_cvec_dscalar(n, z, x, y);
 @endcode
 @see csub_cd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_cd() に従う。
 @code{.c}
 cvec_sub_cvec_dscalar(n, z, x, y);
 @endcode
 @see csub_cd()
 @endif
 */
void cvec_sub_cvec_dscalar(int n, cmulti **z, cmulti **x, double y)
{
    int i;
    for(i=0; i<n; i++){ csub_cd(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_dc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_dc().
 @code{.c}
 cvec_sub_dvec_cscalar(n, z, x, y);
 @endcode
 @see csub_dc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_dc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_dc() に従う。
 @code{.c}
 cvec_sub_dvec_cscalar(n, z, x, y);
 @endcode
 @see csub_dc()
 @endif
 */
void cvec_sub_dvec_cscalar(int n, cmulti **z, double *x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ csub_dc(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_rz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_rz().
 @code{.c}
 cvec_sub_rvec_zscalar(n, z, x, y);
 @endcode
 @see csub_rz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_rz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_rz() に従う。
 @code{.c}
 cvec_sub_rvec_zscalar(n, z, x, y);
 @endcode
 @see csub_rz()
 @endif
 */
void cvec_sub_rvec_zscalar(int n, cmulti **z, rmulti **x, dcomplex y)
{
    int i;
    for(i=0; i<n; i++){ csub_rz(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_zr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_zr().
 @code{.c}
 cvec_sub_zvec_rscalar(n, z, x, y);
 @endcode
 @see csub_zr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_zr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_zr() に従う。
 @code{.c}
 cvec_sub_zvec_rscalar(n, z, x, y);
 @endcode
 @see csub_zr()
 @endif
 */
void cvec_sub_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti *y)
{
    int i;
    for(i=0; i<n; i++){ csub_zr(z[i],x[i],y); }
}



///////////////////////////////////////////////////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_cc().
 @code{.c}
 cvec_sub_cscalar_cvec(n, z, x, y);
 @endcode
 @see csub_cc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_cc() に従う。
 @code{.c}
 cvec_sub_cscalar_cvec(n, z, x, y);
 @endcode
 @see csub_cc()
 @endif
 */
void cvec_sub_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ csub_cc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_cr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_cr().
 @code{.c}
 cvec_sub_cscalar_rvec(n, z, x, y);
 @endcode
 @see csub_cr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_cr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_cr() に従う。
 @code{.c}
 cvec_sub_cscalar_rvec(n, z, x, y);
 @endcode
 @see csub_cr()
 @endif
 */
void cvec_sub_cscalar_rvec(int n, cmulti **z, cmulti *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ csub_cr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_rc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_rc().
 @code{.c}
 cvec_sub_rscalar_cvec(n, z, x, y);
 @endcode
 @see csub_rc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_rc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_rc() に従う。
 @code{.c}
 cvec_sub_rscalar_cvec(n, z, x, y);
 @endcode
 @see csub_rc()
 @endif
 */
void cvec_sub_rscalar_cvec(int n, cmulti **z, rmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ csub_rc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_cz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_cz().
 @code{.c}
 cvec_sub_cscalar_zvec(n, z, x, y);
 @endcode
 @see csub_cz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_cz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_cz() に従う。
 @code{.c}
 cvec_sub_cscalar_zvec(n, z, x, y);
 @endcode
 @see csub_cz()
 @endif
 */
void cvec_sub_cscalar_zvec(int n, cmulti **z, cmulti *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ csub_cz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_zc().
 @code{.c}
 cvec_sub_zscalar_cvec(n, z, x, y);
 @endcode
 @see csub_zc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_zc() に従う。
 @code{.c}
 cvec_sub_zscalar_cvec(n, z, x, y);
 @endcode
 @see csub_zc()
 @endif
 */
void cvec_sub_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ csub_zc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_cd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_cd().
 @code{.c}
 cvec_sub_cscalar_dvec(n, z, x, y);
 @endcode
 @see csub_cd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_cd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_cd() に従う。
 @code{.c}
 cvec_sub_cscalar_dvec(n, z, x, y);
 @endcode
 @see csub_cd()
 @endif
 */
void cvec_sub_cscalar_dvec(int n, cmulti **z, cmulti *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ csub_cd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_dc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_dc().
 @code{.c}
 cvec_sub_dscalar_cvec(n, z, x, y);
 @endcode
 @see csub_dc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_dc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_dc() に従う。
 @code{.c}
 cvec_sub_dscalar_cvec(n, z, x, y);
 @endcode
 @see csub_dc()
 @endif
 */
void cvec_sub_dscalar_cvec(int n, cmulti **z, double x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ csub_dc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_rz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_rz().
 @code{.c}
 cvec_sub_rscalar_zvec(n, z, x, y);
 @endcode
 @see csub_rz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_rz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_rz() に従う。
 @code{.c}
 cvec_sub_rscalar_zvec(n, z, x, y);
 @endcode
 @see csub_rz()
 @endif
 */
void cvec_sub_rscalar_zvec(int n, cmulti **z, rmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ csub_rz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `csub_zr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_zr().
 @code{.c}
 cvec_sub_zscalar_rvec(n, z, x, y);
 @endcode
 @see csub_zr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `csub_zr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_zr() に従う。
 @code{.c}
 cvec_sub_zscalar_rvec(n, z, x, y);
 @endcode
 @see csub_zr()
 @endif
 */
void cvec_sub_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ csub_zr(z[i],x,y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_cc().
 @code{.c}
 cvec_mul_cvec_cvec(n, z, x, y);
 @endcode
 @see cmul_cc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_cc() に従う。
 @code{.c}
 cvec_mul_cvec_cvec(n, z, x, y);
 @endcode
 @see cmul_cc()
 @endif
 */
void cvec_mul_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cmul_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_cr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_cr().
 @code{.c}
 cvec_mul_cvec_rvec(n, z, x, y);
 @endcode
 @see cmul_cr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_cr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_cr() に従う。
 @code{.c}
 cvec_mul_cvec_rvec(n, z, x, y);
 @endcode
 @see cmul_cr()
 @endif
 */
void cvec_mul_cvec_rvec(int n, cmulti **z, cmulti **x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cmul_cr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_rc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_rc().
 @code{.c}
 cvec_mul_rvec_cvec(n, z, x, y);
 @endcode
 @see cmul_rc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_rc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_rc() に従う。
 @code{.c}
 cvec_mul_rvec_cvec(n, z, x, y);
 @endcode
 @see cmul_rc()
 @endif
 */
void cvec_mul_rvec_cvec(int n, cmulti **z, rmulti **x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cmul_rc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_cz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_cz().
 @code{.c}
 cvec_mul_cvec_zvec(n, z, x, y);
 @endcode
 @see cmul_cz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_cz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_cz() に従う。
 @code{.c}
 cvec_mul_cvec_zvec(n, z, x, y);
 @endcode
 @see cmul_cz()
 @endif
 */
void cvec_mul_cvec_zvec(int n, cmulti **z, cmulti **x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ cmul_cz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_zc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_zc().
 @code{.c}
 cvec_mul_zvec_cvec(n, z, x, y);
 @endcode
 @see cmul_zc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_zc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_zc() に従う。
 @code{.c}
 cvec_mul_zvec_cvec(n, z, x, y);
 @endcode
 @see cmul_zc()
 @endif
 */
void cvec_mul_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cmul_zc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_cd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_cd().
 @code{.c}
 cvec_mul_cvec_dvec(n, z, x, y);
 @endcode
 @see cmul_cd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_cd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_cd() に従う。
 @code{.c}
 cvec_mul_cvec_dvec(n, z, x, y);
 @endcode
 @see cmul_cd()
 @endif
 */
void cvec_mul_cvec_dvec(int n, cmulti **z, cmulti **x, double *y)
{
    int i;
    for(i=0; i<n; i++){ cmul_cd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_dc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_dc().
 @code{.c}
 cvec_mul_dvec_cvec(n, z, x, y);
 @endcode
 @see cmul_dc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_dc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_dc() に従う。
 @code{.c}
 cvec_mul_dvec_cvec(n, z, x, y);
 @endcode
 @see cmul_dc()
 @endif
 */
void cvec_mul_dvec_cvec(int n, cmulti **z, double *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cmul_dc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_rz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_rz().
 @code{.c}
 cvec_mul_rvec_zvec(n, z, x, y);
 @endcode
 @see cmul_rz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_rz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_rz() に従う。
 @code{.c}
 cvec_mul_rvec_zvec(n, z, x, y);
 @endcode
 @see cmul_rz()
 @endif
 */
void cvec_mul_rvec_zvec(int n, cmulti **z, rmulti **x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ cmul_rz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_zr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_zr().
 @code{.c}
 cvec_mul_zvec_rvec(n, z, x, y);
 @endcode
 @see cmul_zr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_zr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_zr() に従う。
 @code{.c}
 cvec_mul_zvec_rvec(n, z, x, y);
 @endcode
 @see cmul_zr()
 @endif
 */
void cvec_mul_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cmul_zr(z[i],x[i],y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_cc().
 @code{.c}
 cvec_mul_cvec_cscalar(n, z, x, y);
 @endcode
 @see cmul_cc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_cc() に従う。
 @code{.c}
 cvec_mul_cvec_cscalar(n, z, x, y);
 @endcode
 @see cmul_cc()
 @endif
 */
void cvec_mul_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ cmul_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_cr().
 @code{.c}
 cvec_mul_cvec_rscalar(n, z, x, y);
 @endcode
 @see cmul_cr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_cr() に従う。
 @code{.c}
 cvec_mul_cvec_rscalar(n, z, x, y);
 @endcode
 @see cmul_cr()
 @endif
 */
void cvec_mul_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y)
{
    int i;
    for(i=0; i<n; i++){ cmul_cr(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_rc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_rc().
 @code{.c}
 cvec_mul_rvec_cscalar(n, z, x, y);
 @endcode
 @see cmul_rc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_rc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_rc() に従う。
 @code{.c}
 cvec_mul_rvec_cscalar(n, z, x, y);
 @endcode
 @see cmul_rc()
 @endif
 */
void cvec_mul_rvec_cscalar(int n, cmulti **z, rmulti **x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ cmul_rc(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_cz().
 @code{.c}
 cvec_mul_cvec_zscalar(n, z, x, y);
 @endcode
 @see cmul_cz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_cz() に従う。
 @code{.c}
 cvec_mul_cvec_zscalar(n, z, x, y);
 @endcode
 @see cmul_cz()
 @endif
 */
void cvec_mul_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
    int i;
    for(i=0; i<n; i++){ cmul_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_zc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_zc().
 @code{.c}
 cvec_mul_zvec_cscalar(n, z, x, y);
 @endcode
 @see cmul_zc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_zc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_zc() に従う。
 @code{.c}
 cvec_mul_zvec_cscalar(n, z, x, y);
 @endcode
 @see cmul_zc()
 @endif
 */
void cvec_mul_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ cmul_zc(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_cd().
 @code{.c}
 cvec_mul_cvec_dscalar(n, z, x, y);
 @endcode
 @see cmul_cd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_cd() に従う。
 @code{.c}
 cvec_mul_cvec_dscalar(n, z, x, y);
 @endcode
 @see cmul_cd()
 @endif
 */
void cvec_mul_cvec_dscalar(int n, cmulti **z, cmulti **x, double y)
{
    int i;
    for(i=0; i<n; i++){ cmul_cd(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_dc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_dc().
 @code{.c}
 cvec_mul_dvec_cscalar(n, z, x, y);
 @endcode
 @see cmul_dc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_dc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_dc() に従う。
 @code{.c}
 cvec_mul_dvec_cscalar(n, z, x, y);
 @endcode
 @see cmul_dc()
 @endif
 */
void cvec_mul_dvec_cscalar(int n, cmulti **z, double *x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ cmul_dc(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_rz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_rz().
 @code{.c}
 cvec_mul_rvec_zscalar(n, z, x, y);
 @endcode
 @see cmul_rz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_rz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_rz() に従う。
 @code{.c}
 cvec_mul_rvec_zscalar(n, z, x, y);
 @endcode
 @see cmul_rz()
 @endif
 */
void cvec_mul_rvec_zscalar(int n, cmulti **z, rmulti **x, dcomplex y)
{
    int i;
    for(i=0; i<n; i++){ cmul_rz(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_zr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_zr().
 @code{.c}
 cvec_mul_zvec_rscalar(n, z, x, y);
 @endcode
 @see cmul_zr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_zr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_zr() に従う。
 @code{.c}
 cvec_mul_zvec_rscalar(n, z, x, y);
 @endcode
 @see cmul_zr()
 @endif
 */
void cvec_mul_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti *y)
{
    int i;
    for(i=0; i<n; i++){ cmul_zr(z[i],x[i],y); }
}



///////////////////////////////////////////////////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_cc().
 @code{.c}
 cvec_mul_cscalar_cvec(n, z, x, y);
 @endcode
 @see cmul_cc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_cc() に従う。
 @code{.c}
 cvec_mul_cscalar_cvec(n, z, x, y);
 @endcode
 @see cmul_cc()
 @endif
 */
void cvec_mul_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cmul_cc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_cr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_cr().
 @code{.c}
 cvec_mul_cscalar_rvec(n, z, x, y);
 @endcode
 @see cmul_cr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_cr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_cr() に従う。
 @code{.c}
 cvec_mul_cscalar_rvec(n, z, x, y);
 @endcode
 @see cmul_cr()
 @endif
 */
void cvec_mul_cscalar_rvec(int n, cmulti **z, cmulti *x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cmul_cr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_rc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_rc().
 @code{.c}
 cvec_mul_rscalar_cvec(n, z, x, y);
 @endcode
 @see cmul_rc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_rc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_rc() に従う。
 @code{.c}
 cvec_mul_rscalar_cvec(n, z, x, y);
 @endcode
 @see cmul_rc()
 @endif
 */
void cvec_mul_rscalar_cvec(int n, cmulti **z, rmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cmul_rc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_cz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_cz().
 @code{.c}
 cvec_mul_cscalar_zvec(n, z, x, y);
 @endcode
 @see cmul_cz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_cz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_cz() に従う。
 @code{.c}
 cvec_mul_cscalar_zvec(n, z, x, y);
 @endcode
 @see cmul_cz()
 @endif
 */
void cvec_mul_cscalar_zvec(int n, cmulti **z, cmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ cmul_cz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_zc().
 @code{.c}
 cvec_mul_zscalar_cvec(n, z, x, y);
 @endcode
 @see cmul_zc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_zc() に従う。
 @code{.c}
 cvec_mul_zscalar_cvec(n, z, x, y);
 @endcode
 @see cmul_zc()
 @endif
 */
void cvec_mul_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cmul_zc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_cd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_cd().
 @code{.c}
 cvec_mul_cscalar_dvec(n, z, x, y);
 @endcode
 @see cmul_cd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_cd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_cd() に従う。
 @code{.c}
 cvec_mul_cscalar_dvec(n, z, x, y);
 @endcode
 @see cmul_cd()
 @endif
 */
void cvec_mul_cscalar_dvec(int n, cmulti **z, cmulti *x, double *y)
{
    int i;
    for(i=0; i<n; i++){ cmul_cd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_dc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_dc().
 @code{.c}
 cvec_mul_dscalar_cvec(n, z, x, y);
 @endcode
 @see cmul_dc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_dc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_dc() に従う。
 @code{.c}
 cvec_mul_dscalar_cvec(n, z, x, y);
 @endcode
 @see cmul_dc()
 @endif
 */
void cvec_mul_dscalar_cvec(int n, cmulti **z, double x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cmul_dc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_rz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_rz().
 @code{.c}
 cvec_mul_rscalar_zvec(n, z, x, y);
 @endcode
 @see cmul_rz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_rz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_rz() に従う。
 @code{.c}
 cvec_mul_rscalar_zvec(n, z, x, y);
 @endcode
 @see cmul_rz()
 @endif
 */
void cvec_mul_rscalar_zvec(int n, cmulti **z, rmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ cmul_rz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `cmul_zr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmul_zr().
 @code{.c}
 cvec_mul_zscalar_rvec(n, z, x, y);
 @endcode
 @see cmul_zr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `cmul_zr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmul_zr() に従う。
 @code{.c}
 cvec_mul_zscalar_rvec(n, z, x, y);
 @endcode
 @see cmul_zr()
 @endif
 */
void cvec_mul_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cmul_zr(z[i],x,y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_cc().
 @code{.c}
 cvec_div_cvec_cvec(n, z, x, y);
 @endcode
 @see cdiv_cc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_cc() に従う。
 @code{.c}
 cvec_div_cvec_cvec(n, z, x, y);
 @endcode
 @see cdiv_cc()
 @endif
 */
void cvec_div_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_cr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_cr().
 @code{.c}
 cvec_div_cvec_rvec(n, z, x, y);
 @endcode
 @see cdiv_cr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_cr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_cr() に従う。
 @code{.c}
 cvec_div_cvec_rvec(n, z, x, y);
 @endcode
 @see cdiv_cr()
 @endif
 */
void cvec_div_cvec_rvec(int n, cmulti **z, cmulti **x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_cr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_rc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_rc().
 @code{.c}
 cvec_div_rvec_cvec(n, z, x, y);
 @endcode
 @see cdiv_rc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_rc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_rc() に従う。
 @code{.c}
 cvec_div_rvec_cvec(n, z, x, y);
 @endcode
 @see cdiv_rc()
 @endif
 */
void cvec_div_rvec_cvec(int n, cmulti **z, rmulti **x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_rc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_cz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_cz().
 @code{.c}
 cvec_div_cvec_zvec(n, z, x, y);
 @endcode
 @see cdiv_cz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_cz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_cz() に従う。
 @code{.c}
 cvec_div_cvec_zvec(n, z, x, y);
 @endcode
 @see cdiv_cz()
 @endif
 */
void cvec_div_cvec_zvec(int n, cmulti **z, cmulti **x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_cz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_zc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_zc().
 @code{.c}
 cvec_div_zvec_cvec(n, z, x, y);
 @endcode
 @see cdiv_zc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_zc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_zc() に従う。
 @code{.c}
 cvec_div_zvec_cvec(n, z, x, y);
 @endcode
 @see cdiv_zc()
 @endif
 */
void cvec_div_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_zc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_cd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_cd().
 @code{.c}
 cvec_div_cvec_dvec(n, z, x, y);
 @endcode
 @see cdiv_cd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_cd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_cd() に従う。
 @code{.c}
 cvec_div_cvec_dvec(n, z, x, y);
 @endcode
 @see cdiv_cd()
 @endif
 */
void cvec_div_cvec_dvec(int n, cmulti **z, cmulti **x, double *y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_cd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_dc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_dc().
 @code{.c}
 cvec_div_dvec_cvec(n, z, x, y);
 @endcode
 @see cdiv_dc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_dc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_dc() に従う。
 @code{.c}
 cvec_div_dvec_cvec(n, z, x, y);
 @endcode
 @see cdiv_dc()
 @endif
 */
void cvec_div_dvec_cvec(int n, cmulti **z, double *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_dc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_rz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_rz().
 @code{.c}
 cvec_div_rvec_zvec(n, z, x, y);
 @endcode
 @see cdiv_rz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_rz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_rz() に従う。
 @code{.c}
 cvec_div_rvec_zvec(n, z, x, y);
 @endcode
 @see cdiv_rz()
 @endif
 */
void cvec_div_rvec_zvec(int n, cmulti **z, rmulti **x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_rz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_zr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_zr().
 @code{.c}
 cvec_div_zvec_rvec(n, z, x, y);
 @endcode
 @see cdiv_zr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_zr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_zr() に従う。
 @code{.c}
 cvec_div_zvec_rvec(n, z, x, y);
 @endcode
 @see cdiv_zr()
 @endif
 */
void cvec_div_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_zr(z[i],x[i],y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_cc().
 @code{.c}
 cvec_div_cvec_cscalar(n, z, x, y);
 @endcode
 @see cdiv_cc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_cc() に従う。
 @code{.c}
 cvec_div_cvec_cscalar(n, z, x, y);
 @endcode
 @see cdiv_cc()
 @endif
 */
void cvec_div_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_cr().
 @code{.c}
 cvec_div_cvec_rscalar(n, z, x, y);
 @endcode
 @see cdiv_cr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_cr() に従う。
 @code{.c}
 cvec_div_cvec_rscalar(n, z, x, y);
 @endcode
 @see cdiv_cr()
 @endif
 */
void cvec_div_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_cr(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_rc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_rc().
 @code{.c}
 cvec_div_rvec_cscalar(n, z, x, y);
 @endcode
 @see cdiv_rc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_rc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_rc() に従う。
 @code{.c}
 cvec_div_rvec_cscalar(n, z, x, y);
 @endcode
 @see cdiv_rc()
 @endif
 */
void cvec_div_rvec_cscalar(int n, cmulti **z, rmulti **x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_rc(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_cz().
 @code{.c}
 cvec_div_cvec_zscalar(n, z, x, y);
 @endcode
 @see cdiv_cz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_cz() に従う。
 @code{.c}
 cvec_div_cvec_zscalar(n, z, x, y);
 @endcode
 @see cdiv_cz()
 @endif
 */
void cvec_div_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_zc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_zc().
 @code{.c}
 cvec_div_zvec_cscalar(n, z, x, y);
 @endcode
 @see cdiv_zc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_zc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_zc() に従う。
 @code{.c}
 cvec_div_zvec_cscalar(n, z, x, y);
 @endcode
 @see cdiv_zc()
 @endif
 */
void cvec_div_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_zc(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_cd().
 @code{.c}
 cvec_div_cvec_dscalar(n, z, x, y);
 @endcode
 @see cdiv_cd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_cd() に従う。
 @code{.c}
 cvec_div_cvec_dscalar(n, z, x, y);
 @endcode
 @see cdiv_cd()
 @endif
 */
void cvec_div_cvec_dscalar(int n, cmulti **z, cmulti **x, double y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_cd(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_dc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_dc().
 @code{.c}
 cvec_div_dvec_cscalar(n, z, x, y);
 @endcode
 @see cdiv_dc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_dc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_dc() に従う。
 @code{.c}
 cvec_div_dvec_cscalar(n, z, x, y);
 @endcode
 @see cdiv_dc()
 @endif
 */
void cvec_div_dvec_cscalar(int n, cmulti **z, double *x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_dc(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_rz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_rz().
 @code{.c}
 cvec_div_rvec_zscalar(n, z, x, y);
 @endcode
 @see cdiv_rz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_rz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_rz() に従う。
 @code{.c}
 cvec_div_rvec_zscalar(n, z, x, y);
 @endcode
 @see cdiv_rz()
 @endif
 */
void cvec_div_rvec_zscalar(int n, cmulti **z, rmulti **x, dcomplex y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_rz(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_zr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_zr().
 @code{.c}
 cvec_div_zvec_rscalar(n, z, x, y);
 @endcode
 @see cdiv_zr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_zr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_zr() に従う。
 @code{.c}
 cvec_div_zvec_rscalar(n, z, x, y);
 @endcode
 @see cdiv_zr()
 @endif
 */
void cvec_div_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti *y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_zr(z[i],x[i],y); }
}



///////////////////////////////////////////////////////

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_cc().
 @code{.c}
 cvec_div_cscalar_cvec(n, z, x, y);
 @endcode
 @see cdiv_cc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_cc() に従う。
 @code{.c}
 cvec_div_cscalar_cvec(n, z, x, y);
 @endcode
 @see cdiv_cc()
 @endif
 */
void cvec_div_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_cc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_cr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_cr().
 @code{.c}
 cvec_div_cscalar_rvec(n, z, x, y);
 @endcode
 @see cdiv_cr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_cr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_cr() に従う。
 @code{.c}
 cvec_div_cscalar_rvec(n, z, x, y);
 @endcode
 @see cdiv_cr()
 @endif
 */
void cvec_div_cscalar_rvec(int n, cmulti **z, cmulti *x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_cr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_rc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_rc().
 @code{.c}
 cvec_div_rscalar_cvec(n, z, x, y);
 @endcode
 @see cdiv_rc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_rc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_rc() に従う。
 @code{.c}
 cvec_div_rscalar_cvec(n, z, x, y);
 @endcode
 @see cdiv_rc()
 @endif
 */
void cvec_div_rscalar_cvec(int n, cmulti **z, rmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_rc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_cz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_cz().
 @code{.c}
 cvec_div_cscalar_zvec(n, z, x, y);
 @endcode
 @see cdiv_cz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_cz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_cz() に従う。
 @code{.c}
 cvec_div_cscalar_zvec(n, z, x, y);
 @endcode
 @see cdiv_cz()
 @endif
 */
void cvec_div_cscalar_zvec(int n, cmulti **z, cmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_cz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_zc().
 @code{.c}
 cvec_div_zscalar_cvec(n, z, x, y);
 @endcode
 @see cdiv_zc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_zc() に従う。
 @code{.c}
 cvec_div_zscalar_cvec(n, z, x, y);
 @endcode
 @see cdiv_zc()
 @endif
 */
void cvec_div_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_zc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_cd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_cd().
 @code{.c}
 cvec_div_cscalar_dvec(n, z, x, y);
 @endcode
 @see cdiv_cd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_cd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_cd() に従う。
 @code{.c}
 cvec_div_cscalar_dvec(n, z, x, y);
 @endcode
 @see cdiv_cd()
 @endif
 */
void cvec_div_cscalar_dvec(int n, cmulti **z, cmulti *x, double *y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_cd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_dc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_dc().
 @code{.c}
 cvec_div_dscalar_cvec(n, z, x, y);
 @endcode
 @see cdiv_dc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_dc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_dc() に従う。
 @code{.c}
 cvec_div_dscalar_cvec(n, z, x, y);
 @endcode
 @see cdiv_dc()
 @endif
 */
void cvec_div_dscalar_cvec(int n, cmulti **z, double x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_dc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_rz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_rz().
 @code{.c}
 cvec_div_rscalar_zvec(n, z, x, y);
 @endcode
 @see cdiv_rz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_rz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_rz() に従う。
 @code{.c}
 cvec_div_rscalar_zvec(n, z, x, y);
 @endcode
 @see cdiv_rz()
 @endif
 */
void cvec_div_rscalar_zvec(int n, cmulti **z, rmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_rz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `cdiv_zr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cdiv_zr().
 @code{.c}
 cvec_div_zscalar_rvec(n, z, x, y);
 @endcode
 @see cdiv_zr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `cdiv_zr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cdiv_zr() に従う。
 @code{.c}
 cvec_div_zscalar_rvec(n, z, x, y);
 @endcode
 @see cdiv_zr()
 @endif
 */
void cvec_div_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ cdiv_zr(z[i],x,y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cmax2_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmax2_cc().
 @code{.c}
 cvec_max2_cvec_cvec(n, z, x, y);
 @endcode
 @see cmax2_cc()
 @else
 @brief `0 <= i < n` の各添字で `cmax2_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmax2_cc() に従う。
 @code{.c}
 cvec_max2_cvec_cvec(n, z, x, y);
 @endcode
 @see cmax2_cc()
 @endif
 */
void cvec_max2_cvec_cvec   (int n, cmulti **z, cmulti **x, cmulti **y){ int i; for(i=0; i<n; i++){ cmax2_cc(z[i],x[i],y[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `cmax2_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmax2_cc().
 @code{.c}
 cvec_max2_cvec_cscalar(n, z, x, y);
 @endcode
 @see cmax2_cc()
 @else
 @brief `0 <= i < n` の各添字で `cmax2_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmax2_cc() に従う。
 @code{.c}
 cvec_max2_cvec_cscalar(n, z, x, y);
 @endcode
 @see cmax2_cc()
 @endif
 */
void cvec_max2_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti  *y){ int i; for(i=0; i<n; i++){ cmax2_cc(z[i],x[i],y); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `cmin2_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmin2_cc().
 @code{.c}
 cvec_min2_cvec_cvec(n, z, x, y);
 @endcode
 @see cmin2_cc()
 @else
 @brief `0 <= i < n` の各添字で `cmin2_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmin2_cc() に従う。
 @code{.c}
 cvec_min2_cvec_cvec(n, z, x, y);
 @endcode
 @see cmin2_cc()
 @endif
 */
void cvec_min2_cvec_cvec   (int n, cmulti **z, cmulti **x, cmulti **y){ int i; for(i=0; i<n; i++){ cmin2_cc(z[i],x[i],y[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `cmin2_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cmin2_cc().
 @code{.c}
 cvec_min2_cvec_cscalar(n, z, x, y);
 @endcode
 @see cmin2_cc()
 @else
 @brief `0 <= i < n` の各添字で `cmin2_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cmin2_cc() に従う。
 @code{.c}
 cvec_min2_cvec_cscalar(n, z, x, y);
 @endcode
 @see cmin2_cc()
 @endif
 */
void cvec_min2_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti  *y){ int i; for(i=0; i<n; i++){ cmin2_cc(z[i],x[i],y); }}

//////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cadd_mul_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_mul_cc().
 @code{.c}
 cvec_add_mul_cvec_cvec(n, z, x, y);
 @endcode
 @see cadd_mul_cc()
 @else
 @brief `0 <= i < n` の各添字で `cadd_mul_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_mul_cc() に従う。
 @code{.c}
 cvec_add_mul_cvec_cvec(n, z, x, y);
 @endcode
 @see cadd_mul_cc()
 @endif
 */
void cvec_add_mul_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ cadd_mul_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cadd_mul_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_mul_cc().
 @code{.c}
 cvec_add_mul_cvec_cscalar(n, z, x, y);
 @endcode
 @see cadd_mul_cc()
 @else
 @brief `0 <= i < n` の各添字で `cadd_mul_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_mul_cc() に従う。
 @code{.c}
 cvec_add_mul_cvec_cscalar(n, z, x, y);
 @endcode
 @see cadd_mul_cc()
 @endif
 */
void cvec_add_mul_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ cadd_mul_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cadd_mul_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_mul_cr().
 @code{.c}
 cvec_add_mul_cvec_rscalar(n, z, x, y);
 @endcode
 @see cadd_mul_cr()
 @else
 @brief `0 <= i < n` の各添字で `cadd_mul_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_mul_cr() に従う。
 @code{.c}
 cvec_add_mul_cvec_rscalar(n, z, x, y);
 @endcode
 @see cadd_mul_cr()
 @endif
 */
void cvec_add_mul_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ cadd_mul_cr(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cadd_mul_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_mul_cz().
 @code{.c}
 cvec_add_mul_cvec_zscalar(n, z, x, y);
 @endcode
 @see cadd_mul_cz()
 @else
 @brief `0 <= i < n` の各添字で `cadd_mul_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_mul_cz() に従う。
 @code{.c}
 cvec_add_mul_cvec_zscalar(n, z, x, y);
 @endcode
 @see cadd_mul_cz()
 @endif
 */
void cvec_add_mul_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ cadd_mul_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cadd_mul_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_mul_cd().
 @code{.c}
 cvec_add_mul_cvec_dscalar(n, z, x, y);
 @endcode
 @see cadd_mul_cd()
 @else
 @brief `0 <= i < n` の各添字で `cadd_mul_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_mul_cd() に従う。
 @code{.c}
 cvec_add_mul_cvec_dscalar(n, z, x, y);
 @endcode
 @see cadd_mul_cd()
 @endif
 */
void cvec_add_mul_cvec_dscalar(int n, cmulti **z, cmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ cadd_mul_cd(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `csub_mul_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_mul_cc().
 @code{.c}
 cvec_sub_mul_cvec_cvec(n, z, x, y);
 @endcode
 @see csub_mul_cc()
 @else
 @brief `0 <= i < n` の各添字で `csub_mul_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_mul_cc() に従う。
 @code{.c}
 cvec_sub_mul_cvec_cvec(n, z, x, y);
 @endcode
 @see csub_mul_cc()
 @endif
 */
void cvec_sub_mul_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ csub_mul_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `csub_mul_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_mul_cc().
 @code{.c}
 cvec_sub_mul_cvec_cscalar(n, z, x, y);
 @endcode
 @see csub_mul_cc()
 @else
 @brief `0 <= i < n` の各添字で `csub_mul_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_mul_cc() に従う。
 @code{.c}
 cvec_sub_mul_cvec_cscalar(n, z, x, y);
 @endcode
 @see csub_mul_cc()
 @endif
 */
void cvec_sub_mul_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ csub_mul_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `csub_mul_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_mul_cr().
 @code{.c}
 cvec_sub_mul_r(n, z, x, y);
 @endcode
 @see csub_mul_cr()
 @else
 @brief `0 <= i < n` の各添字で `csub_mul_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_mul_cr() に従う。
 @code{.c}
 cvec_sub_mul_r(n, z, x, y);
 @endcode
 @see csub_mul_cr()
 @endif
 */
void cvec_sub_mul_r(int n, cmulti **z, cmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ csub_mul_cr(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `csub_mul_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_mul_cz().
 @code{.c}
 cvec_sub_mul_cvec_zscalar(n, z, x, y);
 @endcode
 @see csub_mul_cz()
 @else
 @brief `0 <= i < n` の各添字で `csub_mul_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_mul_cz() に従う。
 @code{.c}
 cvec_sub_mul_cvec_zscalar(n, z, x, y);
 @endcode
 @see csub_mul_cz()
 @endif
 */
void cvec_sub_mul_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ csub_mul_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `csub_mul_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_mul_cd().
 @code{.c}
 cvec_sub_mul_cvec_dscalar(n, z, x, y);
 @endcode
 @see csub_mul_cd()
 @else
 @brief `0 <= i < n` の各添字で `csub_mul_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_mul_cd() に従う。
 @code{.c}
 cvec_sub_mul_cvec_dscalar(n, z, x, y);
 @endcode
 @see csub_mul_cd()
 @endif
 */
void cvec_sub_mul_cvec_dscalar(int n, cmulti **z, cmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ csub_mul_cd(z[i],x[i],y); }
}






/**
 @if en
 @brief For `0 <= i < n`, evaluate `cadd_dot_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_dot_cc().
 @code{.c}
 cvec_add_dot_cscalar_cvec(n, z, x, y);
 @endcode
 @see cadd_dot_cc()
 @else
 @brief `0 <= i < n` の各添字で `cadd_dot_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_dot_cc() に従う。
 @code{.c}
 cvec_add_dot_cscalar_cvec(n, z, x, y);
 @endcode
 @see cadd_dot_cc()
 @endif
 */
void cvec_add_dot_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ cadd_dot_cc(z[i],x,y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cadd_dot_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_dot_cc().
 @code{.c}
 cvec_add_dot_cvec_cscalar(n, z, x, y);
 @endcode
 @see cadd_dot_cc()
 @else
 @brief `0 <= i < n` の各添字で `cadd_dot_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_dot_cc() に従う。
 @code{.c}
 cvec_add_dot_cvec_cscalar(n, z, x, y);
 @endcode
 @see cadd_dot_cc()
 @endif
 */
void cvec_add_dot_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ cadd_dot_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cadd_dot_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_dot_zc().
 @code{.c}
 cvec_add_dot_zscalar_cvec(n, z, x, y);
 @endcode
 @see cadd_dot_zc()
 @else
 @brief `0 <= i < n` の各添字で `cadd_dot_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_dot_zc() に従う。
 @code{.c}
 cvec_add_dot_zscalar_cvec(n, z, x, y);
 @endcode
 @see cadd_dot_zc()
 @endif
 */
void cvec_add_dot_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ cadd_dot_zc(z[i],x,y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `cadd_dot_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cadd_dot_cz().
 @code{.c}
 cvec_add_dot_cvec_zscalar(n, z, x, y);
 @endcode
 @see cadd_dot_cz()
 @else
 @brief `0 <= i < n` の各添字で `cadd_dot_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cadd_dot_cz() に従う。
 @code{.c}
 cvec_add_dot_cvec_zscalar(n, z, x, y);
 @endcode
 @see cadd_dot_cz()
 @endif
 */
void cvec_add_dot_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ cadd_dot_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `csub_dot_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_dot_cc().
 @code{.c}
 cvec_sub_dot_cvec_cvec(n, z, x, y);
 @endcode
 @see csub_dot_cc()
 @else
 @brief `0 <= i < n` の各添字で `csub_dot_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_dot_cc() に従う。
 @code{.c}
 cvec_sub_dot_cvec_cvec(n, z, x, y);
 @endcode
 @see csub_dot_cc()
 @endif
 */
void cvec_sub_dot_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ csub_dot_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `csub_dot_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_dot_cc().
 @code{.c}
 cvec_sub_dot_cscalar_cvec(n, z, x, y);
 @endcode
 @see csub_dot_cc()
 @else
 @brief `0 <= i < n` の各添字で `csub_dot_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_dot_cc() に従う。
 @code{.c}
 cvec_sub_dot_cscalar_cvec(n, z, x, y);
 @endcode
 @see csub_dot_cc()
 @endif
 */
void cvec_sub_dot_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ csub_dot_cc(z[i],x,y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `csub_dot_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_dot_cc().
 @code{.c}
 cvec_sub_dot_cvec_cscalar(n, z, x, y);
 @endcode
 @see csub_dot_cc()
 @else
 @brief `0 <= i < n` の各添字で `csub_dot_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_dot_cc() に従う。
 @code{.c}
 cvec_sub_dot_cvec_cscalar(n, z, x, y);
 @endcode
 @see csub_dot_cc()
 @endif
 */
void cvec_sub_dot_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ csub_dot_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `csub_dot_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_dot_zc().
 @code{.c}
 cvec_sub_dot_zscalar_cvec(n, z, x, y);
 @endcode
 @see csub_dot_zc()
 @else
 @brief `0 <= i < n` の各添字で `csub_dot_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_dot_zc() に従う。
 @code{.c}
 cvec_sub_dot_zscalar_cvec(n, z, x, y);
 @endcode
 @see csub_dot_zc()
 @endif
 */
void cvec_sub_dot_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ csub_dot_zc(z[i],x,y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `csub_dot_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow csub_dot_cz().
 @code{.c}
 cvec_sub_dot_cvec_zscalar(n, z, x, y);
 @endcode
 @see csub_dot_cz()
 @else
 @brief `0 <= i < n` の各添字で `csub_dot_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは csub_dot_cz() に従う。
 @code{.c}
 cvec_sub_dot_cvec_zscalar(n, z, x, y);
 @endcode
 @see csub_dot_cz()
 @endif
 */
void cvec_sub_dot_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ csub_dot_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief Matrix-vector operation `y = A x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_mul_cmat_cvec(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_zero(), cadd_mul_cc(), cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y = A x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_mul_cmat_cvec(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_zero(), cadd_mul_cc(), cvec_copy_cvec()
 @endif
 */
void cvec_mul_cmat_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=cvec_allocate_prec(m,cvec_get_prec_max(m,y));
  for(i=0; i<m; i++){
    cset_zero(z[i]); // z=0
    for(j=0; j<n; j++){
      cadd_mul_cc(z[i],MAT(A,i,j,LDA),x[j]); // z+=A*x
    }
  }
  cvec_copy_cvec(m,y,z); // y=z
  z=cvec_free(m,z);
}

/**
 @if en
 @brief Matrix-vector operation `y += A x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_add_lintr(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_c(), cadd_mul_cc(), cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y += A x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_add_lintr(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_c(), cadd_mul_cc(), cvec_copy_cvec()
 @endif
 */
void cvec_add_lintr(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=cvec_allocate_prec(m,cvec_get_prec_max(m,y));
  for(i=0; i<m; i++){
    cset_c(z[i],y[i]); // z=y
    for(j=0; j<n; j++){
      cadd_mul_cc(z[i],MAT(A,i,j,LDA),x[j]); // z+=A*x
    }
  }
  cvec_copy_cvec(m,y,z); // y=z
  z=cvec_free(m,z);
}

/**
 @if en
 @brief Matrix-vector operation `y -= A x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_sub_lintr(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_c(), csub_mul_cc(), cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y -= A x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_sub_lintr(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_c(), csub_mul_cc(), cvec_copy_cvec()
 @endif
 */
void cvec_sub_lintr(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=cvec_allocate_prec(m,cvec_get_prec_max(m,y));
  for(i=0; i<m; i++){
    cset_c(z[i],y[i]); // z=y
    for(j=0; j<n; j++){
      csub_mul_cc(z[i],MAT(A,i,j,LDA),x[j]); // z-=A*x
    }
  }
  cvec_copy_cvec(m,y,z); // y=z
  z=cvec_free(m,z);
}

/**
 @if en
 @brief Matrix-vector operation `y = A^T x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_lintr_t(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_zero(), cadd_mul_cc(), cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y = A^T x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_lintr_t(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_zero(), cadd_mul_cc(), cvec_copy_cvec()
 @endif
 */
void cvec_lintr_t(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=cvec_allocate_prec(n,cvec_get_prec_max(n,y));
  for(j=0; j<n; j++){
    cset_zero(z[j]); // z=0
    for(i=0; i<m; i++){
      cadd_mul_cc(z[j],MAT(A,i,j,LDA),x[i]); // z=A^T*x
    }
  }
  cvec_copy_cvec(n,y,z); // y=z
  z=cvec_free(n,z);
}

/**
 @if en
 @brief Matrix-vector operation `y += A^T x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_add_lintr_t(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_c(), cadd_mul_cc(), cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y += A^T x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_add_lintr_t(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_c(), cadd_mul_cc(), cvec_copy_cvec()
 @endif
 */
void cvec_add_lintr_t(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=cvec_allocate_prec(n,cvec_get_prec_max(n,y));
  for(j=0; j<n; j++){
    cset_c(z[j],y[j]); // z=y
    for(i=0; i<m; i++){
      cadd_mul_cc(z[j],MAT(A,i,j,LDA),x[i]); // z+=A^T*x
    }
  }
  cvec_copy_cvec(n,y,z); // y=z
  z=cvec_free(n,z);
}

/**
 @if en
 @brief Matrix-vector operation `y -= A^T x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_sub_lintr_t(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_c(), csub_mul_cc(), cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y -= A^T x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_sub_lintr_t(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_c(), csub_mul_cc(), cvec_copy_cvec()
 @endif
 */
void cvec_sub_lintr_t(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=cvec_allocate_prec(n,cvec_get_prec_max(n,y));
  for(j=0; j<n; j++){
    cset_c(z[j],y[j]); // z=y
    for(i=0; i<m; i++){
      csub_mul_cc(z[j],MAT(A,i,j,LDA),x[i]); // z-=A^T*x
    }
  }
  cvec_copy_cvec(n,y,z); // y=z
  z=cvec_free(n,z);
}

/**
 @if en
 @brief Matrix-vector operation `y = A^H x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_lintr_ct(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_zero(), cadd_dot_cc(), cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y = A^H x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_lintr_ct(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_zero(), cadd_dot_cc(), cvec_copy_cvec()
 @endif
 */
void cvec_lintr_ct(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=cvec_allocate_prec(n,cvec_get_prec_max(n,y));
  for(j=0; j<n; j++){
    cset_zero(z[j]); // z=0
    for(i=0; i<m; i++){
      cadd_dot_cc(z[j],MAT(A,i,j,LDA),x[i]); // z=A'*x
    }
  }
  cvec_copy_cvec(n,y,z); // y=z
  z=cvec_free(n,z);
}

/**
 @if en
 @brief Matrix-vector operation `y += A^H x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_add_lintr_ct(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_c(), cadd_dot_cc(), cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y += A^H x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_add_lintr_ct(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_c(), cadd_dot_cc(), cvec_copy_cvec()
 @endif
 */
void cvec_add_lintr_ct(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=cvec_allocate_prec(n,cvec_get_prec_max(n,y));
  for(j=0; j<n; j++){
    cset_c(z[j],y[j]); // z=y
    for(i=0; i<m; i++){
      cadd_dot_cc(z[j],MAT(A,i,j,LDA),x[i]); // z+=A'*x
    }
  }
  cvec_copy_cvec(n,y,z); // y=z
  z=cvec_free(n,z);
}

/**
 @if en
 @brief Matrix-vector operation `y -= A^H x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_sub_lintr_ct(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_c(), csub_dot_cc(), cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y -= A^H x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_sub_lintr_ct(m, n, y, A, LDA, x);
 @endcode
 @see cvec_allocate_prec(), cvec_get_prec_max(), cset_c(), csub_dot_cc(), cvec_copy_cvec()
 @endif
 */
void cvec_sub_lintr_ct(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=cvec_allocate_prec(n,cvec_get_prec_max(n,y));
  for(j=0; j<n; j++){
    cset_c(z[j],y[j]); // z=y
    for(i=0; i<m; i++){
      csub_dot_cc(z[j],MAT(A,i,j,LDA),x[i]); // z-=A'*x
    }
  }
  cvec_copy_cvec(n,y,z); // y=z
  z=cvec_free(n,z);
}

/**
 @if en
 @brief Sum the entries.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 csum_cvec(value, n, x);
 @endcode
 @see cset_zero(), cadd_cc()
 @else
 @brief 要素の総和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 csum_cvec(value, n, x);
 @endcode
 @see cset_zero(), cadd_cc()
 @endif
 */
void csum_cvec(cmulti *value, int n, cmulti **x)
{
  int i;
  cset_zero(value);
  for(i=0; i<n; i++){ cadd_cc(value,value,x[i]); }
}

/**
 @if en
 @brief Sum of squared magnitudes.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rsum_pow2_abs_cvec(value, n, x);
 @endcode
 @see rset_zero(), radd_abs2_c()
 @else
 @brief 絶対値の二乗和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rsum_pow2_abs_cvec(value, n, x);
 @endcode
 @see rset_zero(), radd_abs2_c()
 @endif
 */
void rsum_pow2_abs_cvec(rmulti *value, int n, cmulti **x)
{
  int i;
  rset_zero(value);
  for(i=0; i<n; i++){ radd_abs2_c(value,x[i]); }
}

/**
 @if en
 @brief Inner product.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cinnprod_cvec_cvec(value, n, x, y);
 @endcode
 @see cset_zero(), cadd_dot_cc()
 @else
 @brief 内積。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cinnprod_cvec_cvec(value, n, x, y);
 @endcode
 @see cset_zero(), cadd_dot_cc()
 @endif
 */
void cinnprod_cvec_cvec(cmulti *value, int n, cmulti **x, cmulti **y)
{
  int i;
  cset_zero(value);
  for(i=0; i<n; i++){ cadd_dot_cc(value,x[i],y[i]); }
}

/**
 @if en
 @brief Maximum entry.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmax_cvec(value, n, x);
 @endcode
 @see cset_c(), gt_cc()
 @else
 @brief 最大要素。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmax_cvec(value, n, x);
 @endcode
 @see cset_c(), gt_cc()
 @endif
 */
void cmax_cvec(cmulti *value, int n, cmulti **x)
{
  int i;
  cset_c(value,x[0]);      // value=x[0]
  for(i=1; i<n; i++){
    if(gt_cc(x[i],value)){ // x[i]<value
      cset_c(value,x[i]);  // value=x[i]
    }
  }
}

/**
 @if en
 @brief Minimum entry.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cmin_cvec(value, n, x);
 @endcode
 @see cset_c(), lt_cc()
 @else
 @brief 最小要素。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cmin_cvec(value, n, x);
 @endcode
 @see cset_c(), lt_cc()
 @endif
 */
void cmin_cvec(cmulti *value, int n, cmulti **x)
{
  int i;
  cset_c(value,x[0]);      // value=x[0]
  for(i=1; i<n; i++){
    if(lt_cc(x[i],value)){ // x[i]<value
      cset_c(value,x[i]);  // value=x[i]
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_cc().
 @code{.c}
 cvec_pow_cvec_cvec(n, z, x, y);
 @endcode
 @see cpow_cc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_cc() に従う。
 @code{.c}
 cvec_pow_cvec_cvec(n, z, x, y);
 @endcode
 @see cpow_cc()
 @endif
 */
void cvec_pow_cvec_cvec(int n, cmulti **z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ cpow_cc(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_cr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_cr().
 @code{.c}
 cvec_pow_cvec_rvec(n, z, x, y);
 @endcode
 @see cpow_cr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_cr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_cr() に従う。
 @code{.c}
 cvec_pow_cvec_rvec(n, z, x, y);
 @endcode
 @see cpow_cr()
 @endif
 */
void cvec_pow_cvec_rvec(int n, cmulti **z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ cpow_cr(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_rc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_rc().
 @code{.c}
 cvec_pow_rvec_cvec(n, z, x, y);
 @endcode
 @see cpow_rc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_rc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_rc() に従う。
 @code{.c}
 cvec_pow_rvec_cvec(n, z, x, y);
 @endcode
 @see cpow_rc()
 @endif
 */
void cvec_pow_rvec_cvec(int n, cmulti **z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ cpow_rc(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_rr().
 @code{.c}
 cvec_pow_rvec_rvec(n, z, x, y);
 @endcode
 @see cpow_rr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_rr() に従う。
 @code{.c}
 cvec_pow_rvec_rvec(n, z, x, y);
 @endcode
 @see cpow_rr()
 @endif
 */
void cvec_pow_rvec_rvec(int n, cmulti **z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ cpow_rr(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_cz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_cz().
 @code{.c}
 cvec_pow_cvec_zvec(n, z, x, y);
 @endcode
 @see cpow_cz()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_cz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_cz() に従う。
 @code{.c}
 cvec_pow_cvec_zvec(n, z, x, y);
 @endcode
 @see cpow_cz()
 @endif
 */
void cvec_pow_cvec_zvec(int n, cmulti **z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ cpow_cz(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_zc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_zc().
 @code{.c}
 cvec_pow_zvec_cvec(n, z, x, y);
 @endcode
 @see cpow_zc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_zc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_zc() に従う。
 @code{.c}
 cvec_pow_zvec_cvec(n, z, x, y);
 @endcode
 @see cpow_zc()
 @endif
 */
void cvec_pow_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ cpow_zc(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_cd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_cd().
 @code{.c}
 cvec_pow_cvec_dvec(n, z, x, y);
 @endcode
 @see cpow_cd()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_cd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_cd() に従う。
 @code{.c}
 cvec_pow_cvec_dvec(n, z, x, y);
 @endcode
 @see cpow_cd()
 @endif
 */
void cvec_pow_cvec_dvec(int n, cmulti **z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ cpow_cd(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_dc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_dc().
 @code{.c}
 cvec_pow_dvec_cvec(n, z, x, y);
 @endcode
 @see cpow_dc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_dc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_dc() に従う。
 @code{.c}
 cvec_pow_dvec_cvec(n, z, x, y);
 @endcode
 @see cpow_dc()
 @endif
 */
void cvec_pow_dvec_cvec(int n, cmulti **z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ cpow_dc(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_rz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_rz().
 @code{.c}
 cvec_pow_rvec_zvec(n, z, x, y);
 @endcode
 @see cpow_rz()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_rz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_rz() に従う。
 @code{.c}
 cvec_pow_rvec_zvec(n, z, x, y);
 @endcode
 @see cpow_rz()
 @endif
 */
void cvec_pow_rvec_zvec(int n, cmulti **z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ cpow_rz(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_zr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_zr().
 @code{.c}
 cvec_pow_zvec_rvec(n, z, x, y);
 @endcode
 @see cpow_zr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_zr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_zr() に従う。
 @code{.c}
 cvec_pow_zvec_rvec(n, z, x, y);
 @endcode
 @see cpow_zr()
 @endif
 */
void cvec_pow_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ cpow_zr(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_ci(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_ci().
 @code{.c}
 cvec_pow_cvec_iscalar(n, z, x, y);
 @endcode
 @see cpow_ci()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_ci(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_ci() に従う。
 @code{.c}
 cvec_pow_cvec_iscalar(n, z, x, y);
 @endcode
 @see cpow_ci()
 @endif
 */
void cvec_pow_cvec_iscalar(int n, cmulti **z, cmulti  **x, int      y){ int i; for(i=0; i<n; i++){ cpow_ci(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_cc().
 @code{.c}
 cvec_pow_cvec_cscalar(n, z, x, y);
 @endcode
 @see cpow_cc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_cc() に従う。
 @code{.c}
 cvec_pow_cvec_cscalar(n, z, x, y);
 @endcode
 @see cpow_cc()
 @endif
 */
void cvec_pow_cvec_cscalar(int n, cmulti **z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ cpow_cc(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_cr().
 @code{.c}
 cvec_pow_cvec_rscalar(n, z, x, y);
 @endcode
 @see cpow_cr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_cr() に従う。
 @code{.c}
 cvec_pow_cvec_rscalar(n, z, x, y);
 @endcode
 @see cpow_cr()
 @endif
 */
void cvec_pow_cvec_rscalar(int n, cmulti **z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ cpow_cr(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_rc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_rc().
 @code{.c}
 cvec_pow_rvec_cscalar(n, z, x, y);
 @endcode
 @see cpow_rc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_rc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_rc() に従う。
 @code{.c}
 cvec_pow_rvec_cscalar(n, z, x, y);
 @endcode
 @see cpow_rc()
 @endif
 */
void cvec_pow_rvec_cscalar(int n, cmulti **z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ cpow_rc(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_rr().
 @code{.c}
 cvec_pow_rvec_rscalar(n, z, x, y);
 @endcode
 @see cpow_rr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_rr() に従う。
 @code{.c}
 cvec_pow_rvec_rscalar(n, z, x, y);
 @endcode
 @see cpow_rr()
 @endif
 */
void cvec_pow_rvec_rscalar(int n, cmulti **z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ cpow_rr(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_cz().
 @code{.c}
 cvec_pow_cvec_zscalar(n, z, x, y);
 @endcode
 @see cpow_cz()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_cz() に従う。
 @code{.c}
 cvec_pow_cvec_zscalar(n, z, x, y);
 @endcode
 @see cpow_cz()
 @endif
 */
void cvec_pow_cvec_zscalar(int n, cmulti **z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ cpow_cz(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_zc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_zc().
 @code{.c}
 cvec_pow_zvec_cscalar(n, z, x, y);
 @endcode
 @see cpow_zc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_zc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_zc() に従う。
 @code{.c}
 cvec_pow_zvec_cscalar(n, z, x, y);
 @endcode
 @see cpow_zc()
 @endif
 */
void cvec_pow_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ cpow_zc(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_cd().
 @code{.c}
 cvec_pow_cvec_dscalar(n, z, x, y);
 @endcode
 @see cpow_cd()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_cd() に従う。
 @code{.c}
 cvec_pow_cvec_dscalar(n, z, x, y);
 @endcode
 @see cpow_cd()
 @endif
 */
void cvec_pow_cvec_dscalar(int n, cmulti **z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ cpow_cd(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_dc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_dc().
 @code{.c}
 cvec_pow_dvec_cscalar(n, z, x, y);
 @endcode
 @see cpow_dc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_dc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_dc() に従う。
 @code{.c}
 cvec_pow_dvec_cscalar(n, z, x, y);
 @endcode
 @see cpow_dc()
 @endif
 */
void cvec_pow_dvec_cscalar(int n, cmulti **z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ cpow_dc(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_rz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_rz().
 @code{.c}
 cvec_pow_rvec_zscalar(n, z, x, y);
 @endcode
 @see cpow_rz()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_rz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_rz() に従う。
 @code{.c}
 cvec_pow_rvec_zscalar(n, z, x, y);
 @endcode
 @see cpow_rz()
 @endif
 */
void cvec_pow_rvec_zscalar(int n, cmulti **z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ cpow_rz(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_zr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_zr().
 @code{.c}
 cvec_pow_zvec_rscalar(n, z, x, y);
 @endcode
 @see cpow_zr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_zr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_zr() に従う。
 @code{.c}
 cvec_pow_zvec_rscalar(n, z, x, y);
 @endcode
 @see cpow_zr()
 @endif
 */
void cvec_pow_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ cpow_zr(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_cc().
 @code{.c}
 cvec_pow_cscalar_cvec(n, z, x, y);
 @endcode
 @see cpow_cc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_cc() に従う。
 @code{.c}
 cvec_pow_cscalar_cvec(n, z, x, y);
 @endcode
 @see cpow_cc()
 @endif
 */
void cvec_pow_cscalar_cvec(int n, cmulti **z, cmulti  *x, cmulti  **y){ int i; for(i=0; i<n; i++){ cpow_cc(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_cr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_cr().
 @code{.c}
 cvec_pow_cscalar_rvec(n, z, x, y);
 @endcode
 @see cpow_cr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_cr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_cr() に従う。
 @code{.c}
 cvec_pow_cscalar_rvec(n, z, x, y);
 @endcode
 @see cpow_cr()
 @endif
 */
void cvec_pow_cscalar_rvec(int n, cmulti **z, cmulti  *x, rmulti  **y){ int i; for(i=0; i<n; i++){ cpow_cr(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_rc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_rc().
 @code{.c}
 cvec_pow_rscalar_cvec(n, z, x, y);
 @endcode
 @see cpow_rc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_rc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_rc() に従う。
 @code{.c}
 cvec_pow_rscalar_cvec(n, z, x, y);
 @endcode
 @see cpow_rc()
 @endif
 */
void cvec_pow_rscalar_cvec(int n, cmulti **z, rmulti  *x, cmulti  **y){ int i; for(i=0; i<n; i++){ cpow_rc(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_rr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_rr().
 @code{.c}
 cvec_pow_rscalar_rvec(n, z, x, y);
 @endcode
 @see cpow_rr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_rr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_rr() に従う。
 @code{.c}
 cvec_pow_rscalar_rvec(n, z, x, y);
 @endcode
 @see cpow_rr()
 @endif
 */
void cvec_pow_rscalar_rvec(int n, cmulti **z, rmulti  *x, rmulti  **y){ int i; for(i=0; i<n; i++){ cpow_rr(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_cz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_cz().
 @code{.c}
 cvec_pow_cscalar_zvec(n, z, x, y);
 @endcode
 @see cpow_cz()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_cz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_cz() に従う。
 @code{.c}
 cvec_pow_cscalar_zvec(n, z, x, y);
 @endcode
 @see cpow_cz()
 @endif
 */
void cvec_pow_cscalar_zvec(int n, cmulti **z, cmulti  *x, dcomplex *y){ int i; for(i=0; i<n; i++){ cpow_cz(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_zc().
 @code{.c}
 cvec_pow_zscalar_cvec(n, z, x, y);
 @endcode
 @see cpow_zc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_zc() に従う。
 @code{.c}
 cvec_pow_zscalar_cvec(n, z, x, y);
 @endcode
 @see cpow_zc()
 @endif
 */
void cvec_pow_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti  **y){ int i; for(i=0; i<n; i++){ cpow_zc(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_cd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_cd().
 @code{.c}
 cvec_pow_cscalar_dvec(n, z, x, y);
 @endcode
 @see cpow_cd()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_cd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_cd() に従う。
 @code{.c}
 cvec_pow_cscalar_dvec(n, z, x, y);
 @endcode
 @see cpow_cd()
 @endif
 */
void cvec_pow_cscalar_dvec(int n, cmulti **z, cmulti  *x, double   *y){ int i; for(i=0; i<n; i++){ cpow_cd(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_dc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_dc().
 @code{.c}
 cvec_pow_dscalar_cvec(n, z, x, y);
 @endcode
 @see cpow_dc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_dc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_dc() に従う。
 @code{.c}
 cvec_pow_dscalar_cvec(n, z, x, y);
 @endcode
 @see cpow_dc()
 @endif
 */
void cvec_pow_dscalar_cvec(int n, cmulti **z, double   x, cmulti  **y){ int i; for(i=0; i<n; i++){ cpow_dc(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_rz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_rz().
 @code{.c}
 cvec_pow_rscalar_zvec(n, z, x, y);
 @endcode
 @see cpow_rz()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_rz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_rz() に従う。
 @code{.c}
 cvec_pow_rscalar_zvec(n, z, x, y);
 @endcode
 @see cpow_rz()
 @endif
 */
void cvec_pow_rscalar_zvec(int n, cmulti **z, rmulti  *x, dcomplex *y){ int i; for(i=0; i<n; i++){ cpow_rz(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `cpow_zr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cpow_zr().
 @code{.c}
 cvec_pow_zscalar_rvec(n, z, x, y);
 @endcode
 @see cpow_zr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `cpow_zr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cpow_zr() に従う。
 @code{.c}
 cvec_pow_zscalar_rvec(n, z, x, y);
 @endcode
 @see cpow_zr()
 @endif
 */
void cvec_pow_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti  **y){ int i; for(i=0; i<n; i++){ cpow_zr(z[i],x,y[i]); } }

/**
 @if en
 @brief Elementwise log2 of the magnitude.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rvec_log2_abs_cvec(n, y, x);
 @endcode
 @see rabs_c(), rlog2_r()
 @else
 @brief 要素別に絶対値の底 2 の対数を計算。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_log2_abs_cvec(n, y, x);
 @endcode
 @see rabs_c(), rlog2_r()
 @endif
 */
void rvec_log2_abs_cvec(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){
    rabs_c(y[i],x[i]);
    rlog2_r(y[i],y[i]);
  }
}

/**
 @if en
 @brief Scale by the reciprocal of the norm.
 @param[in] n Positive element count.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 cvec_normalize_cvec(n, y, x);
 @endcode
 @see rallocate_prec(), cvec_get_prec_max(), rnorm2_cvec(), rinv_r(), cvec_mul_cvec_rscalar()
 @else
 @brief ノルムの逆数を掛けて正規化。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 cvec_normalize_cvec(n, y, x);
 @endcode
 @see rallocate_prec(), cvec_get_prec_max(), rnorm2_cvec(), rinv_r(), cvec_mul_cvec_rscalar()
 @endif
 */
void cvec_normalize_cvec(int n, cmulti **y, cmulti **x)
{
  rmulti *a=NULL;
  a=rallocate_prec(cvec_get_prec_max(n,y));
  rnorm2_cvec(a,n,x);   // a=sqrt(x'*x)
  rinv_r(a,a);           // a=1/sqrt(x'*x)
  cvec_mul_cvec_rscalar(n,y,x,a); // y=x/sqrt(x'*x)
  a=rmfree(a);
}

/**
 @if en
 @brief Normalize direction and sign.
 @param[in] n Positive element count.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 cvec_normalize_sgn_cvec(n, y, x);
 @endcode
 @see cvec_get_prec_max(), rallocate_prec(), callocate_prec(), rmax_abs_cvec_index(), cnormalize_c()
 @else
 @brief 方向と符号を正規化。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 cvec_normalize_sgn_cvec(n, y, x);
 @endcode
 @see cvec_get_prec_max(), rallocate_prec(), callocate_prec(), rmax_abs_cvec_index(), cnormalize_c()
 @endif
 */
void cvec_normalize_sgn_cvec(int n, cmulti **y, cmulti **x)
{
  int prec,k=-1;
  rmulti *a=NULL;
  cmulti *b=NULL;
  // allocate
  prec=cvec_get_prec_max(n,y);
  a=rallocate_prec(prec);
  b=callocate_prec(prec);
  // compute
  rmax_abs_cvec_index(a,n,x,&k); // a=abs(x[k])
  cnormalize_c(b,x[k]);     // b=sgn(x[k])
  cconj_c(b,b);             // b=conj(sgn(x[k]))
  rnorm2_cvec(a,n,x);      // a=sqrt(x'*x)
  cdiv_cr(b,b,a);         // b=conj(sgn(x[k]))/sqrt(x'*x)
  cvec_mul_cvec_cscalar(n,y,x,b);    // y=x*(conj(sgn(x[k]))/sqrt(x'*x))
  // done
  a=rmfree(a);
  b=cmfree(b);
}

/**
 @if en
 @brief Remove the projection onto a unit vector.
 @param[in] n Positive element count.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_orthogonalize(n, y, x);
 @endcode
 @see callocate_prec(), cvec_get_prec_max(), cinnprod_cvec_cvec(), cvec_sub_mul_cvec_cscalar(), cmfree()
 @else
 @brief 単位ベクトル方向の射影を除去。
 @param[in] n 正の要素数。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_orthogonalize(n, y, x);
 @endcode
 @see callocate_prec(), cvec_get_prec_max(), cinnprod_cvec_cvec(), cvec_sub_mul_cvec_cscalar(), cmfree()
 @endif
 */
void cvec_orthogonalize(int n, cmulti **y, cmulti **x)
{
  cmulti *a=NULL;
  a=callocate_prec(cvec_get_prec_max(n,y));
  cinnprod_cvec_cvec(a,n,x,y);   // a=x'*y
  cvec_sub_mul_cvec_cscalar(n,y,x,a); // y-=x*a
  a=cmfree(a);
}

/**
 @if en
 @brief Euclidean norm.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rnorm2_cvec(value, n, x);
 @endcode
 @see rsum_pow2_abs_cvec(), rsqrt_r()
 @else
 @brief ユークリッドノルム。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rnorm2_cvec(value, n, x);
 @endcode
 @see rsum_pow2_abs_cvec(), rsqrt_r()
 @endif
 */
void rnorm2_cvec(rmulti *value, int n, cmulti **x)
{
  rsum_pow2_abs_cvec(value,n,x); // value=sum(abs(x).^2)
  rsqrt_r(value,value);       // value=sqrt(value)
}

/**
 @if en
 @brief Arithmetic mean, sum divided by n.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 caverage_cvec(value, n, x);
 @endcode
 @see csum_cvec(), cdiv_cd()
 @else
 @brief 算術平均（総和を n で除算）。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 caverage_cvec(value, n, x);
 @endcode
 @see csum_cvec(), cdiv_cd()
 @endif
 */
void caverage_cvec(cmulti *value, int n, cmulti **x)
{
  csum_cvec(value,n,x);
  cdiv_cd(value,value,n);
}

/**
 @if en
 @brief Maximum squared absolute difference.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmax_pow2_abs_sub_cvec_cvec(value, n, x, y);
 @endcode
 @see callocate_prec(), rget_prec(), rallocate_prec(), csub_cc(), rabs2_c()
 @else
 @brief 差の絶対値の二乗の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmax_pow2_abs_sub_cvec_cvec(value, n, x, y);
 @endcode
 @see callocate_prec(), rget_prec(), rallocate_prec(), csub_cc(), rabs2_c()
 @endif
 */
void rmax_pow2_abs_sub_cvec_cvec(rmulti *value, int n, cmulti **x, cmulti **y)
{
  int i;
  cmulti *a=NULL;
  rmulti *b=NULL;
  a=callocate_prec(rget_prec(value));
  b=rallocate_prec(rget_prec(value));
  csub_cc(a,x[0],y[0]);  // value=x[0]-y[0]
  rabs2_c(value,a);     // value=(abs(x[0]-y[0]))^2
  for(i=1; i<n; i++){
    csub_cc(a,x[i],y[i]); // a=x[i]-y[i]
    rabs2_c(b,a);        // b=(abs(x[i]-y[i]))^2
    if(gt_rr(b,value)){
      rset_r(value,b);     // value=b
    }
  }
  a=cmfree(a);
  b=rmfree(b);
}

/**
 @if en
 @brief Absolute value. For `0 <= i < n`, evaluate `rabs_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rabs_c().
 @code{.c}
 rvec_abs_cvec(n, y, x);
 @endcode
 @see rabs_c()
 @else
 @brief 絶対値。`0 <= i < n` の各添字で `rabs_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rabs_c() に従う。
 @code{.c}
 rvec_abs_cvec(n, y, x);
 @endcode
 @see rabs_c()
 @endif
 */
void rvec_abs_cvec(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rabs_c(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rabs_sub_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rabs_sub_cc().
 @code{.c}
 rvec_abs_sub_cvec_cvec(n, z, x, y);
 @endcode
 @see rabs_sub_cc()
 @else
 @brief `0 <= i < n` の各添字で `rabs_sub_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rabs_sub_cc() に従う。
 @code{.c}
 rvec_abs_sub_cvec_cvec(n, z, x, y);
 @endcode
 @see rabs_sub_cc()
 @endif
 */
void rvec_abs_sub_cvec_cvec(int n, rmulti **z, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){
    rabs_sub_cc(z[i],x[i],y[i]);
  }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rabs_sub_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rabs_sub_cc().
 @code{.c}
 rvec_abs_sub_cvec_cscalar(n, z, x, y);
 @endcode
 @see rabs_sub_cc()
 @else
 @brief `0 <= i < n` の各添字で `rabs_sub_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rabs_sub_cc() に従う。
 @code{.c}
 rvec_abs_sub_cvec_cscalar(n, z, x, y);
 @endcode
 @see rabs_sub_cc()
 @endif
 */
void rvec_abs_sub_cvec_cscalar(int n, rmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){
    rabs_sub_cc(z[i],x[i],y);
  }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rabs_sub_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rabs_sub_cr().
 @code{.c}
 rvec_abs_sub_cvec_rscalar(n, z, x, y);
 @endcode
 @see rabs_sub_cr()
 @else
 @brief `0 <= i < n` の各添字で `rabs_sub_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rabs_sub_cr() に従う。
 @code{.c}
 rvec_abs_sub_cvec_rscalar(n, z, x, y);
 @endcode
 @see rabs_sub_cr()
 @endif
 */
void rvec_abs_sub_cvec_rscalar(int n, rmulti **z, cmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){
    rabs_sub_cr(z[i],x[i],y);
  }
}

/**
 @if en
 @brief Sum of magnitudes.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rsum_abs_cvec(value, n, x);
 @endcode
 @see rset_zero(), radd_abs_c()
 @else
 @brief 絶対値の総和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rsum_abs_cvec(value, n, x);
 @endcode
 @see rset_zero(), radd_abs_c()
 @endif
 */
void rsum_abs_cvec(rmulti *value, int n, cmulti **x)
{
  int i;
  rset_zero(value); // value=0
  for(i=0; i<n; i++){ radd_abs_c(value,x[i]); } // value+=abs(x[i])
}

/**
 @if en
 @brief Sum of absolute differences.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rsum_abs_sub_cvec_cvec(value, n, x, y);
 @endcode
 @see callocate_prec(), rget_prec(), rset_zero(), csub_cc(), radd_abs_c()
 @else
 @brief 差の絶対値の総和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rsum_abs_sub_cvec_cvec(value, n, x, y);
 @endcode
 @see callocate_prec(), rget_prec(), rset_zero(), csub_cc(), radd_abs_c()
 @endif
 */
void rsum_abs_sub_cvec_cvec(rmulti *value, int n, cmulti **x, cmulti **y)
{
  int i;
  cmulti *a=NULL;
  a=callocate_prec(rget_prec(value));
  rset_zero(value); // value=0
  for(i=0; i<n; i++){
    csub_cc(a,x[i],y[i]); // a=x[i]-y[i]
    radd_abs_c(value,a); // value+=abs(x[i]-y[i])
  }
  a=cmfree(a);
}

/**
 @if en
 @brief Maximum magnitude.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmax_abs_cvec(value, n, x);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs2_c(), gt_rr(), rset_r()
 @else
 @brief 絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmax_abs_cvec(value, n, x);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs2_c(), gt_rr(), rset_r()
 @endif
 */
void rmax_abs_cvec(rmulti *value, int n, cmulti **x)
{
  int i;
  rmulti *a=NULL;
  a=rallocate_prec(rget_prec(value));
  rabs2_c(value,x[0]);  // value=abs(x[0])^2
  for(i=1; i<n; i++){
    rabs2_c(a,x[i]);    // a=abs(x[i])^2
    if(gt_rr(a,value)){    // a>value
      rset_r(value,a); // value=a
    }
  }
  rsqrt_r(value,value); // value=sqrt(value)
  a=rmfree(a);            // free
}

/**
 @if en
 @brief Maximum entry.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmax_max_absc_cvec(value, n, x);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs_r(), gt_rr(), rset_r()
 @else
 @brief 最大要素。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmax_max_absc_cvec(value, n, x);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs_r(), gt_rr(), rset_r()
 @endif
 */
void rmax_max_absc_cvec(rmulti *value, int n, cmulti **x)
{
  int i;
  rmulti *a=NULL;
  a=rallocate_prec(rget_prec(value));
  rabs_r(value,C_R(x[0]));
  rabs_r(a,C_I(x[0]));
  if(gt_rr(a,value)){ rset_r(value,a); }
  for(i=1; i<n; i++){
    rabs_r(a,C_R(x[i]));
    if(gt_rr(a,value)){ rset_r(value,a); }
    rabs_r(a,C_I(x[i]));
    if(gt_rr(a,value)){ rset_r(value,a); }
  }
  a=rmfree(a);
}

/**
 @if en
 @brief Maximum magnitude.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[out] I Index of the extremum.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmax_abs_cvec_index(value, n, x, I);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs2_c(), gt_rr(), rset_r()
 @else
 @brief 絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 極値の添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmax_abs_cvec_index(value, n, x, I);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs2_c(), gt_rr(), rset_r()
 @endif
 */
void rmax_abs_cvec_index(rmulti *value, int n, cmulti **x, int *I)
{
  int i;
  rmulti *a=NULL;
  a=rallocate_prec(rget_prec(value));
  rabs2_c(value,x[0]);   // value=abs(x[0])^2
  if(I!=NULL){ (*I)=0; }  // I=i
  for(i=1; i<n; i++){
    rabs2_c(a,x[i]);     // a=abs(x[i])^2
    if(gt_rr(a,value)){     // a>value
      rset_r(value,a);  // value=a
      if(I!=NULL){ (*I)=i; } // I=i
    }
  }
  rsqrt_r(value,value); // value=sqrt(value)
  a=rmfree(a);
}


/**
 @if en
 @brief Maximum absolute difference.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmax_abs_sub_cvec_cvec(value, n, x, y);
 @endcode
 @see callocate_prec(), rget_prec(), rallocate_prec(), csub_cc(), rabs2_c()
 @else
 @brief 差の絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmax_abs_sub_cvec_cvec(value, n, x, y);
 @endcode
 @see callocate_prec(), rget_prec(), rallocate_prec(), csub_cc(), rabs2_c()
 @endif
 */
void rmax_abs_sub_cvec_cvec(rmulti *value, int n, cmulti **x, cmulti **y)
{
  int i;
  cmulti *a=NULL;
  rmulti *b=NULL;
  a=callocate_prec(rget_prec(value));
  b=rallocate_prec(rget_prec(value));
  csub_cc(a,x[0],y[0]);  // a=x[0]-y[0]
  rabs2_c(value,a);     // value=abs(x[0]-y[0])^2
  for(i=1; i<n; i++){
    csub_cc(a,x[i],y[i]); // a=x[i]-y[i]
    rabs2_c(b,a);        // b=abs(x[i]-y[i])^2
    if(gt_rr(b,value)){
      rset_r(value,b);  // value=b
    }
  }
  rsqrt_r(value,value); // value=sqrt(value)
  a=cmfree(a);
  b=rmfree(b);
}

/**
 @if en
 @brief Minimum magnitude.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmin_abs_cvec(value, n, x);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs2_c(), lt_rr(), rset_r()
 @else
 @brief 絶対値の最小値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmin_abs_cvec(value, n, x);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs2_c(), lt_rr(), rset_r()
 @endif
 */
void rmin_abs_cvec(rmulti *value, int n, cmulti **x)
{
  int i;
  rmulti *a=NULL;
  a=rallocate_prec(rget_prec(value));
  rabs2_c(value,x[0]);  // value=abs(x[0])^2
  for(i=1; i<n; i++){
    rabs2_c(a,x[i]);    // a=abs(x[i])^2
    if(lt_rr(a,value)){    // a<value
      rset_r(value,a); // value=a
    }
  }
  rsqrt_r(value,value); // value=sqrt(value)
  a=rmfree(a);
}

/**
 @if en
 @brief Minimum magnitude.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[out] I Index of the extremum.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmin_abs_cvec_index(value, n, x, I);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs2_c(), lt_rr(), rset_r()
 @else
 @brief 絶対値の最小値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 極値の添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmin_abs_cvec_index(value, n, x, I);
 @endcode
 @see rallocate_prec(), rget_prec(), rabs2_c(), lt_rr(), rset_r()
 @endif
 */
void rmin_abs_cvec_index(rmulti *value, int n, cmulti **x, int *I)
{
  int i;
  rmulti *a=NULL;
  a=rallocate_prec(rget_prec(value));
  rabs2_c(value,x[0]);   // value=abs(x[0])^2
  if(I!=NULL){ (*I)=0; }  // I=i
  for(i=1; i<n; i++){
    rabs2_c(a,x[i]);     // a=abs(x[i])^2
    if(lt_rr(a,value)){     // a<value
      rset_r(value,a);  // value=a
      if(I!=NULL){ (*I)=i; } // I=i
    }
  }
  rsqrt_r(value,value); // value=sqrt(value)
  a=rmfree(a);
}


/**
 @if en
 @brief For `0 <= i < n`, evaluate `rarg_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rarg_c().
 @code{.c}
 rvec_arg_cvec(n, y, x);
 @endcode
 @see rarg_c()
 @else
 @brief `0 <= i < n` の各添字で `rarg_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rarg_c() に従う。
 @code{.c}
 rvec_arg_cvec(n, y, x);
 @endcode
 @see rarg_c()
 @endif
 */
void rvec_arg_cvec(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rarg_c(y[i],x[i]); }
}



/**
 @if en
 @brief Direction cosine.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 cdcos_cvec_cvec(value, n, x, y);
 @endcode
 @see rallocate_prec(), cget_prec(), cinnprod_cvec_cvec(), rnorm2_cvec(), cdiv_cr()
 @else
 @brief 方向余弦。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 cdcos_cvec_cvec(value, n, x, y);
 @endcode
 @see rallocate_prec(), cget_prec(), cinnprod_cvec_cvec(), rnorm2_cvec(), cdiv_cr()
 @endif
 */
void cdcos_cvec_cvec(cmulti *value, int n, cmulti **x, cmulti **y)
{
  rmulti *a=NULL;
  a=rallocate_prec(cget_prec(value));
  cinnprod_cvec_cvec(value,n,x,y); // value=x'*y
  rnorm2_cvec(a,n,x);         // a=sqrt(x'*x)
  cdiv_cr(value,value,a);    // value=x'*y/sqrt(x'*x)
  rnorm2_cvec(a,n,y);         // a=sqrt(y'*y)
  cdiv_cr(value,value,a);    // value=x'*y/sqrt(x'*x)/sqrt(y'*y)
  a=rmfree(a);
}

/**
 @if en
 @brief Absolute direction cosine.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 rdcos_abs_cvec_cvec(value, n, x, y);
 @endcode
 @see callocate_prec(), rget_prec(), cdcos_cvec_cvec(), rabs_c(), cmfree()
 @else
 @brief 方向余弦の絶対値。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 rdcos_abs_cvec_cvec(value, n, x, y);
 @endcode
 @see callocate_prec(), rget_prec(), cdcos_cvec_cvec(), rabs_c(), cmfree()
 @endif
 */
void rdcos_abs_cvec_cvec(rmulti *value, int n, cmulti **x, cmulti **y)
{
  cmulti *a=NULL;
  a=callocate_prec(rget_prec(value));
  cdcos_cvec_cvec(a,n,x,y);
  rabs_c(value,a);
  a=cmfree(a);
}

/**
 @if en
 @brief Compute an angle in radians.
 @param[out] theta Result storage for theta.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 rangle_cvec_cvec(theta, n, x, y);
 @endcode
 @see rallocate_prec(), rget_prec(), rdcos_abs_cvec_cvec(), gt_rd(), rset_d()
 @else
 @brief 角度をラジアンで計算。
 @param[out] theta 結果 theta の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 rangle_cvec_cvec(theta, n, x, y);
 @endcode
 @see rallocate_prec(), rget_prec(), rdcos_abs_cvec_cvec(), gt_rd(), rset_d()
 @endif
 */
void rangle_cvec_cvec(rmulti *theta, int n, cmulti **x, cmulti **y)
{
  rmulti *a=NULL;
  a=rallocate_prec(rget_prec(theta));
  rdcos_abs_cvec_cvec(a,n,x,y); // a=abs(x'*y)/sqrt(x'*x)/sqrt(y'*y)
  if(gt_rd(a,1)){ rset_d(a,1); }
  racos_r(theta,a); // theta=acos(dcos)
  a=rmfree(a);
}

/**
 @if en
 @brief Compute an angle in degrees.
 @param[out] theta Result storage for theta.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 rdeg_angle_cvec_cvec(theta, n, x, y);
 @endcode
 @see rangle_cvec_cvec(), rmul_rd()
 @else
 @brief 角度を度単位で計算。
 @param[out] theta 結果 theta の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 rdeg_angle_cvec_cvec(theta, n, x, y);
 @endcode
 @see rangle_cvec_cvec(), rmul_rd()
 @endif
 */
void rdeg_angle_cvec_cvec(rmulti *theta, int n, cmulti **x, cmulti **y)
{
  rangle_cvec_cvec(theta,n,x,y);
  rmul_rd(theta,theta,(180.0/M_PI));
}

/** @} */


////////////////////////////////////////////////////////////////////////

/** @name cmulti型の値の比較に関する関数 */
/** @{ */

/**
 @if en
 @brief Compare entries in storage order.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] m Dimension m.
 @param[in] y Input y.
 @return Compare entries in storage order (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `value`, `-1`, `+1`, `0`.
 @code{.c}
 int result = cvec_cmp(n, x, m, y);
 @endcode
 @see cmp_cc()
 @else
 @brief 格納順に要素を比較。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] m 寸法 m。
 @param[in] y 入力 y。
 @return 格納順に要素を比較（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `value`, `-1`, `+1`, `0`。
 @code{.c}
 int result = cvec_cmp(n, x, m, y);
 @endcode
 @see cmp_cc()
 @endif
 */
int cvec_cmp(int n, cmulti **x, int m, cmulti **y)
{
  int i,value;
  for(i=0; i<MIN2(n,m); i++){
    value=cmp_cc(x[i],y[i]);
    if(value!=0){ return value; } // X!=Y
  }
  if     (n<m){ return -1; } // X<Y
  else if(n>m){ return +1; } // X>Y
  else        { return  0; } // X=Y
}

/**
 @if en
 @brief Test every pair for `==`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test every pair for `==` (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cvec_eq(n, x, y);
 @endcode
 @see eq_cc()
 @else
 @brief 全要素対で `==` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `==` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cvec_eq(n, x, y);
 @endcode
 @see eq_cc()
 @endif
 */
int cvec_eq(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!eq_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test every pair for `>`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test every pair for `>` (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cvec_gt(n, x, y);
 @endcode
 @see gt_cc()
 @else
 @brief 全要素対で `>` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `>` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cvec_gt(n, x, y);
 @endcode
 @see gt_cc()
 @endif
 */
int cvec_gt(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!gt_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test every pair for `>=`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test every pair for `>=` (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cvec_ge(n, x, y);
 @endcode
 @see ge_cc()
 @else
 @brief 全要素対で `>=` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `>=` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cvec_ge(n, x, y);
 @endcode
 @see ge_cc()
 @endif
 */
int cvec_ge(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!ge_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test every pair for `<`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test every pair for `<` (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cvec_lt(n, x, y);
 @endcode
 @see lt_cc()
 @else
 @brief 全要素対で `<` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `<` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cvec_lt(n, x, y);
 @endcode
 @see lt_cc()
 @endif
 */
int cvec_lt(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!lt_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test every pair for `<=`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test every pair for `<=` (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cvec_le(n, x, y);
 @endcode
 @see le_cc()
 @else
 @brief 全要素対で `<=` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `<=` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cvec_le(n, x, y);
 @endcode
 @see le_cc()
 @endif
 */
int cvec_le(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!le_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test both components for `==` at every index.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test both components for `==` at every index (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cvec_eqc(n, x, y);
 @endcode
 @see ceq_cc()
 @else
 @brief 実部と虚部の両方が各添字で `==` を満たすか判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 実部と虚部の両方が各添字で `==` を満たすか判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cvec_eqc(n, x, y);
 @endcode
 @see ceq_cc()
 @endif
 */
int cvec_eqc(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!ceq_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test both components for `>` at every index.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test both components for `>` at every index (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cvec_gtc(n, x, y);
 @endcode
 @see cgt_cc()
 @else
 @brief 実部と虚部の両方が各添字で `>` を満たすか判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 実部と虚部の両方が各添字で `>` を満たすか判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cvec_gtc(n, x, y);
 @endcode
 @see cgt_cc()
 @endif
 */
int cvec_gtc(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!cgt_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test both components for `>=` at every index.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test both components for `>=` at every index (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cvec_gec(n, x, y);
 @endcode
 @see cge_cc()
 @else
 @brief 実部と虚部の両方が各添字で `>=` を満たすか判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 実部と虚部の両方が各添字で `>=` を満たすか判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cvec_gec(n, x, y);
 @endcode
 @see cge_cc()
 @endif
 */
int cvec_gec(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!cge_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test both components for `<` at every index.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test both components for `<` at every index (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cvec_ltc(n, x, y);
 @endcode
 @see clt_cc()
 @else
 @brief 実部と虚部の両方が各添字で `<` を満たすか判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 実部と虚部の両方が各添字で `<` を満たすか判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cvec_ltc(n, x, y);
 @endcode
 @see clt_cc()
 @endif
 */
int cvec_ltc(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!clt_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test both components for `<=` at every index.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Test both components for `<=` at every index (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = cvec_lec(n, x, y);
 @endcode
 @see cle_cc()
 @else
 @brief 実部と虚部の両方が各添字で `<=` を満たすか判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 実部と虚部の両方が各添字で `<=` を満たすか判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = cvec_lec(n, x, y);
 @endcode
 @see cle_cc()
 @endif
 */
int cvec_lec(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!cle_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型のベクトルの要素の問合せに関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=cis_nan(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cis_nan().
 @code{.c}
 isnan_cvec(n, y, x);
 @endcode
 @see cis_nan()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=cis_nan(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cis_nan() に従う。
 @code{.c}
 isnan_cvec(n, y, x);
 @endcode
 @see cis_nan()
 @endif
 */
void isnan_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=cis_nan(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=cis_inf(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cis_inf().
 @code{.c}
 isinf_cvec(n, y, x);
 @endcode
 @see cis_inf()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=cis_inf(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cis_inf() に従う。
 @code{.c}
 isinf_cvec(n, y, x);
 @endcode
 @see cis_inf()
 @endif
 */
void isinf_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=cis_inf(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=cis_number(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cis_number().
 @code{.c}
 isfinite_cvec(n, y, x);
 @endcode
 @see cis_number()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=cis_number(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cis_number() に従う。
 @code{.c}
 isfinite_cvec(n, y, x);
 @endcode
 @see cis_number()
 @endif
 */
void isfinite_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=cis_number(x[i]); }
  return;
}

/**
 @if en
 @brief Compute a number mask for individual entries.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 isnumber_cvec(n, y, x);
 @endcode
 @see isfinite_cvec()
 @else
 @brief 要素ごとの数値判定を格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 isnumber_cvec(n, y, x);
 @endcode
 @see isfinite_cvec()
 @endif
 */
void isnumber_cvec(int n, int *y, cmulti **x)
{
  isfinite_cvec(n, y, x);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=cis_zero(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cis_zero().
 @code{.c}
 iszero_cvec(n, y, x);
 @endcode
 @see cis_zero()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=cis_zero(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cis_zero() に従う。
 @code{.c}
 iszero_cvec(n, y, x);
 @endcode
 @see cis_zero()
 @endif
 */
void iszero_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=cis_zero(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=cis_real(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cis_real().
 @code{.c}
 isreal_cvec(n, y, x);
 @endcode
 @see cis_real()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=cis_real(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cis_real() に従う。
 @code{.c}
 isreal_cvec(n, y, x);
 @endcode
 @see cis_real()
 @endif
 */
void isreal_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=cis_real(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=cis_pure_imaginary(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cis_pure_imaginary().
 @code{.c}
 ispureimaginary_cvec(n, y, x);
 @endcode
 @see cis_pure_imaginary()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=cis_pure_imaginary(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cis_pure_imaginary() に従う。
 @code{.c}
 ispureimaginary_cvec(n, y, x);
 @endcode
 @see cis_pure_imaginary()
 @endif
 */
void ispureimaginary_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=cis_pure_imaginary(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=cis_imaginary(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow cis_imaginary().
 @code{.c}
 isimaginary_cvec(n, y, x);
 @endcode
 @see cis_imaginary()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=cis_imaginary(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは cis_imaginary() に従う。
 @code{.c}
 isimaginary_cvec(n, y, x);
 @endcode
 @see cis_imaginary()
 @endif
 */
void isimaginary_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=cis_imaginary(x[i]); }
  return;
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name 比較関数 */
/** @{ */

/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_cc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_cvec_cvec(n, z, x, y);
 @endcode
 @see eq_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_cc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_cc() に従う。判定値の丸めなし。
 @code{.c}
 eq_cvec_cvec(n, z, x, y);
 @endcode
 @see eq_cc()
 @endif
 */
void eq_cvec_cvec(int n, int *z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=eq_cc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_cr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_cvec_rvec(n, z, x, y);
 @endcode
 @see eq_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_cr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_cr() に従う。判定値の丸めなし。
 @code{.c}
 eq_cvec_rvec(n, z, x, y);
 @endcode
 @see eq_cr()
 @endif
 */
void eq_cvec_rvec(int n, int *z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=eq_cr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_rc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_rvec_cvec(n, z, x, y);
 @endcode
 @see eq_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_rc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_rc() に従う。判定値の丸めなし。
 @code{.c}
 eq_rvec_cvec(n, z, x, y);
 @endcode
 @see eq_rc()
 @endif
 */
void eq_rvec_cvec(int n, int *z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=eq_rc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_cz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_cvec_zvec(n, z, x, y);
 @endcode
 @see eq_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_cz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_cz() に従う。判定値の丸めなし。
 @code{.c}
 eq_cvec_zvec(n, z, x, y);
 @endcode
 @see eq_cz()
 @endif
 */
void eq_cvec_zvec(int n, int *z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=eq_cz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_zc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_zvec_cvec(n, z, x, y);
 @endcode
 @see eq_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_zc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_zc() に従う。判定値の丸めなし。
 @code{.c}
 eq_zvec_cvec(n, z, x, y);
 @endcode
 @see eq_zc()
 @endif
 */
void eq_zvec_cvec(int n, int *z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=eq_zc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_cd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_cvec_dvec(n, z, x, y);
 @endcode
 @see eq_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_cd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_cd() に従う。判定値の丸めなし。
 @code{.c}
 eq_cvec_dvec(n, z, x, y);
 @endcode
 @see eq_cd()
 @endif
 */
void eq_cvec_dvec(int n, int *z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=eq_cd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_dc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_dvec_cvec(n, z, x, y);
 @endcode
 @see eq_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_dc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_dc() に従う。判定値の丸めなし。
 @code{.c}
 eq_dvec_cvec(n, z, x, y);
 @endcode
 @see eq_dc()
 @endif
 */
void eq_dvec_cvec(int n, int *z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=eq_dc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_cc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_cvec_cvec(n, z, x, y);
 @endcode
 @see ne_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_cc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_cc() に従う。判定値の丸めなし。
 @code{.c}
 ne_cvec_cvec(n, z, x, y);
 @endcode
 @see ne_cc()
 @endif
 */
void ne_cvec_cvec(int n, int *z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ne_cc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_cr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_cvec_rvec(n, z, x, y);
 @endcode
 @see ne_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_cr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_cr() に従う。判定値の丸めなし。
 @code{.c}
 ne_cvec_rvec(n, z, x, y);
 @endcode
 @see ne_cr()
 @endif
 */
void ne_cvec_rvec(int n, int *z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ne_cr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_rc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_rvec_cvec(n, z, x, y);
 @endcode
 @see ne_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_rc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_rc() に従う。判定値の丸めなし。
 @code{.c}
 ne_rvec_cvec(n, z, x, y);
 @endcode
 @see ne_rc()
 @endif
 */
void ne_rvec_cvec(int n, int *z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ne_rc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_cz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_cvec_zvec(n, z, x, y);
 @endcode
 @see ne_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_cz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_cz() に従う。判定値の丸めなし。
 @code{.c}
 ne_cvec_zvec(n, z, x, y);
 @endcode
 @see ne_cz()
 @endif
 */
void ne_cvec_zvec(int n, int *z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=ne_cz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_zc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_zvec_cvec(n, z, x, y);
 @endcode
 @see ne_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_zc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_zc() に従う。判定値の丸めなし。
 @code{.c}
 ne_zvec_cvec(n, z, x, y);
 @endcode
 @see ne_zc()
 @endif
 */
void ne_zvec_cvec(int n, int *z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ne_zc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_cd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_cvec_dvec(n, z, x, y);
 @endcode
 @see ne_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_cd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_cd() に従う。判定値の丸めなし。
 @code{.c}
 ne_cvec_dvec(n, z, x, y);
 @endcode
 @see ne_cd()
 @endif
 */
void ne_cvec_dvec(int n, int *z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=ne_cd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_dc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_dvec_cvec(n, z, x, y);
 @endcode
 @see ne_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_dc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_dc() に従う。判定値の丸めなし。
 @code{.c}
 ne_dvec_cvec(n, z, x, y);
 @endcode
 @see ne_dc()
 @endif
 */
void ne_dvec_cvec(int n, int *z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ne_dc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_cc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_cvec_cvec(n, z, x, y);
 @endcode
 @see gt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_cc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_cc() に従う。判定値の丸めなし。
 @code{.c}
 gt_cvec_cvec(n, z, x, y);
 @endcode
 @see gt_cc()
 @endif
 */
void gt_cvec_cvec(int n, int *z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=gt_cc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_cr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_cvec_rvec(n, z, x, y);
 @endcode
 @see gt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_cr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_cr() に従う。判定値の丸めなし。
 @code{.c}
 gt_cvec_rvec(n, z, x, y);
 @endcode
 @see gt_cr()
 @endif
 */
void gt_cvec_rvec(int n, int *z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=gt_cr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_rc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_rvec_cvec(n, z, x, y);
 @endcode
 @see gt_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_rc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_rc() に従う。判定値の丸めなし。
 @code{.c}
 gt_rvec_cvec(n, z, x, y);
 @endcode
 @see gt_rc()
 @endif
 */
void gt_rvec_cvec(int n, int *z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=gt_rc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_cz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_cvec_zvec(n, z, x, y);
 @endcode
 @see gt_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_cz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_cz() に従う。判定値の丸めなし。
 @code{.c}
 gt_cvec_zvec(n, z, x, y);
 @endcode
 @see gt_cz()
 @endif
 */
void gt_cvec_zvec(int n, int *z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=gt_cz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_zc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_zvec_cvec(n, z, x, y);
 @endcode
 @see gt_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_zc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_zc() に従う。判定値の丸めなし。
 @code{.c}
 gt_zvec_cvec(n, z, x, y);
 @endcode
 @see gt_zc()
 @endif
 */
void gt_zvec_cvec(int n, int *z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=gt_zc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_cd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_cvec_dvec(n, z, x, y);
 @endcode
 @see gt_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_cd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_cd() に従う。判定値の丸めなし。
 @code{.c}
 gt_cvec_dvec(n, z, x, y);
 @endcode
 @see gt_cd()
 @endif
 */
void gt_cvec_dvec(int n, int *z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=gt_cd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_dc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_dvec_cvec(n, z, x, y);
 @endcode
 @see gt_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_dc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_dc() に従う。判定値の丸めなし。
 @code{.c}
 gt_dvec_cvec(n, z, x, y);
 @endcode
 @see gt_dc()
 @endif
 */
void gt_dvec_cvec(int n, int *z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=gt_dc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_cc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_cvec_cvec(n, z, x, y);
 @endcode
 @see ge_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_cc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_cc() に従う。判定値の丸めなし。
 @code{.c}
 ge_cvec_cvec(n, z, x, y);
 @endcode
 @see ge_cc()
 @endif
 */
void ge_cvec_cvec(int n, int *z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ge_cc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_cr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_cvec_rvec(n, z, x, y);
 @endcode
 @see ge_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_cr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_cr() に従う。判定値の丸めなし。
 @code{.c}
 ge_cvec_rvec(n, z, x, y);
 @endcode
 @see ge_cr()
 @endif
 */
void ge_cvec_rvec(int n, int *z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ge_cr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_rc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_rvec_cvec(n, z, x, y);
 @endcode
 @see ge_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_rc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_rc() に従う。判定値の丸めなし。
 @code{.c}
 ge_rvec_cvec(n, z, x, y);
 @endcode
 @see ge_rc()
 @endif
 */
void ge_rvec_cvec(int n, int *z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ge_rc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_cz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_cvec_zvec(n, z, x, y);
 @endcode
 @see ge_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_cz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_cz() に従う。判定値の丸めなし。
 @code{.c}
 ge_cvec_zvec(n, z, x, y);
 @endcode
 @see ge_cz()
 @endif
 */
void ge_cvec_zvec(int n, int *z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=ge_cz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_zc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_zvec_cvec(n, z, x, y);
 @endcode
 @see ge_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_zc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_zc() に従う。判定値の丸めなし。
 @code{.c}
 ge_zvec_cvec(n, z, x, y);
 @endcode
 @see ge_zc()
 @endif
 */
void ge_zvec_cvec(int n, int *z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ge_zc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_cd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_cvec_dvec(n, z, x, y);
 @endcode
 @see ge_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_cd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_cd() に従う。判定値の丸めなし。
 @code{.c}
 ge_cvec_dvec(n, z, x, y);
 @endcode
 @see ge_cd()
 @endif
 */
void ge_cvec_dvec(int n, int *z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=ge_cd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_dc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_dvec_cvec(n, z, x, y);
 @endcode
 @see ge_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_dc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_dc() に従う。判定値の丸めなし。
 @code{.c}
 ge_dvec_cvec(n, z, x, y);
 @endcode
 @see ge_dc()
 @endif
 */
void ge_dvec_cvec(int n, int *z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ge_dc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_cc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_cvec_cvec(n, z, x, y);
 @endcode
 @see lt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_cc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_cc() に従う。判定値の丸めなし。
 @code{.c}
 lt_cvec_cvec(n, z, x, y);
 @endcode
 @see lt_cc()
 @endif
 */
void lt_cvec_cvec(int n, int *z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=lt_cc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_cr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_cvec_rvec(n, z, x, y);
 @endcode
 @see lt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_cr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_cr() に従う。判定値の丸めなし。
 @code{.c}
 lt_cvec_rvec(n, z, x, y);
 @endcode
 @see lt_cr()
 @endif
 */
void lt_cvec_rvec(int n, int *z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=lt_cr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_rc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_rvec_cvec(n, z, x, y);
 @endcode
 @see lt_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_rc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_rc() に従う。判定値の丸めなし。
 @code{.c}
 lt_rvec_cvec(n, z, x, y);
 @endcode
 @see lt_rc()
 @endif
 */
void lt_rvec_cvec(int n, int *z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=lt_rc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_cz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_cvec_zvec(n, z, x, y);
 @endcode
 @see lt_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_cz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_cz() に従う。判定値の丸めなし。
 @code{.c}
 lt_cvec_zvec(n, z, x, y);
 @endcode
 @see lt_cz()
 @endif
 */
void lt_cvec_zvec(int n, int *z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=lt_cz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_zc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_zvec_cvec(n, z, x, y);
 @endcode
 @see lt_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_zc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_zc() に従う。判定値の丸めなし。
 @code{.c}
 lt_zvec_cvec(n, z, x, y);
 @endcode
 @see lt_zc()
 @endif
 */
void lt_zvec_cvec(int n, int *z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=lt_zc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_cd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_cvec_dvec(n, z, x, y);
 @endcode
 @see lt_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_cd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_cd() に従う。判定値の丸めなし。
 @code{.c}
 lt_cvec_dvec(n, z, x, y);
 @endcode
 @see lt_cd()
 @endif
 */
void lt_cvec_dvec(int n, int *z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=lt_cd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_dc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_dvec_cvec(n, z, x, y);
 @endcode
 @see lt_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_dc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_dc() に従う。判定値の丸めなし。
 @code{.c}
 lt_dvec_cvec(n, z, x, y);
 @endcode
 @see lt_dc()
 @endif
 */
void lt_dvec_cvec(int n, int *z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=lt_dc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_cc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_cvec_cvec(n, z, x, y);
 @endcode
 @see le_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_cc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_cc() に従う。判定値の丸めなし。
 @code{.c}
 le_cvec_cvec(n, z, x, y);
 @endcode
 @see le_cc()
 @endif
 */
void le_cvec_cvec(int n, int *z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=le_cc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_cr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_cvec_rvec(n, z, x, y);
 @endcode
 @see le_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_cr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_cr() に従う。判定値の丸めなし。
 @code{.c}
 le_cvec_rvec(n, z, x, y);
 @endcode
 @see le_cr()
 @endif
 */
void le_cvec_rvec(int n, int *z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=le_cr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_rc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_rvec_cvec(n, z, x, y);
 @endcode
 @see le_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_rc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_rc() に従う。判定値の丸めなし。
 @code{.c}
 le_rvec_cvec(n, z, x, y);
 @endcode
 @see le_rc()
 @endif
 */
void le_rvec_cvec(int n, int *z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=le_rc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_cz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_cvec_zvec(n, z, x, y);
 @endcode
 @see le_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_cz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_cz() に従う。判定値の丸めなし。
 @code{.c}
 le_cvec_zvec(n, z, x, y);
 @endcode
 @see le_cz()
 @endif
 */
void le_cvec_zvec(int n, int *z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=le_cz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_zc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_zvec_cvec(n, z, x, y);
 @endcode
 @see le_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_zc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_zc() に従う。判定値の丸めなし。
 @code{.c}
 le_zvec_cvec(n, z, x, y);
 @endcode
 @see le_zc()
 @endif
 */
void le_zvec_cvec(int n, int *z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=le_zc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_cd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_cvec_dvec(n, z, x, y);
 @endcode
 @see le_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_cd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_cd() に従う。判定値の丸めなし。
 @code{.c}
 le_cvec_dvec(n, z, x, y);
 @endcode
 @see le_cd()
 @endif
 */
void le_cvec_dvec(int n, int *z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=le_cd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_dc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_dvec_cvec(n, z, x, y);
 @endcode
 @see le_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_dc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_dc() に従う。判定値の丸めなし。
 @code{.c}
 le_dvec_cvec(n, z, x, y);
 @endcode
 @see le_dc()
 @endif
 */
void le_dvec_cvec(int n, int *z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=le_dc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_cc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_cvec_cscalar(n, z, x, y);
 @endcode
 @see eq_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_cc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_cc() に従う。判定値の丸めなし。
 @code{.c}
 eq_cvec_cscalar(n, z, x, y);
 @endcode
 @see eq_cc()
 @endif
 */
void eq_cvec_cscalar(int n, int *z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=eq_cc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_cr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_cvec_rscalar(n, z, x, y);
 @endcode
 @see eq_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_cr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_cr() に従う。判定値の丸めなし。
 @code{.c}
 eq_cvec_rscalar(n, z, x, y);
 @endcode
 @see eq_cr()
 @endif
 */
void eq_cvec_rscalar(int n, int *z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=eq_cr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_rc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_rvec_cscalar(n, z, x, y);
 @endcode
 @see eq_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_rc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_rc() に従う。判定値の丸めなし。
 @code{.c}
 eq_rvec_cscalar(n, z, x, y);
 @endcode
 @see eq_rc()
 @endif
 */
void eq_rvec_cscalar(int n, int *z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=eq_rc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_cz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_cvec_zscalar(n, z, x, y);
 @endcode
 @see eq_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_cz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_cz() に従う。判定値の丸めなし。
 @code{.c}
 eq_cvec_zscalar(n, z, x, y);
 @endcode
 @see eq_cz()
 @endif
 */
void eq_cvec_zscalar(int n, int *z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=eq_cz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_zc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_zvec_cscalar(n, z, x, y);
 @endcode
 @see eq_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_zc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_zc() に従う。判定値の丸めなし。
 @code{.c}
 eq_zvec_cscalar(n, z, x, y);
 @endcode
 @see eq_zc()
 @endif
 */
void eq_zvec_cscalar(int n, int *z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=eq_zc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_cd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_cvec_dscalar(n, z, x, y);
 @endcode
 @see eq_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_cd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_cd() に従う。判定値の丸めなし。
 @code{.c}
 eq_cvec_dscalar(n, z, x, y);
 @endcode
 @see eq_cd()
 @endif
 */
void eq_cvec_dscalar(int n, int *z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=eq_cd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_dc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_dvec_cscalar(n, z, x, y);
 @endcode
 @see eq_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_dc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_dc() に従う。判定値の丸めなし。
 @code{.c}
 eq_dvec_cscalar(n, z, x, y);
 @endcode
 @see eq_dc()
 @endif
 */
void eq_dvec_cscalar(int n, int *z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=eq_dc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_cc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_cvec_cscalar(n, z, x, y);
 @endcode
 @see ne_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_cc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_cc() に従う。判定値の丸めなし。
 @code{.c}
 ne_cvec_cscalar(n, z, x, y);
 @endcode
 @see ne_cc()
 @endif
 */
void ne_cvec_cscalar(int n, int *z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ne_cc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_cr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_cvec_rscalar(n, z, x, y);
 @endcode
 @see ne_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_cr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_cr() に従う。判定値の丸めなし。
 @code{.c}
 ne_cvec_rscalar(n, z, x, y);
 @endcode
 @see ne_cr()
 @endif
 */
void ne_cvec_rscalar(int n, int *z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ne_cr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_rc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_rvec_cscalar(n, z, x, y);
 @endcode
 @see ne_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_rc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_rc() に従う。判定値の丸めなし。
 @code{.c}
 ne_rvec_cscalar(n, z, x, y);
 @endcode
 @see ne_rc()
 @endif
 */
void ne_rvec_cscalar(int n, int *z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ne_rc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_cz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_cvec_zscalar(n, z, x, y);
 @endcode
 @see ne_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_cz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_cz() に従う。判定値の丸めなし。
 @code{.c}
 ne_cvec_zscalar(n, z, x, y);
 @endcode
 @see ne_cz()
 @endif
 */
void ne_cvec_zscalar(int n, int *z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=ne_cz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_zc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_zvec_cscalar(n, z, x, y);
 @endcode
 @see ne_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_zc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_zc() に従う。判定値の丸めなし。
 @code{.c}
 ne_zvec_cscalar(n, z, x, y);
 @endcode
 @see ne_zc()
 @endif
 */
void ne_zvec_cscalar(int n, int *z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ne_zc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_cd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_cvec_dscalar(n, z, x, y);
 @endcode
 @see ne_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_cd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_cd() に従う。判定値の丸めなし。
 @code{.c}
 ne_cvec_dscalar(n, z, x, y);
 @endcode
 @see ne_cd()
 @endif
 */
void ne_cvec_dscalar(int n, int *z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=ne_cd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_dc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_dvec_cscalar(n, z, x, y);
 @endcode
 @see ne_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_dc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_dc() に従う。判定値の丸めなし。
 @code{.c}
 ne_dvec_cscalar(n, z, x, y);
 @endcode
 @see ne_dc()
 @endif
 */
void ne_dvec_cscalar(int n, int *z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ne_dc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_cc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_cvec_cscalar(n, z, x, y);
 @endcode
 @see gt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_cc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_cc() に従う。判定値の丸めなし。
 @code{.c}
 gt_cvec_cscalar(n, z, x, y);
 @endcode
 @see gt_cc()
 @endif
 */
void gt_cvec_cscalar(int n, int *z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=gt_cc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_cr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_cvec_rscalar(n, z, x, y);
 @endcode
 @see gt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_cr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_cr() に従う。判定値の丸めなし。
 @code{.c}
 gt_cvec_rscalar(n, z, x, y);
 @endcode
 @see gt_cr()
 @endif
 */
void gt_cvec_rscalar(int n, int *z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=gt_cr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_rc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_rvec_cscalar(n, z, x, y);
 @endcode
 @see gt_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_rc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_rc() に従う。判定値の丸めなし。
 @code{.c}
 gt_rvec_cscalar(n, z, x, y);
 @endcode
 @see gt_rc()
 @endif
 */
void gt_rvec_cscalar(int n, int *z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=gt_rc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_cz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_cvec_zscalar(n, z, x, y);
 @endcode
 @see gt_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_cz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_cz() に従う。判定値の丸めなし。
 @code{.c}
 gt_cvec_zscalar(n, z, x, y);
 @endcode
 @see gt_cz()
 @endif
 */
void gt_cvec_zscalar(int n, int *z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=gt_cz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_zc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_zvec_cscalar(n, z, x, y);
 @endcode
 @see gt_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_zc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_zc() に従う。判定値の丸めなし。
 @code{.c}
 gt_zvec_cscalar(n, z, x, y);
 @endcode
 @see gt_zc()
 @endif
 */
void gt_zvec_cscalar(int n, int *z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=gt_zc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_cd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_cvec_dscalar(n, z, x, y);
 @endcode
 @see gt_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_cd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_cd() に従う。判定値の丸めなし。
 @code{.c}
 gt_cvec_dscalar(n, z, x, y);
 @endcode
 @see gt_cd()
 @endif
 */
void gt_cvec_dscalar(int n, int *z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=gt_cd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_dc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_dvec_cscalar(n, z, x, y);
 @endcode
 @see gt_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_dc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_dc() に従う。判定値の丸めなし。
 @code{.c}
 gt_dvec_cscalar(n, z, x, y);
 @endcode
 @see gt_dc()
 @endif
 */
void gt_dvec_cscalar(int n, int *z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=gt_dc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_cc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_cvec_cscalar(n, z, x, y);
 @endcode
 @see ge_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_cc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_cc() に従う。判定値の丸めなし。
 @code{.c}
 ge_cvec_cscalar(n, z, x, y);
 @endcode
 @see ge_cc()
 @endif
 */
void ge_cvec_cscalar(int n, int *z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ge_cc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_cr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_cvec_rscalar(n, z, x, y);
 @endcode
 @see ge_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_cr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_cr() に従う。判定値の丸めなし。
 @code{.c}
 ge_cvec_rscalar(n, z, x, y);
 @endcode
 @see ge_cr()
 @endif
 */
void ge_cvec_rscalar(int n, int *z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ge_cr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_rc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_rvec_cscalar(n, z, x, y);
 @endcode
 @see ge_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_rc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_rc() に従う。判定値の丸めなし。
 @code{.c}
 ge_rvec_cscalar(n, z, x, y);
 @endcode
 @see ge_rc()
 @endif
 */
void ge_rvec_cscalar(int n, int *z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ge_rc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_cz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_cvec_zscalar(n, z, x, y);
 @endcode
 @see ge_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_cz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_cz() に従う。判定値の丸めなし。
 @code{.c}
 ge_cvec_zscalar(n, z, x, y);
 @endcode
 @see ge_cz()
 @endif
 */
void ge_cvec_zscalar(int n, int *z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=ge_cz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_zc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_zvec_cscalar(n, z, x, y);
 @endcode
 @see ge_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_zc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_zc() に従う。判定値の丸めなし。
 @code{.c}
 ge_zvec_cscalar(n, z, x, y);
 @endcode
 @see ge_zc()
 @endif
 */
void ge_zvec_cscalar(int n, int *z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ge_zc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_cd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_cvec_dscalar(n, z, x, y);
 @endcode
 @see ge_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_cd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_cd() に従う。判定値の丸めなし。
 @code{.c}
 ge_cvec_dscalar(n, z, x, y);
 @endcode
 @see ge_cd()
 @endif
 */
void ge_cvec_dscalar(int n, int *z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=ge_cd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_dc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_dvec_cscalar(n, z, x, y);
 @endcode
 @see ge_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_dc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_dc() に従う。判定値の丸めなし。
 @code{.c}
 ge_dvec_cscalar(n, z, x, y);
 @endcode
 @see ge_dc()
 @endif
 */
void ge_dvec_cscalar(int n, int *z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ge_dc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_cc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_cvec_cscalar(n, z, x, y);
 @endcode
 @see lt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_cc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_cc() に従う。判定値の丸めなし。
 @code{.c}
 lt_cvec_cscalar(n, z, x, y);
 @endcode
 @see lt_cc()
 @endif
 */
void lt_cvec_cscalar(int n, int *z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=lt_cc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_cr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_cvec_rscalar(n, z, x, y);
 @endcode
 @see lt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_cr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_cr() に従う。判定値の丸めなし。
 @code{.c}
 lt_cvec_rscalar(n, z, x, y);
 @endcode
 @see lt_cr()
 @endif
 */
void lt_cvec_rscalar(int n, int *z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=lt_cr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_rc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_rvec_cscalar(n, z, x, y);
 @endcode
 @see lt_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_rc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_rc() に従う。判定値の丸めなし。
 @code{.c}
 lt_rvec_cscalar(n, z, x, y);
 @endcode
 @see lt_rc()
 @endif
 */
void lt_rvec_cscalar(int n, int *z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=lt_rc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_cz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_cvec_zscalar(n, z, x, y);
 @endcode
 @see lt_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_cz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_cz() に従う。判定値の丸めなし。
 @code{.c}
 lt_cvec_zscalar(n, z, x, y);
 @endcode
 @see lt_cz()
 @endif
 */
void lt_cvec_zscalar(int n, int *z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=lt_cz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_zc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_zvec_cscalar(n, z, x, y);
 @endcode
 @see lt_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_zc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_zc() に従う。判定値の丸めなし。
 @code{.c}
 lt_zvec_cscalar(n, z, x, y);
 @endcode
 @see lt_zc()
 @endif
 */
void lt_zvec_cscalar(int n, int *z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=lt_zc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_cd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_cvec_dscalar(n, z, x, y);
 @endcode
 @see lt_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_cd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_cd() に従う。判定値の丸めなし。
 @code{.c}
 lt_cvec_dscalar(n, z, x, y);
 @endcode
 @see lt_cd()
 @endif
 */
void lt_cvec_dscalar(int n, int *z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=lt_cd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_dc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_dvec_cscalar(n, z, x, y);
 @endcode
 @see lt_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_dc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_dc() に従う。判定値の丸めなし。
 @code{.c}
 lt_dvec_cscalar(n, z, x, y);
 @endcode
 @see lt_dc()
 @endif
 */
void lt_dvec_cscalar(int n, int *z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=lt_dc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_cc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_cvec_cscalar(n, z, x, y);
 @endcode
 @see le_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_cc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_cc() に従う。判定値の丸めなし。
 @code{.c}
 le_cvec_cscalar(n, z, x, y);
 @endcode
 @see le_cc()
 @endif
 */
void le_cvec_cscalar(int n, int *z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=le_cc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_cr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_cvec_rscalar(n, z, x, y);
 @endcode
 @see le_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_cr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_cr() に従う。判定値の丸めなし。
 @code{.c}
 le_cvec_rscalar(n, z, x, y);
 @endcode
 @see le_cr()
 @endif
 */
void le_cvec_rscalar(int n, int *z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=le_cr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_rc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_rvec_cscalar(n, z, x, y);
 @endcode
 @see le_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_rc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_rc() に従う。判定値の丸めなし。
 @code{.c}
 le_rvec_cscalar(n, z, x, y);
 @endcode
 @see le_rc()
 @endif
 */
void le_rvec_cscalar(int n, int *z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=le_rc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_cz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_cvec_zscalar(n, z, x, y);
 @endcode
 @see le_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_cz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_cz() に従う。判定値の丸めなし。
 @code{.c}
 le_cvec_zscalar(n, z, x, y);
 @endcode
 @see le_cz()
 @endif
 */
void le_cvec_zscalar(int n, int *z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=le_cz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_zc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_zvec_cscalar(n, z, x, y);
 @endcode
 @see le_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_zc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_zc() に従う。判定値の丸めなし。
 @code{.c}
 le_zvec_cscalar(n, z, x, y);
 @endcode
 @see le_zc()
 @endif
 */
void le_zvec_cscalar(int n, int *z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=le_zc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_cd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_cvec_dscalar(n, z, x, y);
 @endcode
 @see le_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_cd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_cd() に従う。判定値の丸めなし。
 @code{.c}
 le_cvec_dscalar(n, z, x, y);
 @endcode
 @see le_cd()
 @endif
 */
void le_cvec_dscalar(int n, int *z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=le_cd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_dc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_dvec_cscalar(n, z, x, y);
 @endcode
 @see le_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_dc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_dc() に従う。判定値の丸めなし。
 @code{.c}
 le_dvec_cscalar(n, z, x, y);
 @endcode
 @see le_dc()
 @endif
 */
void le_dvec_cscalar(int n, int *z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=le_dc(x[i],y); }}



/** @} */

////////////////////////////////////////////////////////////////////////




////////////////////////////////////////////////////////////////////////

/** @name */
/** @{ */
/** @} */

////////////////////////////////////////////////////////////////////////


//EOF
