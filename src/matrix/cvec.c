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

#define FR(F)     (libis_func_retain(F))

/////////////////////////////////////////////////////

#define FILE_NAME_LENGTH_MAX 100000

/////////////////////////////////////////////////////

/** @name cmulti型のベクトルの初期化に関する関数 */
/** @{ */

/**
 @if en
 @brief Allocate element storage.
 @param[in] n Number of elements.
 @return Owned storage. An empty allocation may return NULL. Release with libis_cvec_free() using the same dimensions.
 @details Initialize all components to NaN at the MPFR default precision. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 cmulti ** result = libis_cvec_allocate(n);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief 要素領域を確保。
 @param[in] n 要素数。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_cvec_free() を呼んで解放する。
 @details 全成分を MPFR の既定精度の NaN で初期化する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti ** result = libis_cvec_allocate(n);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
cmulti **libis_cvec_allocate(int n)
{
  cmulti **x=libis_try_complexes(n,mpfr_get_default_prec(),NULL,NULL);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate element storage.
 @param[in] n Number of elements.
 @param[in] prec Valid significand precision in bits.
 @return Owned storage. An empty allocation may return NULL. Release with libis_cvec_free() using the same dimensions.
 @details Initialize all components to NaN. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @details The precision of each allocated entry is prec bits.
 @code{.c}
 cmulti ** result = libis_cvec_allocate_prec(n, prec);
 @endcode
 @see cvec.c
 @else
 @brief 要素領域を確保。
 @param[in] n 要素数。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_cvec_free() を呼んで解放する。
 @details 全成分を NaN で初期化する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @details 各要素の確保時の精度は prec ビット。
 @code{.c}
 cmulti ** result = libis_cvec_allocate_prec(n, prec);
 @endcode
 @see cvec.c
 @endif
 */
cmulti **libis_cvec_allocate_prec(int n, int prec)
{
  cmulti **x=libis_try_complexes(n,prec,NULL,NULL);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Number of elements.
 @param[in] y Input y.
 @return Owned storage. An empty allocation may return NULL. Release with libis_cvec_free() using the same dimensions.
 @details Copy values and their individual precisions into independent storage. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 cmulti ** result = libis_cvec_allocate_clone_cvec(n, y);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief 独立した複製を確保。
 @param[in] n 要素数。
 @param[in] y 入力 y。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_cvec_free() を呼んで解放する。
 @details 値と各成分の精度を独立した領域に複製する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti ** result = libis_cvec_allocate_clone_cvec(n, y);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
cmulti **libis_cvec_allocate_clone_cvec(int n, cmulti **y)
{
  if(n && !y) LIBIS_FAIL();
  cmulti **x=libis_try_complexes(n,mpfr_get_default_prec(),y,NULL);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Number of elements.
 @param[in] y Input y.
 @return Owned storage. An empty allocation may return NULL. Release with libis_cvec_free() using the same dimensions.
 @details Copy values and their individual precisions into independent storage. Imaginary parts are zero at the MPFR default precision. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 cmulti ** result = libis_cvec_allocate_clone_rvec(n, y);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief 独立した複製を確保。
 @param[in] n 要素数。
 @param[in] y 入力 y。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_cvec_free() を呼んで解放する。
 @details 値と各成分の精度を独立した領域に複製する。 虚部には MPFR の既定精度で 0 を設定する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti ** result = libis_cvec_allocate_clone_rvec(n, y);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
cmulti **libis_cvec_allocate_clone_rvec(int n, rmulti **y)
{
  if(n && !y) LIBIS_FAIL();
  cmulti **x=libis_try_complexes(n,mpfr_get_default_prec(),NULL,y);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Release the allocation.
 @param[in] n Number of elements.
 @param[in] x Original allocation or NULL. Pass the original dimensions.
 @return NULL. All aliases become invalid.
 @details Release each element and then the pointer array.
 @code{.c}
 cmulti ** result = libis_cvec_free(n, x);
 @endcode
 @see libis_cmfree()
 @else
 @brief 確保した領域を解放。
 @param[in] n 要素数。
 @param[in] x 確保した領域または NULL。寸法は確保時と同じ値を渡す。
 @return NULL。別名参照も無効になる。
 @details 全要素を解放してからポインタ配列を解放する。
 @code{.c}
 cmulti ** result = libis_cvec_free(n, x);
 @endcode
 @see libis_cmfree()
 @endif
 */
cmulti **libis_cvec_free(int n, cmulti **x)
{
  int i;
  if(x==NULL) return NULL;
  for(i=0; i<n; i++){ x[i]=libis_cmfree(x[i]); }
  free(x);
  x=NULL;
  return x;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cround(x[i],prec)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] x Initial value and updated result.
 @param[in] prec New precision in bits.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cround().
 @code{.c}
 libis_cvec_round_cvec(n, x, prec);
 @endcode
 @see libis_cround()
 @else
 @brief `0 <= i < n` の各添字で `libis_cround(x[i],prec)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] x 初期値と更新結果。
 @param[in] prec 変更後の精度（ビット）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cround() に従う。
 @code{.c}
 libis_cvec_round_cvec(n, x, prec);
 @endcode
 @see libis_cround()
 @endif
 */
void libis_cvec_round_cvec(int n, cmulti **x, int prec)
{
  int i;
  for(i=0; i<n; i++){ libis_cround(x[i],prec); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cclone_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cclone_c().
 @code{.c}
 libis_cvec_clone_cvec(n, y, x);
 @endcode
 @see libis_cclone_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_cclone_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cclone_c() に従う。
 @code{.c}
 libis_cvec_clone_cvec(n, y, x);
 @endcode
 @see libis_cclone_c()
 @endif
 */
void libis_cvec_clone_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cclone_c(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cclone_c(y[i],x[I[i]])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] I Valid zero-based indices.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cclone_c().
 @code{.c}
 libis_cvec_clone_cvec_index(n, y, x, I);
 @endcode
 @see libis_cclone_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_cclone_c(y[i],x[I[i]])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] I 範囲内の添字列（0 始まり）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cclone_c() に従う。
 @code{.c}
 libis_cvec_clone_cvec_index(n, y, x, I);
 @endcode
 @see libis_cclone_c()
 @endif
 */
void libis_cvec_clone_cvec_index(int n, cmulti **y, cmulti **x, int *I)
{
  int i;
  for(i=0; i<n; i++){ libis_cclone_c(y[i],x[I[i]]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cclone_c(y[I[i]],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] I Valid zero-based indices.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cclone_c().
 @code{.c}
 libis_cvec_index_clone_cvec(n, y, I, x);
 @endcode
 @see libis_cclone_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_cclone_c(y[I[i]],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cclone_c() に従う。
 @code{.c}
 libis_cvec_index_clone_cvec(n, y, I, x);
 @endcode
 @see libis_cclone_c()
 @endif
 */
void libis_cvec_index_clone_cvec(int n, cmulti **y, int *I, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cclone_c(y[I[i]],x[i]); }
}

/**
 @if en
 @brief Copy real values and their precision. Set imaginary parts to zero without changing their precision. For `0 <= i < n`, evaluate `libis_cclone_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cclone_r().
 @code{.c}
 libis_cvec_clone_rvec(n, y, x);
 @endcode
 @see libis_cclone_r()
 @else
 @brief 実部には値と精度を複製し、虚部は精度を変えずに 0 にする。`0 <= i < n` の各添字で `libis_cclone_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cclone_r() に従う。
 @code{.c}
 libis_cvec_clone_rvec(n, y, x);
 @endcode
 @see libis_cclone_r()
 @endif
 */
void libis_cvec_clone_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cclone_r(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cclone_rr(y[i],x_r[i],x_i[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x_r Input array indexed in the expression.
 @param[in] x_i Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cclone_rr().
 @code{.c}
 libis_cvec_clone_rvec_rvec(n, y, x_r, x_i);
 @endcode
 @see libis_cclone_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_cclone_rr(y[i],x_r[i],x_i[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x_r 式中の添字で参照する入力配列。
 @param[in] x_i 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cclone_rr() に従う。
 @code{.c}
 libis_cvec_clone_rvec_rvec(n, y, x_r, x_i);
 @endcode
 @see libis_cclone_rr()
 @endif
 */
void libis_cvec_clone_rvec_rvec(int n, cmulti **y, rmulti **x_r, rmulti **x_i)
{
  int i;
  for(i=0; i<n; i++){ libis_cclone_rr(y[i],x_r[i],x_i[i]); }
}

/**
 @if en
 @brief Exchange. For `0 <= i < n`, evaluate `libis_cswap(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] x Initial value and updated result.
 @param[in,out] y Initial value and updated result.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cswap().
 @code{.c}
 libis_cvec_swap(n, x, y);
 @endcode
 @see libis_cswap()
 @else
 @brief 交換。`0 <= i < n` の各添字で `libis_cswap(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] x 初期値と更新結果。
 @param[in,out] y 初期値と更新結果。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cswap() に従う。
 @code{.c}
 libis_cvec_swap(n, x, y);
 @endcode
 @see libis_cswap()
 @endif
 */
void libis_cvec_swap(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_cswap(x[i],y[i]); }
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型のベクトルのメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=libis_cget_prec(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cget_prec().
 @code{.c}
 libis_cvec_get_prec(n, p, x);
 @endcode
 @see libis_cget_prec()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=libis_cget_prec(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cget_prec() に従う。
 @code{.c}
 libis_cvec_get_prec(n, p, x);
 @endcode
 @see libis_cget_prec()
 @endif
 */
void libis_cvec_get_prec(int n, int *p, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ p[i]=libis_cget_prec(x[i]); }
}

/**
 @if en
 @brief Largest significand precision in bits.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Largest significand precision in bits (int). Return 0 for an empty vector.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_get_prec_max(n, x);
 @endcode
 @see libis_cget_prec()
 @else
 @brief 仮数精度の最大値（ビット）。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 仮数精度の最大値（ビット）（int）。 空ベクトルでは 0 を返す。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_get_prec_max(n, x);
 @endcode
 @see libis_cget_prec()
 @endif
 */
int libis_cvec_get_prec_max(int n, cmulti **x)
{
  if(n<=0) return 0;
  int value,p,i=0;
  value=libis_cget_prec(x[i]);
  for(i=1; i<n; i++){
    p=libis_cget_prec(x[i]);
    if(p>=value){ value=p; }
  }
  return value;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=libis_rget_sgn(C_R(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rget_sgn().
 @code{.c}
 libis_cvec_get_real_sgn(n, p, x);
 @endcode
 @see libis_rget_sgn()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=libis_rget_sgn(C_R(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rget_sgn() に従う。
 @code{.c}
 libis_cvec_get_real_sgn(n, p, x);
 @endcode
 @see libis_rget_sgn()
 @endif
 */
void libis_cvec_get_real_sgn(int n, int *p, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ p[i]=libis_rget_sgn(C_R(x[i])); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=libis_cget_exp(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cget_exp().
 @code{.c}
 libis_cvec_get_exp(n, p, x);
 @endcode
 @see libis_cget_exp()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=libis_cget_exp(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cget_exp() に従う。
 @code{.c}
 libis_cvec_get_exp(n, p, x);
 @endcode
 @see libis_cget_exp()
 @endif
 */
void libis_cvec_get_exp(int n, int *p, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ p[i]=libis_cget_exp(x[i]); }
}

/**
 @if en
 @brief Largest element exponent.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Largest element exponent (int). Return 0 for an empty vector.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_get_exp_max(n, x);
 @endcode
 @see libis_cget_exp()
 @else
 @brief 要素の指数の最大値。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 要素の指数の最大値（int）。 空ベクトルでは 0 を返す。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_get_exp_max(n, x);
 @endcode
 @see libis_cget_exp()
 @endif
 */
int libis_cvec_get_exp_max(int n, cmulti **x)
{
  if(n<=0) return 0;
  int value,p,i=0;
  value=libis_cget_exp(x[i]);
  for(i=1; i<n; i++){
    p=libis_cget_exp(x[i]);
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_is_number(n, x);
 @endcode
 @see libis_cis_number()
 @else
 @brief 全要素の数値判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 全要素の数値判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_is_number(n, x);
 @endcode
 @see libis_cis_number()
 @endif
 */
int libis_cvec_is_number(int n, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_cis_number(x[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Detect NaN.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Detect NaN (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_has_nan(n, x);
 @endcode
 @see libis_cis_nan()
 @else
 @brief NaN を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return NaN を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_has_nan(n, x);
 @endcode
 @see libis_cis_nan()
 @endif
 */
int libis_cvec_has_nan(int n, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(libis_cis_nan(x[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Find a NaN in x paired with a finite y.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Find a NaN in x paired with a finite y (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_has_nan_finite(n, x, y);
 @endcode
 @see libis_cis_nan(), libis_cis_finite()
 @else
 @brief x が NaN で y が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return x が NaN で y が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_has_nan_finite(n, x, y);
 @endcode
 @see libis_cis_nan(), libis_cis_finite()
 @endif
 */
int libis_cvec_has_nan_finite(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(libis_cis_nan(x[i]) && libis_cis_finite(y[i])){ return 1; } }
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see libis_cis_nan(), libis_cis_finite()
 @else
 @brief x が NaN で y と z が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @param[in] z 入力 z。
 @return x が NaN で y と z が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see libis_cis_nan(), libis_cis_finite()
 @endif
 */
int libis_cvec_has_nan_finite_finite(int n, cmulti **x, cmulti **y, cmulti **z)
{
  int i;
  for(i=0; i<n; i++){ if(libis_cis_nan(x[i]) && libis_cis_finite(y[i]) && libis_cis_finite(z[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Check real-valued entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Check real-valued entries (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_is_real(n, x);
 @endcode
 @see libis_cis_real()
 @else
 @brief 実数値の判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 実数値の判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_is_real(n, x);
 @endcode
 @see libis_cis_real()
 @endif
 */
int libis_cvec_is_real(int n, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_cis_real(x[i])){ return 0; } }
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
 @param[in] name Optional display label (NULL to omit).
 @param[in] format Use f, e or g. Other codes select g.
 @param[in] digits Negative counts select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_print(n, x, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_cvec_get_svec(), libis_svec_print(), libis_svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。省略時は NULL。
 @param[in] format f、e、g のいずれか。その他は g。
 @param[in] digits 負の場合は 6。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_print(n, x, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_cvec_get_svec(), libis_svec_print(), libis_svec_free()
 @endif
 */
void libis_cvec_print(int n, cmulti **x, char *name, char format, int digits)
{
  char **s=NULL;
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=libis_svec_allocate(n);
  libis_cvec_get_svec(n,s,x,format,digits);
  libis_svec_print(n,s,name);
  s=libis_svec_free(n,s);
}

/**
 @if en
 @brief Print element precisions.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] name Optional display label (NULL to omit).
 @param[in] f One of aAbBeEfFgG, optionally preceded by one of UDNZYA. NULL or an invalid format selects g.
 @param[in] digits Digit count. Outside 0 through INT_MAX−8, use 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_print_prec(n, x, name, f, digits);
 @endcode
 @see mpfr_printf(), libis_rget_prec()
 @else
 @brief 要素精度を表示。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。省略時は NULL。
 @param[in] f aAbBeEfFgG の 1 字。前に UDNZYA の 1 字を付けてもよい。NULL や無効な書式は g。
 @param[in] digits 桁数。0 から INT_MAX−8 の範囲外なら 6。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_print_prec(n, x, name, f, digits);
 @endcode
 @see mpfr_printf(), libis_rget_prec()
 @endif
 */
void libis_cvec_print_prec(int n, cmulti **x, char *name, char *f, int digits)
{
  int i,k;
  char format[128];
  const char *code=f ? f : "";
  if(code[0] && code[1] && strchr("UDNZYA",code[0])) code++;
  if(!code[0] || code[1] || !strchr("aAbBeEfFgG",code[0])) f="g";
  if(digits<0 || digits>INT_MAX-8) digits=6;
  if(STR_EQ(f,"f") || STR_EQ(f,"F")){ k=3; }
  else if((strcmp(f,"e")==0) || (strcmp(f,"E")==0)){ k=8; }
  else{ k=3; }
  LIBIS_FORMAT(format,"%%%d.%dR%s %%%d.%dR%s [%%d] [%%d]\n",digits+k,digits,f,digits+k,digits,f);
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name ? name : ""); }
    else          { printf("NULL\n"); }
    return;
  }
  if(name!=NULL){ printf("%s\n",name); }
  if(x==NULL) return;
  for(i=0; i<n; i++){
    mpfr_printf(format,C_R(x[i]),C_I(x[i]),libis_rget_prec(C_R(x[i])),libis_rget_prec(C_I(x[i])));
  }
}

/**
 @if en
 @brief Print binary exponents component by component, showing zero as −Inf.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] name Optional display label (NULL to omit).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_print_exp(n, x, name);
 @endcode
 @see libis_ris_zero(), mpfr_printf(), libis_rget_exp()
 @else
 @brief 各成分の二進指数を表示。ゼロは −Inf と表示。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。省略時は NULL。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_print_exp(n, x, name);
 @endcode
 @see libis_ris_zero(), mpfr_printf(), libis_rget_exp()
 @endif
 */
void libis_cvec_print_exp(int n, cmulti **x, char *name)
{
  int i;
  if(x==NULL){
    if(name){ printf("%s=NULL\n",name); } else { puts("NULL"); }
    return;
  }
  if(name){ printf("%s\n",name); }
  for(i=0; i<n; i++){
    if(libis_ris_zero(C_R(x[i]))){
      mpfr_printf("-Inf ");
    }else{
      mpfr_printf("%4d ",libis_rget_exp(C_R(x[i])));
    }
    if(libis_ris_zero(C_I(x[i]))){
      mpfr_printf("-Inf\n");
    }else{
      mpfr_printf("%4d\n",libis_rget_exp(C_I(x[i])));
    }
  }
}


/**
 @if en
 @brief Write i + offset and the real and imaginary parts of x[i] on each line.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] digits Digit count.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_cvec_save(n, x, offset, digits, "%s", "vector.txt");
 @endcode
 @see mpfr_fprintf()
 @else
 @brief 各行に i + offset と x[i] の実部、虚部を書き出す。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] digits 桁数。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_cvec_save(n, x, offset, digits, "%s", "vector.txt");
 @endcode
 @see mpfr_fprintf()
 @endif
 */
void libis_cvec_save(int n, cmulti **x, int offset, int digits, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  char format[128];
  // file name
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); }
  // write
  LIBIS_FORMAT(format,"%%lld %%+.%dRe %%+.%dRe\n",digits,digits);
  for(i=0;i<n;i++){ if(mpfr_fprintf(fid,format,(long long)i+offset,C_R(x[i]),C_I(x[i]))<0){ ERROR_AT; LIBIS_FAIL(); } }
  // close
  if(fclose(fid)!=0){ LIBIS_FAIL(); }
}

/**
 @if en
 @brief Write the real and imaginary parts of each entry on one line without an index.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] digits Digit count.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_cvec_save_cplane(n, x, digits, "%s", "vector.txt");
 @endcode
 @see mpfr_fprintf()
 @else
 @brief 各要素の実部と虚部を添字なしで 1 行ずつ書き出す。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] digits 桁数。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_cvec_save_cplane(n, x, digits, "%s", "vector.txt");
 @endcode
 @see mpfr_fprintf()
 @endif
 */
void libis_cvec_save_cplane(int n, cmulti **x, int digits, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  char format[128];
  // file name
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); }
  // write
  LIBIS_FORMAT(format,"%%+.%dRe %%+.%dRe\n",digits,digits);
  for(i=0;i<n;i++){ if(mpfr_fprintf(fid,format,C_R(x[i]),C_I(x[i]))<0){ ERROR_AT; LIBIS_FAIL(); } }
  // close
  if(fclose(fid)!=0){ LIBIS_FAIL(); }
}

/**
 @if en
 @brief Read text data into existing storage. Pass one line per element to libis_cset_s without stripping indices.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_cvec_load(n, x, "%s", "vector.txt");
 @endcode
 @see libis_cset_s()
 @else
 @brief 既存領域へテキストデータを読込。 1要素につき1行を読み libis_cset_s に渡す。添字列は除去しない。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_cvec_load(n, x, "%s", "vector.txt");
 @endcode
 @see libis_cset_s()
 @endif
 */
void libis_cvec_load(int n, cmulti **x, char* fmt, ...)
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
  if((fid=fopen(fname,"r"))==0){ ERROR_EXIT("Cannot open file: %s\n",fname); }
  // real
  for(i=0;i<n;i++){
    if(fgets(str,100000,fid)==NULL){ ERROR_EXIT("Error in libis_cvec_load(), fgets(), fname=%s\n",fname); }
    libis_cset_s(x[i],str);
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
 libis_cvec_bin_save(n, x, "%s", "data.bin");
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
 libis_cvec_bin_save(n, x, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void libis_cvec_bin_save(int n, cmulti **x, char* fmt, ...)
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
 @return Owned storage. Check for NULL and release with libis_cvec_free().
 @details Format a path using a literal format such as "%s". Missing files and unrecognized or unsupported headers return NULL and zero the dimensions. Invalid sizes or data after an accepted header and close errors invoke LIBIS_FAIL.
 @code{.c}
 cmulti ** result = libis_cvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、libis_cvec_free() で解放する。
 @details 「%s」などの固定書式でパスを指定する。ファイルを開けない場合や形式が不明・未対応の場合は NULL を返し、寸法を 0 にする。形式認識後の寸法やデータの異常、またはクローズ失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 cmulti ** result = libis_cvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
cmulti **libis_cvec_bin_load(int *n, char* fmt, ...)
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
 @brief For `0 <= i < n`, evaluate `libis_cset_nan(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_nan().
 @code{.c}
 libis_cvec_set_nan(n, x);
 @endcode
 @see libis_cset_nan()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_nan(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_nan() に従う。
 @code{.c}
 libis_cvec_set_nan(n, x);
 @endcode
 @see libis_cset_nan()
 @endif
 */
void libis_cvec_set_nan(int n, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_nan(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_inf(x[i],rsgn,isgn)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] rsgn Shared across iterations.
 @param[in] isgn Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_inf().
 @code{.c}
 libis_cvec_set_inf(n, x, rsgn, isgn);
 @endcode
 @see libis_cset_inf()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_inf(x[i],rsgn,isgn)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] rsgn 全反復で共通の入力。
 @param[in] isgn 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_inf() に従う。
 @code{.c}
 libis_cvec_set_inf(n, x, rsgn, isgn);
 @endcode
 @see libis_cset_inf()
 @endif
 */
void libis_cvec_set_inf(int n, cmulti **x, int rsgn, int isgn)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_inf(x[i],rsgn,isgn); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_s(x[i],str[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] str Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_s().
 @code{.c}
 libis_cvec_set_svec(n, x, str);
 @endcode
 @see libis_cset_s()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_s(x[i],str[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] str 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_s() に従う。
 @code{.c}
 libis_cvec_set_svec(n, x, str);
 @endcode
 @see libis_cset_s()
 @endif
 */
void libis_cvec_set_svec(int n, cmulti **x, char **str)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_s(x[i],str[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_c().
 @code{.c}
 libis_cvec_set_cvec(n, y, x);
 @endcode
 @see libis_cset_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_c() に従う。
 @code{.c}
 libis_cvec_set_cvec(n, y, x);
 @endcode
 @see libis_cset_c()
 @endif
 */
void libis_cvec_set_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_c(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_z(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_z().
 @code{.c}
 libis_cvec_set_zvec(n, y, x);
 @endcode
 @see libis_cset_z()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_z(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_z() に従う。
 @code{.c}
 libis_cvec_set_zvec(n, y, x);
 @endcode
 @see libis_cset_z()
 @endif
 */
void libis_cvec_set_zvec(int n, cmulti **y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_z(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_d(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_d().
 @code{.c}
 libis_cvec_set_dvec(n, y, x);
 @endcode
 @see libis_cset_d()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_d(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_d() に従う。
 @code{.c}
 libis_cvec_set_dvec(n, y, x);
 @endcode
 @see libis_cset_d()
 @endif
 */
void libis_cvec_set_dvec(int n, cmulti **y, double *x)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_d(y[i],x[i]); }
}

// y=x
/**
 @if en
 @brief Keep only the real part. For `0 <= i < n`, evaluate `y[i]=libis_rget_d(C_R(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rget_d().
 @code{.c}
 libis_dvec_set_cvec(n, y, x);
 @endcode
 @see libis_rget_d()
 @else
 @brief 実部だけを取り出す。`0 <= i < n` の各添字で `y[i]=libis_rget_d(C_R(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rget_d() に従う。
 @code{.c}
 libis_dvec_set_cvec(n, y, x);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_dvec_set_cvec(int n, double *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_rget_d(C_R(x[i])); }
}

// y=x
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_cget_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cget_z().
 @code{.c}
 libis_zvec_set_cvec(n, y, x);
 @endcode
 @see libis_cget_z()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_cget_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cget_z() に従う。
 @code{.c}
 libis_zvec_set_cvec(n, y, x);
 @endcode
 @see libis_cget_z()
 @endif
 */
void libis_zvec_set_cvec(int n, dcomplex *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_cget_z(x[i]); }
}


/**
 @if en
 @brief Keep only the real part. For `0 <= i < n`, evaluate `libis_rset_r(y[i],C_R(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_r().
 @code{.c}
 libis_rvec_set_cvec(n, y, x);
 @endcode
 @see libis_rset_r()
 @else
 @brief 実部だけを取り出す。`0 <= i < n` の各添字で `libis_rset_r(y[i],C_R(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_r() に従う。
 @code{.c}
 libis_rvec_set_cvec(n, y, x);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rvec_set_cvec(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_r(y[i],C_R(x[i])); }
}


/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_r().
 @code{.c}
 libis_cvec_set_rvec(n, y, x);
 @endcode
 @see libis_cset_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_r() に従う。
 @code{.c}
 libis_cvec_set_rvec(n, y, x);
 @endcode
 @see libis_cset_r()
 @endif
 */
void libis_cvec_set_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_r(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_dd(y[i],x_r[i],x_i[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x_r Input array indexed in the expression.
 @param[in] x_i Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_dd().
 @code{.c}
 libis_cvec_set_dvec_dvec(n, y, x_r, x_i);
 @endcode
 @see libis_cset_dd()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_dd(y[i],x_r[i],x_i[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x_r 式中の添字で参照する入力配列。
 @param[in] x_i 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_dd() に従う。
 @code{.c}
 libis_cvec_set_dvec_dvec(n, y, x_r, x_i);
 @endcode
 @see libis_cset_dd()
 @endif
 */
void libis_cvec_set_dvec_dvec(int n, cmulti **y, double *x_r, double *x_i)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_dd(y[i],x_r[i],x_i[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_z(x[i],a)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_z().
 @code{.c}
 libis_cvec_set_all_z(n, x, a);
 @endcode
 @see libis_cset_z()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_z(x[i],a)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_z() に従う。
 @code{.c}
 libis_cvec_set_all_z(n, x, a);
 @endcode
 @see libis_cset_z()
 @endif
 */
void libis_cvec_set_all_z(int n, cmulti **x, dcomplex a)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_z(x[i],a); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_d(x[i],a)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_d().
 @code{.c}
 libis_cvec_set_all_d(n, x, a);
 @endcode
 @see libis_cset_d()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_d(x[i],a)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_d() に従う。
 @code{.c}
 libis_cvec_set_all_d(n, x, a);
 @endcode
 @see libis_cset_d()
 @endif
 */
void libis_cvec_set_all_d(int n, cmulti **x, double a)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_d(x[i],a); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_dd(x[i],a_r,a_i)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a_r Shared across iterations.
 @param[in] a_i Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_dd().
 @code{.c}
 libis_cvec_set_all_dd(n, x, a_r, a_i);
 @endcode
 @see libis_cset_dd()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_dd(x[i],a_r,a_i)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a_r 全反復で共通の入力。
 @param[in] a_i 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_dd() に従う。
 @code{.c}
 libis_cvec_set_all_dd(n, x, a_r, a_i);
 @endcode
 @see libis_cset_dd()
 @endif
 */
void libis_cvec_set_all_dd(int n, cmulti **x, double a_r, double a_i)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_dd(x[i],a_r,a_i); }
}

/**
 @if en
 @brief Fill with zeros.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_set_zeros(n, x);
 @endcode
 @see libis_cvec_set_all_d()
 @else
 @brief ゼロで埋める。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_set_zeros(n, x);
 @endcode
 @see libis_cvec_set_all_d()
 @endif
 */
void libis_cvec_set_zeros(int n, cmulti **x)
{
  libis_cvec_set_all_d(n,x,0);
}

/**
 @if en
 @brief Fill with ones.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_set_ones(n, x);
 @endcode
 @see libis_cvec_set_all_d()
 @else
 @brief 1 で埋める。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_set_ones(n, x);
 @endcode
 @see libis_cvec_set_all_d()
 @endif
 */
void libis_cvec_set_ones(int n, cmulti **x)
{
  libis_cvec_set_all_d(n,x,1);
}

/**
 @if en
 @brief Set coordinate vector e_k.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] k Zero-based position, 0 ≤ k < n.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_set_unit(n, x, k);
 @endcode
 @see libis_cvec_set_zeros(), libis_cset_d()
 @else
 @brief 第 k 基本ベクトルを設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] k 1 を置く位置。0 ≤ k < n。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_set_unit(n, x, k);
 @endcode
 @see libis_cvec_set_zeros(), libis_cset_d()
 @endif
 */
void libis_cvec_set_unit(int n, cmulti **x, int k)
{
  libis_cvec_set_zeros(n,x);
  libis_cset_d(x[k],1);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_d(x[i],i)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_d().
 @code{.c}
 libis_cvec_set_grid(n, x);
 @endcode
 @see libis_cset_d()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_d(x[i],i)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_d() に従う。
 @code{.c}
 libis_cvec_set_grid(n, x);
 @endcode
 @see libis_cset_d()
 @endif
 */
void libis_cvec_set_grid(int n, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_d(x[i],i); }
}

/**
 @if en
 @brief Scale random entries by a and add b to both components.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] a Input a.
 @param[in] b Input b.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_set_rand(n, x, a, b);
 @endcode
 @see libis_cset_rand(), libis_cmul_cd(), libis_cadd_cz()
 @else
 @brief 乱数を a 倍して実部・虚部のそれぞれに b を加える。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_set_rand(n, x, a, b);
 @endcode
 @see libis_cset_rand(), libis_cmul_cd(), libis_cadd_cz()
 @endif
 */
void libis_cvec_set_rand(int n, cmulti **x, double a, double b)
{
  dcomplex bz;
  Z_SET(bz,b,b);
  int i;
  for(i=0; i<n; i++){
    libis_cset_rand(x[i]);
    libis_cmul_cd(x[i],x[i],a);
    libis_cadd_cz(x[i],x[i],bz);
  }
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型のベクトルの型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_cget_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cget_z().
 @code{.c}
 libis_cvec_get_zvec(n, y, x);
 @endcode
 @see libis_cget_z()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_cget_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cget_z() に従う。
 @code{.c}
 libis_cvec_get_zvec(n, y, x);
 @endcode
 @see libis_cget_z()
 @endif
 */
void libis_cvec_get_zvec(int n, dcomplex *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_cget_z(x[i]); }
}

/**
 @if en
 @brief Keep only the real part. For `0 <= i < n`, evaluate `y[i]=libis_cget_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cget_d().
 @code{.c}
 libis_cvec_get_dvec(n, y, x);
 @endcode
 @see libis_cget_d()
 @else
 @brief 実部だけを取り出す。`0 <= i < n` の各添字で `y[i]=libis_cget_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cget_d() に従う。
 @code{.c}
 libis_cvec_get_dvec(n, y, x);
 @endcode
 @see libis_cget_d()
 @endif
 */
void libis_cvec_get_dvec(int n, double *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_cget_d(x[i]); }
}

/**
 @if en
 @brief Truncate the real part toward zero. Clamp to int range and map NaN to zero.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Convert directly with MPFR_RNDZ, without an intermediate double. Provide n writable integers disjoint from the input. No return value.
 @code{.c}
 libis_cvec_get_ivec(n, y, x);
 @endcode
 @see MPFR mpfr_fits_sint_p and mpfr_get_si.
 @else
 @brief 実部をゼロ方向に丸める。int の範囲を超えれば端値、NaN は零。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details double に変換せず MPFR_RNDZ で直接整数化する。入力とは別に n 個の整数を書き込める領域を用意する。戻り値なし。
 @code{.c}
 libis_cvec_get_ivec(n, y, x);
 @endcode
 @see MPFR の mpfr_fits_sint_p と mpfr_get_si。
 @endif
 */
void libis_cvec_get_ivec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0;i<n;i++){ y[i]=libis_int_from_real(C_R(x[i]),MPFR_RNDZ); }
}

/**
 @if en
 @brief Format entries as strings.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @param[in] format Use f, e or g. Other codes select g.
 @param[in] digits Negative counts select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 libis_cvec_get_svec(n, y, x, format, digits);
 @endcode
 @see libis_char_renew()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @param[in] format f、e、g のいずれか。その他は g。
 @param[in] digits 負の場合は 6。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 libis_cvec_get_svec(n, y, x, format, digits);
 @endcode
 @see libis_char_renew()
 @endif
 */
void libis_cvec_get_svec(int n, char **y, cmulti **x, char format, int digits)
{
  if(n<=0) return;
  if(format!='e' && format!='f' && format!='g') format='g';
  if(digits<0) digits=6;
  char f[1024],buf[1<<13];
  int i;
  if(format=='e'){ LIBIS_FORMAT(f,"(%%+.%dRe, %%+.%dRe)",digits,digits); }
  else           { LIBIS_FORMAT(f,"%%-.%dR%c%%+.%dR%ci",digits,format,digits,format); }
	  for(i=0; i<n; i++){
    LIBIS_MPFR_FORMAT(buf,f,C_R(x[i]),C_I(x[i]));
    y[i]=libis_char_renew(y[i],buf,NULL);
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
 libis_cvec_reverse(n, x);
 @endcode
 @see libis_cswap()
 @else
 @brief 要素順を反転。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_reverse(n, x);
 @endcode
 @see libis_cswap()
 @endif
 */
void libis_cvec_reverse(int n, cmulti **x)
{
  int i;
  for(i=0; i<n/2; i++){
    libis_cswap(x[i],x[n-i-1]);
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
 libis_cvec_swap_at(x, i, j);
 @endcode
 @see libis_cswap()
 @else
 @brief 指定した二つの要素を交換。
 @param[in,out] x 初期値と更新後の値。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_swap_at(x, i, j);
 @endcode
 @see libis_cswap()
 @endif
 */
void libis_cvec_swap_at(cmulti **x, int i, int j)
{
  libis_cswap(x[i],x[j]);
}

/**
 @if en
 @brief Permute entries using I.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] I Permutation of 0 through n-1 without duplicates.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_swap_index(n, x, I);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cswap(), libis_cvec_swap(), libis_cvec_free()
 @else
 @brief I に従って要素を並べ替え。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] I 0 から n-1 を一度ずつ含む置換。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_swap_index(n, x, I);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cswap(), libis_cvec_swap(), libis_cvec_free()
 @endif
 */
void libis_cvec_swap_index(int n, cmulti **x, const int *I)
{
  int i;
  cmulti **y=NULL;
  y=libis_cvec_allocate_prec(n,53);
  for(i=0; i<n; i++){ libis_cswap(y[i],x[I[i]]); }
  libis_cvec_swap(n,x,y);
  y=libis_cvec_free(n,y);
}

/**
 @if en
 @brief Sort entries in place.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_sort(n, x, I);
 @endcode
 @see libis_ivec_set_grid(), libis_cvec_quick_sort()
 @else
 @brief 要素をその場で整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_sort(n, x, I);
 @endcode
 @see libis_ivec_set_grid(), libis_cvec_quick_sort()
 @endif
 */
void libis_cvec_sort(int n, cmulti **x, int *I)
{
  if(I!=NULL){ libis_ivec_set_grid(n,I); }
  libis_cvec_quick_sort(n,x,I,0,n-1);
}

/**
 @if en
 @brief Partition and sort the range left through right.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in,out] I Initialized indices permuted with x, or NULL.
 @param[in] left Left limit.
 @param[in] right Right limit.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_quick_sort(n, x, I, left, right);
 @endcode
 @see libis_cswap(), libis_ivec_swap_at(), libis_lt_cc()
 @else
 @brief left から right の範囲を分割して整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in,out] I x と同時に並べ替える初期化済みの添字列。省略時は NULL。
 @param[in] left 左端。
 @param[in] right 右端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_quick_sort(n, x, I, left, right);
 @endcode
 @see libis_cswap(), libis_ivec_swap_at(), libis_lt_cc()
 @endif
 */
void libis_cvec_quick_sort(int n, cmulti **x, int *I, int left, int right)
{
  int i,last;
  /* Recurse only on the shorter partition to bound stack use. */
  while(left<right){
    int pivot=left+(right-left)/2;
    libis_cswap(x[left],x[pivot]);
    if(I!=NULL) libis_ivec_swap_at(I,left,pivot);
    last=left;
    for(i=left+1; i<=right; i++){
      if(libis_lt_cc(x[i],x[left])){
        ++last;
        libis_cswap(x[last],x[i]);
        if(I!=NULL) libis_ivec_swap_at(I,last,i);
      }
    }
    libis_cswap(x[left],x[last]);
    if(I!=NULL) libis_ivec_swap_at(I,left,last);
    if(last-left<right-last){
      libis_cvec_quick_sort(n,x,I,left,last-1);
      left=last+1;
    }else{
      libis_cvec_quick_sort(n,x,I,last+1,right);
      right=last-1;
    }
  }
}

/**
 @if en
 @brief Return the sorting permutation in I.
 @param[out] I Result storage for I.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_sort_index(I, n, X);
 @endcode
 @see libis_cvec_allocate_clone_cvec(), libis_cvec_sort(), libis_cvec_free()
 @else
 @brief 整列順の添字を I に格納。
 @param[out] I 結果 I の格納先。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_sort_index(I, n, X);
 @endcode
 @see libis_cvec_allocate_clone_cvec(), libis_cvec_sort(), libis_cvec_free()
 @endif
 */
void libis_cvec_sort_index(int *I, int n, cmulti **X)
{
  cmulti **Y=NULL;
  Y=libis_cvec_allocate_clone_cvec(n,X);
  libis_cvec_sort(n,Y,I);
  Y=libis_cvec_free(n,Y);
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
 @details Use valid dimensions and indices. Use disjoint storage or the same vector for x and y. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_copy_cvec(n, y, x);
 @endcode
 @see libis_cset_c()
 @else
 @brief 入力から各要素をコピー。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、x と y は同一ベクトルまたは重ならない領域にする。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_copy_cvec(n, y, x);
 @endcode
 @see libis_cset_c()
 @endif
 */
void libis_cvec_copy_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  if(y==x){ return; }
  for(i=0; i<n; i++){ libis_cset_c(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_rr(y[i],x_r[i],x_i[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x_r Input array indexed in the expression.
 @param[in] x_i Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_rr().
 @code{.c}
 libis_cvec_set_rvec_rvec(n, y, x_r, x_i);
 @endcode
 @see libis_cset_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_rr(y[i],x_r[i],x_i[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x_r 式中の添字で参照する入力配列。
 @param[in] x_i 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_rr() に従う。
 @code{.c}
 libis_cvec_set_rvec_rvec(n, y, x_r, x_i);
 @endcode
 @see libis_cset_rr()
 @endif
 */
void libis_cvec_set_rvec_rvec(int n, cmulti **y, rmulti **x_r, rmulti **x_i)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_rr(y[i],x_r[i],x_i[i]); }
}

/**
 @if en
 @brief Copy from the indexed source.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @param[in] I Source indices for y[i] = x[I[i]]. For in-place use, pass a permutation.
 @details Use valid dimensions and indices. Use disjoint storage or the same vector for x and y. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_copy_cvec_index(n, y, x, I);
 @endcode
 @see libis_cvec_swap_index(), libis_cset_c()
 @else
 @brief 添字で指定した入力から複製。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @param[in] I y[i] = x[I[i]] の入力添字。同一領域の場合は置換を渡す。
 @details 有効な寸法と添字を使い、x と y は同一ベクトルまたは重ならない領域にする。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_copy_cvec_index(n, y, x, I);
 @endcode
 @see libis_cvec_swap_index(), libis_cset_c()
 @endif
 */
void libis_cvec_copy_cvec_index(int n, cmulti **y, cmulti **x, int *I)
{
  int i;
  if(y==x){ libis_cvec_swap_index(n,x,I); return; }
  for(i=0; i<n; i++){ libis_cset_c(y[i],x[I[i]]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_c(y[I[i]],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] I Valid zero-based indices.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_c().
 @code{.c}
 libis_cvec_index_copy_cvec(n, y, I, x);
 @endcode
 @see libis_cset_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_c(y[I[i]],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_c() に従う。
 @code{.c}
 libis_cvec_index_copy_cvec(n, y, I, x);
 @endcode
 @see libis_cset_c()
 @endif
 */
void libis_cvec_index_copy_cvec(int n, cmulti **y, int *I, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_c(y[I[i]],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cset_r(y[I[i]],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] I Valid zero-based indices.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cset_r().
 @code{.c}
 libis_cvec_index_copy_rvec(n, y, I, x);
 @endcode
 @see libis_cset_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_cset_r(y[I[i]],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cset_r() に従う。
 @code{.c}
 libis_cvec_index_copy_rvec(n, y, I, x);
 @endcode
 @see libis_cset_r()
 @endif
 */
void libis_cvec_index_copy_rvec(int n, cmulti **y, int *I, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cset_r(y[I[i]],x[i]); }
}

/**
 @if en
 @brief Real part. For `0 <= i < n`, evaluate `libis_rset_r(y[i],C_R(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_r().
 @code{.c}
 libis_rvec_real_cvec(n, y, x);
 @endcode
 @see libis_rset_r()
 @else
 @brief 実部。`0 <= i < n` の各添字で `libis_rset_r(y[i],C_R(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_r() に従う。
 @code{.c}
 libis_rvec_real_cvec(n, y, x);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rvec_real_cvec(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_r(y[i],C_R(x[i])); }
}

/**
 @if en
 @brief Real part. For `0 <= i < n`, evaluate `libis_rclone_r(y[i],C_R(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rclone_r().
 @code{.c}
 libis_rvec_real_cvec_clone(n, y, x);
 @endcode
 @see libis_rclone_r()
 @else
 @brief 実部。`0 <= i < n` の各添字で `libis_rclone_r(y[i],C_R(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rclone_r() に従う。
 @code{.c}
 libis_rvec_real_cvec_clone(n, y, x);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_rvec_real_cvec_clone(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rclone_r(y[i],C_R(x[i])); }
}

/**
 @if en
 @brief Imaginary part. For `0 <= i < n`, evaluate `libis_rset_r(y[i],C_I(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_r().
 @code{.c}
 libis_rvec_imag_cvec(n, y, x);
 @endcode
 @see libis_rset_r()
 @else
 @brief 虚部。`0 <= i < n` の各添字で `libis_rset_r(y[i],C_I(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_r() に従う。
 @code{.c}
 libis_rvec_imag_cvec(n, y, x);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rvec_imag_cvec(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_r(y[i],C_I(x[i])); }
}

/**
 @if en
 @brief Imaginary part. For `0 <= i < n`, evaluate `libis_rclone_r(y[i],C_I(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rclone_r().
 @code{.c}
 libis_rvec_imag_cvec_clone(n, y, x);
 @endcode
 @see libis_rclone_r()
 @else
 @brief 虚部。`0 <= i < n` の各添字で `libis_rclone_r(y[i],C_I(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rclone_r() に従う。
 @code{.c}
 libis_rvec_imag_cvec_clone(n, y, x);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_rvec_imag_cvec_clone(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rclone_r(y[i],C_I(x[i])); }
}

/**
 @if en
 @brief Complex conjugation. For `0 <= i < n`, evaluate `libis_cconj_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cconj_c().
 @code{.c}
 libis_cvec_conj_cvec(n, y, x);
 @endcode
 @see libis_cconj_c()
 @else
 @brief 複素共役。`0 <= i < n` の各添字で `libis_cconj_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cconj_c() に従う。
 @code{.c}
 libis_cvec_conj_cvec(n, y, x);
 @endcode
 @see libis_cconj_c()
 @endif
 */
void libis_cvec_conj_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cconj_c(y[i],x[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_2exp(y[i],x[i],pr,pi)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] pr Shared across iterations.
 @param[in] pi Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_2exp().
 @code{.c}
 libis_cvec_mul_2exp_cvec(n, y, x, pr, pi);
 @endcode
 @see libis_cmul_2exp()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_2exp(y[i],x[i],pr,pi)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] pr 全反復で共通の入力。
 @param[in] pi 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_2exp() に従う。
 @code{.c}
 libis_cvec_mul_2exp_cvec(n, y, x, pr, pi);
 @endcode
 @see libis_cmul_2exp()
 @endif
 */
void libis_cvec_mul_2exp_cvec(int n, cmulti **y, cmulti **x, int pr, int pi)
{
  int i;
  for(i=0; i<n; i++){ libis_cmul_2exp(y[i],x[i],pr,pi); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_2exp(y[i],x[i],pr,pi)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] pr Shared across iterations.
 @param[in] pi Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_2exp().
 @code{.c}
 libis_cvec_div_2exp_cvec(n, y, x, pr, pi);
 @endcode
 @see libis_cdiv_2exp()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_2exp(y[i],x[i],pr,pi)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] pr 全反復で共通の入力。
 @param[in] pi 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_2exp() に従う。
 @code{.c}
 libis_cvec_div_2exp_cvec(n, y, x, pr, pi);
 @endcode
 @see libis_cdiv_2exp()
 @endif
 */
void libis_cvec_div_2exp_cvec(int n, cmulti **y, cmulti **x, int pr, int pi)
{
  int i;
  for(i=0; i<n; i++){ libis_cdiv_2exp(y[i],x[i],pr,pi); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cintfloor_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cintfloor_c().
 @code{.c}
 libis_cvec_intfloor_cvec(n, y, x);
 @endcode
 @see libis_cintfloor_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_cintfloor_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cintfloor_c() に従う。
 @code{.c}
 libis_cvec_intfloor_cvec(n, y, x);
 @endcode
 @see libis_cintfloor_c()
 @endif
 */
void libis_cvec_intfloor_cvec(int n, cmulti **y, cmulti **x){ int i; for(i=0; i<n; i++){ libis_cintfloor_c(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cintceil_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cintceil_c().
 @code{.c}
 libis_cvec_intceil_cvec(n, y, x);
 @endcode
 @see libis_cintceil_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_cintceil_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cintceil_c() に従う。
 @code{.c}
 libis_cvec_intceil_cvec(n, y, x);
 @endcode
 @see libis_cintceil_c()
 @endif
 */
void libis_cvec_intceil_cvec (int n, cmulti **y, cmulti **x){ int i; for(i=0; i<n; i++){ libis_cintceil_c(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cintround_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cintround_c().
 @code{.c}
 libis_cvec_intround_cvec(n, y, x);
 @endcode
 @see libis_cintround_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_cintround_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cintround_c() に従う。
 @code{.c}
 libis_cvec_intround_cvec(n, y, x);
 @endcode
 @see libis_cintround_c()
 @endif
 */
void libis_cvec_intround_cvec(int n, cmulti **y, cmulti **x){ int i; for(i=0; i<n; i++){ libis_cintround_c(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cinttrunc_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cinttrunc_c().
 @code{.c}
 libis_cvec_inttrunc_cvec(n, y, x);
 @endcode
 @see libis_cinttrunc_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_cinttrunc_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cinttrunc_c() に従う。
 @code{.c}
 libis_cvec_inttrunc_cvec(n, y, x);
 @endcode
 @see libis_cinttrunc_c()
 @endif
 */
void libis_cvec_inttrunc_cvec(int n, cmulti **y, cmulti **x){ int i; for(i=0; i<n; i++){ libis_cinttrunc_c(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_ctrunc10_c(y[i],x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ctrunc10_c().
 @code{.c}
 libis_cvec_trunc10_cvec(n, y, x, digits);
 @endcode
 @see libis_ctrunc10_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_ctrunc10_c(y[i],x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ctrunc10_c() に従う。
 @code{.c}
 libis_cvec_trunc10_cvec(n, y, x, digits);
 @endcode
 @see libis_ctrunc10_c()
 @endif
 */
void libis_cvec_trunc10_cvec(int n, cmulti **y, cmulti **x, int digits){ int i; for(i=0; i<n; i++){ libis_ctrunc10_c(y[i],x[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_ctrunc2_c(y[i],x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ctrunc2_c().
 @code{.c}
 libis_cvec_trunc2_cvec(n, y, x, digits);
 @endcode
 @see libis_ctrunc2_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_ctrunc2_c(y[i],x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ctrunc2_c() に従う。
 @code{.c}
 libis_cvec_trunc2_cvec(n, y, x, digits);
 @endcode
 @see libis_ctrunc2_c()
 @endif
 */
void libis_cvec_trunc2_cvec (int n, cmulti **y, cmulti **x, int digits){ int i; for(i=0; i<n; i++){ libis_ctrunc2_c (y[i],x[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_ctrunc10_c(y[i],x[i],count)` with `count` obtained from digits[i] as described below.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Counts truncated toward zero and clamped to int range. NaN gives zero.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ctrunc10_c().
 @code{.c}
 libis_cvec_trunc10_cvec_dvec(n, y, x, digits);
 @endcode
 @see libis_ctrunc10_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_ctrunc10_c(y[i],x[i],count)` を実行する。count は下記の規則で digits[i] を整数化した値。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 桁数はゼロ方向に丸めて int の範囲に制限。NaN は零。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ctrunc10_c() に従う。
 @code{.c}
 libis_cvec_trunc10_cvec_dvec(n, y, x, digits);
 @endcode
 @see libis_ctrunc10_c()
 @endif
 */
void libis_cvec_trunc10_cvec_dvec(int n, cmulti **y, cmulti **x, double *digits){ int i; for(i=0; i<n; i++){ libis_ctrunc10_c(y[i],x[i],libis_int_from_double(digits[i])); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_ctrunc2_c(y[i],x[i],count)` with `count` obtained from digits[i] as described below.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Counts truncated toward zero and clamped to int range. NaN gives zero.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ctrunc2_c().
 @code{.c}
 libis_cvec_trunc2_cvec_dvec(n, y, x, digits);
 @endcode
 @see libis_ctrunc2_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_ctrunc2_c(y[i],x[i],count)` を実行する。count は下記の規則で digits[i] を整数化した値。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 桁数はゼロ方向に丸めて int の範囲に制限。NaN は零。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ctrunc2_c() に従う。
 @code{.c}
 libis_cvec_trunc2_cvec_dvec(n, y, x, digits);
 @endcode
 @see libis_ctrunc2_c()
 @endif
 */
void libis_cvec_trunc2_cvec_dvec (int n, cmulti **y, cmulti **x, double *digits){ int i; for(i=0; i<n; i++){ libis_ctrunc2_c (y[i],x[i],libis_int_from_double(digits[i])); }}

/**
 @if en
 @brief Negation. For `0 <= i < n`, evaluate `libis_cneg_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cneg_c().
 @code{.c}
 libis_cvec_neg_cvec(n, y, x);
 @endcode
 @see libis_cneg_c()
 @else
 @brief 符号反転。`0 <= i < n` の各添字で `libis_cneg_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cneg_c() に従う。
 @code{.c}
 libis_cvec_neg_cvec(n, y, x);
 @endcode
 @see libis_cneg_c()
 @endif
 */
void libis_cvec_neg_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cneg_c(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cabsc_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cabsc_c().
 @code{.c}
 libis_cvec_absc_cvec(n, y, x);
 @endcode
 @see libis_cabsc_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_cabsc_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cabsc_c() に従う。
 @code{.c}
 libis_cvec_absc_cvec(n, y, x);
 @endcode
 @see libis_cabsc_c()
 @endif
 */
void libis_cvec_absc_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cabsc_c(y[i],x[i]); }
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `libis_csqrt_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csqrt_c().
 @code{.c}
 libis_cvec_sqrt_cvec(n, y, x);
 @endcode
 @see libis_csqrt_c()
 @else
 @brief 平方根。`0 <= i < n` の各添字で `libis_csqrt_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csqrt_c() に従う。
 @code{.c}
 libis_cvec_sqrt_cvec(n, y, x);
 @endcode
 @see libis_csqrt_c()
 @endif
 */
void libis_cvec_sqrt_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_csqrt_c(y[i],x[i]); }
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `libis_csqrt_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csqrt_r().
 @code{.c}
 libis_cvec_sqrt_rvec(n, y, x);
 @endcode
 @see libis_csqrt_r()
 @else
 @brief 平方根。`0 <= i < n` の各添字で `libis_csqrt_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csqrt_r() に従う。
 @code{.c}
 libis_cvec_sqrt_rvec(n, y, x);
 @endcode
 @see libis_csqrt_r()
 @endif
 */
void libis_cvec_sqrt_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_csqrt_r(y[i],x[i]); }
}

/**
 @if en
 @brief Exponential. For `0 <= i < n`, evaluate `libis_cexp_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cexp_c().
 @code{.c}
 libis_cvec_exp_cvec(n, y, x);
 @endcode
 @see libis_cexp_c()
 @else
 @brief 指数関数。`0 <= i < n` の各添字で `libis_cexp_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cexp_c() に従う。
 @code{.c}
 libis_cvec_exp_cvec(n, y, x);
 @endcode
 @see libis_cexp_c()
 @endif
 */
void libis_cvec_exp_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cexp_c(y[i],x[i]); }
}

/**
 @if en
 @brief Exponential. For `0 <= i < n`, evaluate `libis_cexp_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cexp_r().
 @code{.c}
 libis_cvec_exp_rvec(n, y, x);
 @endcode
 @see libis_cexp_r()
 @else
 @brief 指数関数。`0 <= i < n` の各添字で `libis_cexp_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cexp_r() に従う。
 @code{.c}
 libis_cvec_exp_rvec(n, y, x);
 @endcode
 @see libis_cexp_r()
 @endif
 */
void libis_cvec_exp_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_cexp_r(y[i],x[i]); }
}

/**
 @if en
 @brief Natural logarithm. For `0 <= i < n`, evaluate `libis_clog_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_clog_c().
 @code{.c}
 libis_cvec_log_cvec(n, y, x);
 @endcode
 @see libis_clog_c()
 @else
 @brief 自然対数。`0 <= i < n` の各添字で `libis_clog_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_clog_c() に従う。
 @code{.c}
 libis_cvec_log_cvec(n, y, x);
 @endcode
 @see libis_clog_c()
 @endif
 */
void libis_cvec_log_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_clog_c(y[i],x[i]); }
}

/**
 @if en
 @brief Natural logarithm. For `0 <= i < n`, evaluate `libis_clog_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_clog_r().
 @code{.c}
 libis_cvec_log_rvec(n, y, x);
 @endcode
 @see libis_clog_r()
 @else
 @brief 自然対数。`0 <= i < n` の各添字で `libis_clog_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_clog_r() に従う。
 @code{.c}
 libis_cvec_log_rvec(n, y, x);
 @endcode
 @see libis_clog_r()
 @endif
 */
void libis_cvec_log_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_clog_r(y[i],x[i]); }
}

/**
 @if en
 @brief Base-10 logarithm. For `0 <= i < n`, evaluate `libis_clog10_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_clog10_c().
 @code{.c}
 libis_cvec_log10_cvec(n, y, x);
 @endcode
 @see libis_clog10_c()
 @else
 @brief 常用対数。`0 <= i < n` の各添字で `libis_clog10_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_clog10_c() に従う。
 @code{.c}
 libis_cvec_log10_cvec(n, y, x);
 @endcode
 @see libis_clog10_c()
 @endif
 */
void libis_cvec_log10_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_clog10_c(y[i],x[i]); }
}

/**
 @if en
 @brief Base-10 logarithm. For `0 <= i < n`, evaluate `libis_clog10_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_clog10_r().
 @code{.c}
 libis_cvec_log10_rvec(n, y, x);
 @endcode
 @see libis_clog10_r()
 @else
 @brief 常用対数。`0 <= i < n` の各添字で `libis_clog10_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_clog10_r() に従う。
 @code{.c}
 libis_cvec_log10_rvec(n, y, x);
 @endcode
 @see libis_clog10_r()
 @endif
 */
void libis_cvec_log10_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_clog10_r(y[i],x[i]); }
}

/**
 @if en
 @brief Base-2 logarithm. For `0 <= i < n`, evaluate `libis_clog2_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_clog2_c().
 @code{.c}
 libis_cvec_log2_cvec(n, y, x);
 @endcode
 @see libis_clog2_c()
 @else
 @brief 底 2 の対数。`0 <= i < n` の各添字で `libis_clog2_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_clog2_c() に従う。
 @code{.c}
 libis_cvec_log2_cvec(n, y, x);
 @endcode
 @see libis_clog2_c()
 @endif
 */
void libis_cvec_log2_cvec(int n, cmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_clog2_c(y[i],x[i]); }
}

/**
 @if en
 @brief Base-2 logarithm. For `0 <= i < n`, evaluate `libis_clog2_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_clog2_r().
 @code{.c}
 libis_cvec_log2_rvec(n, y, x);
 @endcode
 @see libis_clog2_r()
 @else
 @brief 底 2 の対数。`0 <= i < n` の各添字で `libis_clog2_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_clog2_r() に従う。
 @code{.c}
 libis_cvec_log2_rvec(n, y, x);
 @endcode
 @see libis_clog2_r()
 @endif
 */
void libis_cvec_log2_rvec(int n, cmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_clog2_r(y[i],x[i]); }
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cc().
 @code{.c}
 libis_cvec_add_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cc() に従う。
 @code{.c}
 libis_cvec_add_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_cc()
 @endif
 */
void libis_cvec_add_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cr().
 @code{.c}
 libis_cvec_add_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_cadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cr() に従う。
 @code{.c}
 libis_cvec_add_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_cadd_cr()
 @endif
 */
void libis_cvec_add_cvec_rvec(int n, cmulti **z, cmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cr(z[i],y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cr().
 @code{.c}
 libis_cvec_add_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cr(z[i],y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cr() に従う。
 @code{.c}
 libis_cvec_add_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_cr()
 @endif
 */
void libis_cvec_add_rvec_cvec(int n, cmulti **z, rmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cr(z[i],y[i],x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cz().
 @code{.c}
 libis_cvec_add_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_cadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cz() に従う。
 @code{.c}
 libis_cvec_add_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_cadd_cz()
 @endif
 */
void libis_cvec_add_cvec_zvec(int n, cmulti **z, cmulti **x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cz(z[i],y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cz().
 @code{.c}
 libis_cvec_add_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cz(z[i],y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cz() に従う。
 @code{.c}
 libis_cvec_add_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_cz()
 @endif
 */
void libis_cvec_add_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cz(z[i],y[i],x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cd().
 @code{.c}
 libis_cvec_add_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_cadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cd() に従う。
 @code{.c}
 libis_cvec_add_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_cadd_cd()
 @endif
 */
void libis_cvec_add_cvec_dvec(int n, cmulti **z, cmulti **x, double *y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cd(z[i],y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cd().
 @code{.c}
 libis_cvec_add_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cd(z[i],y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cd() に従う。
 @code{.c}
 libis_cvec_add_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_cd()
 @endif
 */
void libis_cvec_add_dvec_cvec(int n, cmulti **z, double *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cd(z[i],y[i],x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_rz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_rz().
 @code{.c}
 libis_cvec_add_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_cadd_rz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_rz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_rz() に従う。
 @code{.c}
 libis_cvec_add_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_cadd_rz()
 @endif
 */
void libis_cvec_add_rvec_zvec(int n, cmulti **z, rmulti **x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_rz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_zr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_zr().
 @code{.c}
 libis_cvec_add_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_cadd_zr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_zr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_zr() に従う。
 @code{.c}
 libis_cvec_add_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_cadd_zr()
 @endif
 */
void libis_cvec_add_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_zr(z[i],x[i],y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cc().
 @code{.c}
 libis_cvec_add_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cc() に従う。
 @code{.c}
 libis_cvec_add_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cc()
 @endif
 */
void libis_cvec_add_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cr().
 @code{.c}
 libis_cvec_add_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cr() に従う。
 @code{.c}
 libis_cvec_add_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cr()
 @endif
 */
void libis_cvec_add_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cr(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cr(z[i],y,x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cr().
 @code{.c}
 libis_cvec_add_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cr(z[i],y,x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cr() に従う。
 @code{.c}
 libis_cvec_add_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cr()
 @endif
 */
void libis_cvec_add_rvec_cscalar(int n, cmulti **z, rmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cr(z[i],y,x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cz().
 @code{.c}
 libis_cvec_add_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cz() に従う。
 @code{.c}
 libis_cvec_add_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cz()
 @endif
 */
void libis_cvec_add_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cz(z[i],y,x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cz().
 @code{.c}
 libis_cvec_add_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cz(z[i],y,x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cz() に従う。
 @code{.c}
 libis_cvec_add_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cz()
 @endif
 */
void libis_cvec_add_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cz(z[i],y,x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cd().
 @code{.c}
 libis_cvec_add_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cd() に従う。
 @code{.c}
 libis_cvec_add_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cd()
 @endif
 */
void libis_cvec_add_cvec_dscalar(int n, cmulti **z, cmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cd(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cd(z[i],y,x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cd().
 @code{.c}
 libis_cvec_add_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cd(z[i],y,x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cd() に従う。
 @code{.c}
 libis_cvec_add_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cadd_cd()
 @endif
 */
void libis_cvec_add_dvec_cscalar(int n, cmulti **z, double *x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_cd(z[i],y,x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_rz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_rz().
 @code{.c}
 libis_cvec_add_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cadd_rz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_rz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_rz() に従う。
 @code{.c}
 libis_cvec_add_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cadd_rz()
 @endif
 */
void libis_cvec_add_rvec_zscalar(int n, cmulti **z, rmulti **x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_rz(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_zr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_zr().
 @code{.c}
 libis_cvec_add_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cadd_zr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_zr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_zr() に従う。
 @code{.c}
 libis_cvec_add_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cadd_zr()
 @endif
 */
void libis_cvec_add_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_zr(z[i],x[i],y); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cc().
 @code{.c}
 libis_cvec_add_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cc() に従う。
 @code{.c}
 libis_cvec_add_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_cc()
 @endif
 */
void libis_cvec_add_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cadd_cc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cr().
 @code{.c}
 libis_cvec_add_cscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cr() に従う。
 @code{.c}
 libis_cvec_add_cscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cadd_cr()
 @endif
 */
void libis_cvec_add_cscalar_rvec(int n, cmulti **z, cmulti *x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cadd_cr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_rc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_rc().
 @code{.c}
 libis_cvec_add_rscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_rc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_rc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_rc() に従う。
 @code{.c}
 libis_cvec_add_rscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_rc()
 @endif
 */
void libis_cvec_add_rscalar_cvec(int n, cmulti **z, rmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cadd_rc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cz().
 @code{.c}
 libis_cvec_add_cscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cz() に従う。
 @code{.c}
 libis_cvec_add_cscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cadd_cz()
 @endif
 */
void libis_cvec_add_cscalar_zvec(int n, cmulti **z, cmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cadd_cz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_zc().
 @code{.c}
 libis_cvec_add_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_zc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_zc() に従う。
 @code{.c}
 libis_cvec_add_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_zc()
 @endif
 */
void libis_cvec_add_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cadd_zc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_cd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_cd().
 @code{.c}
 libis_cvec_add_cscalar_dvec(n, z, x, y);
 @endcode
 @see libis_cadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_cd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_cd() に従う。
 @code{.c}
 libis_cvec_add_cscalar_dvec(n, z, x, y);
 @endcode
 @see libis_cadd_cd()
 @endif
 */
void libis_cvec_add_cscalar_dvec(int n, cmulti **z, cmulti *x, double *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cadd_cd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_dc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_dc().
 @code{.c}
 libis_cvec_add_dscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_dc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_dc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_dc() に従う。
 @code{.c}
 libis_cvec_add_dscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_dc()
 @endif
 */
void libis_cvec_add_dscalar_cvec(int n, cmulti **z, double x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cadd_dc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_rz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_rz().
 @code{.c}
 libis_cvec_add_rscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cadd_rz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_rz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_rz() に従う。
 @code{.c}
 libis_cvec_add_rscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cadd_rz()
 @endif
 */
void libis_cvec_add_rscalar_zvec(int n, cmulti **z, rmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cadd_rz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_cadd_zr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_zr().
 @code{.c}
 libis_cvec_add_zscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cadd_zr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_cadd_zr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_zr() に従う。
 @code{.c}
 libis_cvec_add_zscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cadd_zr()
 @endif
 */
void libis_cvec_add_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cadd_zr(z[i],x,y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_cc().
 @code{.c}
 libis_cvec_sub_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_csub_cc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_cc() に従う。
 @code{.c}
 libis_cvec_sub_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_csub_cc()
 @endif
 */
void libis_cvec_sub_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_cr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_cr().
 @code{.c}
 libis_cvec_sub_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_csub_cr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_cr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_cr() に従う。
 @code{.c}
 libis_cvec_sub_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_csub_cr()
 @endif
 */
void libis_cvec_sub_cvec_rvec(int n, cmulti **z, cmulti **x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_cr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_rc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_rc().
 @code{.c}
 libis_cvec_sub_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_csub_rc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_rc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_rc() に従う。
 @code{.c}
 libis_cvec_sub_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_csub_rc()
 @endif
 */
void libis_cvec_sub_rvec_cvec(int n, cmulti **z, rmulti **x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_rc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_cz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_cz().
 @code{.c}
 libis_cvec_sub_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_csub_cz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_cz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_cz() に従う。
 @code{.c}
 libis_cvec_sub_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_csub_cz()
 @endif
 */
void libis_cvec_sub_cvec_zvec(int n, cmulti **z, cmulti **x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_cz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_zc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_zc().
 @code{.c}
 libis_cvec_sub_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_csub_zc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_zc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_zc() に従う。
 @code{.c}
 libis_cvec_sub_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_csub_zc()
 @endif
 */
void libis_cvec_sub_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_zc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_cd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_cd().
 @code{.c}
 libis_cvec_sub_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_csub_cd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_cd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_cd() に従う。
 @code{.c}
 libis_cvec_sub_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_csub_cd()
 @endif
 */
void libis_cvec_sub_cvec_dvec(int n, cmulti **z, cmulti **x, double *y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_cd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_dc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_dc().
 @code{.c}
 libis_cvec_sub_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_csub_dc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_dc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_dc() に従う。
 @code{.c}
 libis_cvec_sub_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_csub_dc()
 @endif
 */
void libis_cvec_sub_dvec_cvec(int n, cmulti **z, double *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_dc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_rz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_rz().
 @code{.c}
 libis_cvec_sub_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_csub_rz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_rz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_rz() に従う。
 @code{.c}
 libis_cvec_sub_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_csub_rz()
 @endif
 */
void libis_cvec_sub_rvec_zvec(int n, cmulti **z, rmulti **x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_rz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_zr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_zr().
 @code{.c}
 libis_cvec_sub_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_csub_zr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_zr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_zr() に従う。
 @code{.c}
 libis_cvec_sub_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_csub_zr()
 @endif
 */
void libis_cvec_sub_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_zr(z[i],x[i],y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_cc().
 @code{.c}
 libis_cvec_sub_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_csub_cc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_cc() に従う。
 @code{.c}
 libis_cvec_sub_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_csub_cc()
 @endif
 */
void libis_cvec_sub_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_cr().
 @code{.c}
 libis_cvec_sub_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_csub_cr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_cr() に従う。
 @code{.c}
 libis_cvec_sub_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_csub_cr()
 @endif
 */
void libis_cvec_sub_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_cr(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_rc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_rc().
 @code{.c}
 libis_cvec_sub_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_csub_rc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_rc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_rc() に従う。
 @code{.c}
 libis_cvec_sub_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_csub_rc()
 @endif
 */
void libis_cvec_sub_rvec_cscalar(int n, cmulti **z, rmulti **x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_rc(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_cz().
 @code{.c}
 libis_cvec_sub_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_csub_cz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_cz() に従う。
 @code{.c}
 libis_cvec_sub_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_csub_cz()
 @endif
 */
void libis_cvec_sub_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_zc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_zc().
 @code{.c}
 libis_cvec_sub_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_csub_zc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_zc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_zc() に従う。
 @code{.c}
 libis_cvec_sub_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_csub_zc()
 @endif
 */
void libis_cvec_sub_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_zc(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_cd().
 @code{.c}
 libis_cvec_sub_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_csub_cd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_cd() に従う。
 @code{.c}
 libis_cvec_sub_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_csub_cd()
 @endif
 */
void libis_cvec_sub_cvec_dscalar(int n, cmulti **z, cmulti **x, double y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_cd(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_dc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_dc().
 @code{.c}
 libis_cvec_sub_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_csub_dc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_dc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_dc() に従う。
 @code{.c}
 libis_cvec_sub_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_csub_dc()
 @endif
 */
void libis_cvec_sub_dvec_cscalar(int n, cmulti **z, double *x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_dc(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_rz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_rz().
 @code{.c}
 libis_cvec_sub_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_csub_rz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_rz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_rz() に従う。
 @code{.c}
 libis_cvec_sub_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_csub_rz()
 @endif
 */
void libis_cvec_sub_rvec_zscalar(int n, cmulti **z, rmulti **x, dcomplex y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_rz(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_zr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_zr().
 @code{.c}
 libis_cvec_sub_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_csub_zr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_zr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_zr() に従う。
 @code{.c}
 libis_cvec_sub_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_csub_zr()
 @endif
 */
void libis_cvec_sub_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_zr(z[i],x[i],y); }
}



///////////////////////////////////////////////////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_cc().
 @code{.c}
 libis_cvec_sub_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_csub_cc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_cc() に従う。
 @code{.c}
 libis_cvec_sub_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_csub_cc()
 @endif
 */
void libis_cvec_sub_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_cc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_cr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_cr().
 @code{.c}
 libis_cvec_sub_cscalar_rvec(n, z, x, y);
 @endcode
 @see libis_csub_cr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_cr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_cr() に従う。
 @code{.c}
 libis_cvec_sub_cscalar_rvec(n, z, x, y);
 @endcode
 @see libis_csub_cr()
 @endif
 */
void libis_cvec_sub_cscalar_rvec(int n, cmulti **z, cmulti *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_cr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_rc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_rc().
 @code{.c}
 libis_cvec_sub_rscalar_cvec(n, z, x, y);
 @endcode
 @see libis_csub_rc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_rc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_rc() に従う。
 @code{.c}
 libis_cvec_sub_rscalar_cvec(n, z, x, y);
 @endcode
 @see libis_csub_rc()
 @endif
 */
void libis_cvec_sub_rscalar_cvec(int n, cmulti **z, rmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_rc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_cz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_cz().
 @code{.c}
 libis_cvec_sub_cscalar_zvec(n, z, x, y);
 @endcode
 @see libis_csub_cz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_cz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_cz() に従う。
 @code{.c}
 libis_cvec_sub_cscalar_zvec(n, z, x, y);
 @endcode
 @see libis_csub_cz()
 @endif
 */
void libis_cvec_sub_cscalar_zvec(int n, cmulti **z, cmulti *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_cz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_zc().
 @code{.c}
 libis_cvec_sub_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_csub_zc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_zc() に従う。
 @code{.c}
 libis_cvec_sub_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_csub_zc()
 @endif
 */
void libis_cvec_sub_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_zc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_cd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_cd().
 @code{.c}
 libis_cvec_sub_cscalar_dvec(n, z, x, y);
 @endcode
 @see libis_csub_cd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_cd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_cd() に従う。
 @code{.c}
 libis_cvec_sub_cscalar_dvec(n, z, x, y);
 @endcode
 @see libis_csub_cd()
 @endif
 */
void libis_cvec_sub_cscalar_dvec(int n, cmulti **z, cmulti *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_cd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_dc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_dc().
 @code{.c}
 libis_cvec_sub_dscalar_cvec(n, z, x, y);
 @endcode
 @see libis_csub_dc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_dc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_dc() に従う。
 @code{.c}
 libis_cvec_sub_dscalar_cvec(n, z, x, y);
 @endcode
 @see libis_csub_dc()
 @endif
 */
void libis_cvec_sub_dscalar_cvec(int n, cmulti **z, double x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_dc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_rz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_rz().
 @code{.c}
 libis_cvec_sub_rscalar_zvec(n, z, x, y);
 @endcode
 @see libis_csub_rz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_rz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_rz() に従う。
 @code{.c}
 libis_cvec_sub_rscalar_zvec(n, z, x, y);
 @endcode
 @see libis_csub_rz()
 @endif
 */
void libis_cvec_sub_rscalar_zvec(int n, cmulti **z, rmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ libis_csub_rz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_csub_zr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_zr().
 @code{.c}
 libis_cvec_sub_zscalar_rvec(n, z, x, y);
 @endcode
 @see libis_csub_zr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_csub_zr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_zr() に従う。
 @code{.c}
 libis_cvec_sub_zscalar_rvec(n, z, x, y);
 @endcode
 @see libis_csub_zr()
 @endif
 */
void libis_cvec_sub_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_zr(z[i],x,y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_cc().
 @code{.c}
 libis_cvec_mul_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_cc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_cc() に従う。
 @code{.c}
 libis_cvec_mul_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_cc()
 @endif
 */
void libis_cvec_mul_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_cr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_cr().
 @code{.c}
 libis_cvec_mul_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_cmul_cr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_cr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_cr() に従う。
 @code{.c}
 libis_cvec_mul_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_cmul_cr()
 @endif
 */
void libis_cvec_mul_cvec_rvec(int n, cmulti **z, cmulti **x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_cr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_rc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_rc().
 @code{.c}
 libis_cvec_mul_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_rc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_rc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_rc() に従う。
 @code{.c}
 libis_cvec_mul_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_rc()
 @endif
 */
void libis_cvec_mul_rvec_cvec(int n, cmulti **z, rmulti **x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_rc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_cz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_cz().
 @code{.c}
 libis_cvec_mul_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_cmul_cz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_cz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_cz() に従う。
 @code{.c}
 libis_cvec_mul_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_cmul_cz()
 @endif
 */
void libis_cvec_mul_cvec_zvec(int n, cmulti **z, cmulti **x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_cz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_zc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_zc().
 @code{.c}
 libis_cvec_mul_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_zc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_zc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_zc() に従う。
 @code{.c}
 libis_cvec_mul_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_zc()
 @endif
 */
void libis_cvec_mul_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_zc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_cd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_cd().
 @code{.c}
 libis_cvec_mul_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_cmul_cd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_cd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_cd() に従う。
 @code{.c}
 libis_cvec_mul_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_cmul_cd()
 @endif
 */
void libis_cvec_mul_cvec_dvec(int n, cmulti **z, cmulti **x, double *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_cd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_dc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_dc().
 @code{.c}
 libis_cvec_mul_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_dc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_dc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_dc() に従う。
 @code{.c}
 libis_cvec_mul_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_dc()
 @endif
 */
void libis_cvec_mul_dvec_cvec(int n, cmulti **z, double *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_dc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_rz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_rz().
 @code{.c}
 libis_cvec_mul_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_cmul_rz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_rz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_rz() に従う。
 @code{.c}
 libis_cvec_mul_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_cmul_rz()
 @endif
 */
void libis_cvec_mul_rvec_zvec(int n, cmulti **z, rmulti **x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_rz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_zr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_zr().
 @code{.c}
 libis_cvec_mul_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_cmul_zr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_zr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_zr() に従う。
 @code{.c}
 libis_cvec_mul_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_cmul_zr()
 @endif
 */
void libis_cvec_mul_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_zr(z[i],x[i],y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_cc().
 @code{.c}
 libis_cvec_mul_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cmul_cc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_cc() に従う。
 @code{.c}
 libis_cvec_mul_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cmul_cc()
 @endif
 */
void libis_cvec_mul_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_cr().
 @code{.c}
 libis_cvec_mul_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cmul_cr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_cr() に従う。
 @code{.c}
 libis_cvec_mul_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cmul_cr()
 @endif
 */
void libis_cvec_mul_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_cr(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_rc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_rc().
 @code{.c}
 libis_cvec_mul_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cmul_rc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_rc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_rc() に従う。
 @code{.c}
 libis_cvec_mul_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cmul_rc()
 @endif
 */
void libis_cvec_mul_rvec_cscalar(int n, cmulti **z, rmulti **x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_rc(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_cz().
 @code{.c}
 libis_cvec_mul_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cmul_cz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_cz() に従う。
 @code{.c}
 libis_cvec_mul_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cmul_cz()
 @endif
 */
void libis_cvec_mul_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_zc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_zc().
 @code{.c}
 libis_cvec_mul_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cmul_zc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_zc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_zc() に従う。
 @code{.c}
 libis_cvec_mul_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cmul_zc()
 @endif
 */
void libis_cvec_mul_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_zc(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_cd().
 @code{.c}
 libis_cvec_mul_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_cmul_cd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_cd() に従う。
 @code{.c}
 libis_cvec_mul_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_cmul_cd()
 @endif
 */
void libis_cvec_mul_cvec_dscalar(int n, cmulti **z, cmulti **x, double y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_cd(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_dc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_dc().
 @code{.c}
 libis_cvec_mul_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cmul_dc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_dc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_dc() に従う。
 @code{.c}
 libis_cvec_mul_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cmul_dc()
 @endif
 */
void libis_cvec_mul_dvec_cscalar(int n, cmulti **z, double *x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_dc(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_rz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_rz().
 @code{.c}
 libis_cvec_mul_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cmul_rz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_rz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_rz() に従う。
 @code{.c}
 libis_cvec_mul_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cmul_rz()
 @endif
 */
void libis_cvec_mul_rvec_zscalar(int n, cmulti **z, rmulti **x, dcomplex y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_rz(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_zr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_zr().
 @code{.c}
 libis_cvec_mul_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cmul_zr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_zr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_zr() に従う。
 @code{.c}
 libis_cvec_mul_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cmul_zr()
 @endif
 */
void libis_cvec_mul_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_zr(z[i],x[i],y); }
}



///////////////////////////////////////////////////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_cc().
 @code{.c}
 libis_cvec_mul_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_cc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_cc() に従う。
 @code{.c}
 libis_cvec_mul_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_cc()
 @endif
 */
void libis_cvec_mul_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_cc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_cr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_cr().
 @code{.c}
 libis_cvec_mul_cscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cmul_cr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_cr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_cr() に従う。
 @code{.c}
 libis_cvec_mul_cscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cmul_cr()
 @endif
 */
void libis_cvec_mul_cscalar_rvec(int n, cmulti **z, cmulti *x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_cr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_rc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_rc().
 @code{.c}
 libis_cvec_mul_rscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_rc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_rc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_rc() に従う。
 @code{.c}
 libis_cvec_mul_rscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_rc()
 @endif
 */
void libis_cvec_mul_rscalar_cvec(int n, cmulti **z, rmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_rc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_cz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_cz().
 @code{.c}
 libis_cvec_mul_cscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cmul_cz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_cz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_cz() に従う。
 @code{.c}
 libis_cvec_mul_cscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cmul_cz()
 @endif
 */
void libis_cvec_mul_cscalar_zvec(int n, cmulti **z, cmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_cz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_zc().
 @code{.c}
 libis_cvec_mul_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_zc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_zc() に従う。
 @code{.c}
 libis_cvec_mul_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_zc()
 @endif
 */
void libis_cvec_mul_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_zc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_cd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_cd().
 @code{.c}
 libis_cvec_mul_cscalar_dvec(n, z, x, y);
 @endcode
 @see libis_cmul_cd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_cd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_cd() に従う。
 @code{.c}
 libis_cvec_mul_cscalar_dvec(n, z, x, y);
 @endcode
 @see libis_cmul_cd()
 @endif
 */
void libis_cvec_mul_cscalar_dvec(int n, cmulti **z, cmulti *x, double *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_cd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_dc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_dc().
 @code{.c}
 libis_cvec_mul_dscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_dc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_dc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_dc() に従う。
 @code{.c}
 libis_cvec_mul_dscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cmul_dc()
 @endif
 */
void libis_cvec_mul_dscalar_cvec(int n, cmulti **z, double x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_dc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_rz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_rz().
 @code{.c}
 libis_cvec_mul_rscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cmul_rz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_rz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_rz() に従う。
 @code{.c}
 libis_cvec_mul_rscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cmul_rz()
 @endif
 */
void libis_cvec_mul_rscalar_zvec(int n, cmulti **z, rmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_rz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_cmul_zr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmul_zr().
 @code{.c}
 libis_cvec_mul_zscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cmul_zr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_cmul_zr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmul_zr() に従う。
 @code{.c}
 libis_cvec_mul_zscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cmul_zr()
 @endif
 */
void libis_cvec_mul_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cmul_zr(z[i],x,y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_cc().
 @code{.c}
 libis_cvec_div_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_cc() に従う。
 @code{.c}
 libis_cvec_div_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cc()
 @endif
 */
void libis_cvec_div_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_cr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_cr().
 @code{.c}
 libis_cvec_div_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_cr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_cr() に従う。
 @code{.c}
 libis_cvec_div_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cr()
 @endif
 */
void libis_cvec_div_cvec_rvec(int n, cmulti **z, cmulti **x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_cr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_rc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_rc().
 @code{.c}
 libis_cvec_div_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_rc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_rc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_rc() に従う。
 @code{.c}
 libis_cvec_div_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_rc()
 @endif
 */
void libis_cvec_div_rvec_cvec(int n, cmulti **z, rmulti **x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_rc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_cz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_cz().
 @code{.c}
 libis_cvec_div_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_cz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_cz() に従う。
 @code{.c}
 libis_cvec_div_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cz()
 @endif
 */
void libis_cvec_div_cvec_zvec(int n, cmulti **z, cmulti **x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_cz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_zc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_zc().
 @code{.c}
 libis_cvec_div_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_zc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_zc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_zc() に従う。
 @code{.c}
 libis_cvec_div_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_zc()
 @endif
 */
void libis_cvec_div_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_zc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_cd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_cd().
 @code{.c}
 libis_cvec_div_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_cd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_cd() に従う。
 @code{.c}
 libis_cvec_div_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cd()
 @endif
 */
void libis_cvec_div_cvec_dvec(int n, cmulti **z, cmulti **x, double *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_cd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_dc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_dc().
 @code{.c}
 libis_cvec_div_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_dc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_dc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_dc() に従う。
 @code{.c}
 libis_cvec_div_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_dc()
 @endif
 */
void libis_cvec_div_dvec_cvec(int n, cmulti **z, double *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_dc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_rz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_rz().
 @code{.c}
 libis_cvec_div_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_cdiv_rz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_rz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_rz() に従う。
 @code{.c}
 libis_cvec_div_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_cdiv_rz()
 @endif
 */
void libis_cvec_div_rvec_zvec(int n, cmulti **z, rmulti **x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_rz(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_zr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_zr().
 @code{.c}
 libis_cvec_div_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_cdiv_zr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_zr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_zr() に従う。
 @code{.c}
 libis_cvec_div_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_cdiv_zr()
 @endif
 */
void libis_cvec_div_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_zr(z[i],x[i],y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_cc().
 @code{.c}
 libis_cvec_div_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_cc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_cc() に従う。
 @code{.c}
 libis_cvec_div_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_cc()
 @endif
 */
void libis_cvec_div_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_cr().
 @code{.c}
 libis_cvec_div_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_cr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_cr() に従う。
 @code{.c}
 libis_cvec_div_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_cr()
 @endif
 */
void libis_cvec_div_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_cr(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_rc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_rc().
 @code{.c}
 libis_cvec_div_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_rc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_rc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_rc() に従う。
 @code{.c}
 libis_cvec_div_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_rc()
 @endif
 */
void libis_cvec_div_rvec_cscalar(int n, cmulti **z, rmulti **x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_rc(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_cz().
 @code{.c}
 libis_cvec_div_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_cz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_cz() に従う。
 @code{.c}
 libis_cvec_div_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_cz()
 @endif
 */
void libis_cvec_div_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_zc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_zc().
 @code{.c}
 libis_cvec_div_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_zc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_zc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_zc() に従う。
 @code{.c}
 libis_cvec_div_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_zc()
 @endif
 */
void libis_cvec_div_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_zc(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_cd().
 @code{.c}
 libis_cvec_div_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_cd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_cd() に従う。
 @code{.c}
 libis_cvec_div_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_cd()
 @endif
 */
void libis_cvec_div_cvec_dscalar(int n, cmulti **z, cmulti **x, double y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_cd(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_dc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_dc().
 @code{.c}
 libis_cvec_div_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_dc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_dc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_dc() に従う。
 @code{.c}
 libis_cvec_div_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_dc()
 @endif
 */
void libis_cvec_div_dvec_cscalar(int n, cmulti **z, double *x, cmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_dc(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_rz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_rz().
 @code{.c}
 libis_cvec_div_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_rz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_rz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_rz() に従う。
 @code{.c}
 libis_cvec_div_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_rz()
 @endif
 */
void libis_cvec_div_rvec_zscalar(int n, cmulti **z, rmulti **x, dcomplex y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_rz(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_zr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_zr().
 @code{.c}
 libis_cvec_div_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_zr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_zr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_zr() に従う。
 @code{.c}
 libis_cvec_div_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cdiv_zr()
 @endif
 */
void libis_cvec_div_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_zr(z[i],x[i],y); }
}



///////////////////////////////////////////////////////

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_cc().
 @code{.c}
 libis_cvec_div_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_cc() に従う。
 @code{.c}
 libis_cvec_div_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cc()
 @endif
 */
void libis_cvec_div_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_cc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_cr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_cr().
 @code{.c}
 libis_cvec_div_cscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_cr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_cr() に従う。
 @code{.c}
 libis_cvec_div_cscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cr()
 @endif
 */
void libis_cvec_div_cscalar_rvec(int n, cmulti **z, cmulti *x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_cr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_rc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_rc().
 @code{.c}
 libis_cvec_div_rscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_rc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_rc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_rc() に従う。
 @code{.c}
 libis_cvec_div_rscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_rc()
 @endif
 */
void libis_cvec_div_rscalar_cvec(int n, cmulti **z, rmulti *x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_rc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_cz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_cz().
 @code{.c}
 libis_cvec_div_cscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_cz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_cz() に従う。
 @code{.c}
 libis_cvec_div_cscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cz()
 @endif
 */
void libis_cvec_div_cscalar_zvec(int n, cmulti **z, cmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_cz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_zc().
 @code{.c}
 libis_cvec_div_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_zc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_zc() に従う。
 @code{.c}
 libis_cvec_div_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_zc()
 @endif
 */
void libis_cvec_div_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_zc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_cd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_cd().
 @code{.c}
 libis_cvec_div_cscalar_dvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_cd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_cd() に従う。
 @code{.c}
 libis_cvec_div_cscalar_dvec(n, z, x, y);
 @endcode
 @see libis_cdiv_cd()
 @endif
 */
void libis_cvec_div_cscalar_dvec(int n, cmulti **z, cmulti *x, double *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_cd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_dc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_dc().
 @code{.c}
 libis_cvec_div_dscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_dc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_dc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_dc() に従う。
 @code{.c}
 libis_cvec_div_dscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cdiv_dc()
 @endif
 */
void libis_cvec_div_dscalar_cvec(int n, cmulti **z, double x, cmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_dc(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_rz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_rz().
 @code{.c}
 libis_cvec_div_rscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cdiv_rz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_rz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_rz() に従う。
 @code{.c}
 libis_cvec_div_rscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cdiv_rz()
 @endif
 */
void libis_cvec_div_rscalar_zvec(int n, cmulti **z, rmulti *x, dcomplex *y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_rz(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_cdiv_zr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cdiv_zr().
 @code{.c}
 libis_cvec_div_zscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cdiv_zr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_cdiv_zr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cdiv_zr() に従う。
 @code{.c}
 libis_cvec_div_zscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cdiv_zr()
 @endif
 */
void libis_cvec_div_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti **y)
{
    int i;
    for(i=0; i<n; i++){ libis_cdiv_zr(z[i],x,y[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cmax2_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmax2_cc().
 @code{.c}
 libis_cvec_max2_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cmax2_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_cmax2_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmax2_cc() に従う。
 @code{.c}
 libis_cvec_max2_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cmax2_cc()
 @endif
 */
void libis_cvec_max2_cvec_cvec   (int n, cmulti **z, cmulti **x, cmulti **y){ int i; for(i=0; i<n; i++){ libis_cmax2_cc(z[i],x[i],y[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cmax2_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmax2_cc().
 @code{.c}
 libis_cvec_max2_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cmax2_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_cmax2_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmax2_cc() に従う。
 @code{.c}
 libis_cvec_max2_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cmax2_cc()
 @endif
 */
void libis_cvec_max2_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti  *y){ int i; for(i=0; i<n; i++){ libis_cmax2_cc(z[i],x[i],y); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cmin2_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmin2_cc().
 @code{.c}
 libis_cvec_min2_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cmin2_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_cmin2_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmin2_cc() に従う。
 @code{.c}
 libis_cvec_min2_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cmin2_cc()
 @endif
 */
void libis_cvec_min2_cvec_cvec   (int n, cmulti **z, cmulti **x, cmulti **y){ int i; for(i=0; i<n; i++){ libis_cmin2_cc(z[i],x[i],y[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cmin2_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cmin2_cc().
 @code{.c}
 libis_cvec_min2_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cmin2_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_cmin2_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cmin2_cc() に従う。
 @code{.c}
 libis_cvec_min2_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cmin2_cc()
 @endif
 */
void libis_cvec_min2_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti  *y){ int i; for(i=0; i<n; i++){ libis_cmin2_cc(z[i],x[i],y); }}

//////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cadd_mul_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_mul_cc().
 @code{.c}
 libis_cvec_add_mul_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_mul_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_cadd_mul_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_mul_cc() に従う。
 @code{.c}
 libis_cvec_add_mul_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_mul_cc()
 @endif
 */
void libis_cvec_add_mul_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_mul_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cadd_mul_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_mul_cc().
 @code{.c}
 libis_cvec_add_mul_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cadd_mul_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_cadd_mul_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_mul_cc() に従う。
 @code{.c}
 libis_cvec_add_mul_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cadd_mul_cc()
 @endif
 */
void libis_cvec_add_mul_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_mul_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cadd_mul_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_mul_cr().
 @code{.c}
 libis_cvec_add_mul_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cadd_mul_cr()
 @else
 @brief `0 <= i < n` の各添字で `libis_cadd_mul_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_mul_cr() に従う。
 @code{.c}
 libis_cvec_add_mul_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cadd_mul_cr()
 @endif
 */
void libis_cvec_add_mul_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_mul_cr(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cadd_mul_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_mul_cz().
 @code{.c}
 libis_cvec_add_mul_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cadd_mul_cz()
 @else
 @brief `0 <= i < n` の各添字で `libis_cadd_mul_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_mul_cz() に従う。
 @code{.c}
 libis_cvec_add_mul_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cadd_mul_cz()
 @endif
 */
void libis_cvec_add_mul_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_mul_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cadd_mul_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_mul_cd().
 @code{.c}
 libis_cvec_add_mul_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_cadd_mul_cd()
 @else
 @brief `0 <= i < n` の各添字で `libis_cadd_mul_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_mul_cd() に従う。
 @code{.c}
 libis_cvec_add_mul_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_cadd_mul_cd()
 @endif
 */
void libis_cvec_add_mul_cvec_dscalar(int n, cmulti **z, cmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_mul_cd(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_csub_mul_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_mul_cc().
 @code{.c}
 libis_cvec_sub_mul_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_csub_mul_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_csub_mul_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_mul_cc() に従う。
 @code{.c}
 libis_cvec_sub_mul_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_csub_mul_cc()
 @endif
 */
void libis_cvec_sub_mul_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_mul_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_csub_mul_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_mul_cc().
 @code{.c}
 libis_cvec_sub_mul_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_csub_mul_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_csub_mul_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_mul_cc() に従う。
 @code{.c}
 libis_cvec_sub_mul_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_csub_mul_cc()
 @endif
 */
void libis_cvec_sub_mul_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_mul_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_csub_mul_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_mul_cr().
 @code{.c}
 libis_cvec_sub_mul_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_csub_mul_cr()
 @else
 @brief `0 <= i < n` の各添字で `libis_csub_mul_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_mul_cr() に従う。
 @code{.c}
 libis_cvec_sub_mul_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_csub_mul_cr()
 @endif
 */
void libis_cvec_sub_mul_cvec_rscalar(int n, cmulti **z, cmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_mul_cr(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_csub_mul_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_mul_cz().
 @code{.c}
 libis_cvec_sub_mul_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_csub_mul_cz()
 @else
 @brief `0 <= i < n` の各添字で `libis_csub_mul_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_mul_cz() に従う。
 @code{.c}
 libis_cvec_sub_mul_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_csub_mul_cz()
 @endif
 */
void libis_cvec_sub_mul_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_mul_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_csub_mul_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_mul_cd().
 @code{.c}
 libis_cvec_sub_mul_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_csub_mul_cd()
 @else
 @brief `0 <= i < n` の各添字で `libis_csub_mul_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_mul_cd() に従う。
 @code{.c}
 libis_cvec_sub_mul_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_csub_mul_cd()
 @endif
 */
void libis_cvec_sub_mul_cvec_dscalar(int n, cmulti **z, cmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_mul_cd(z[i],x[i],y); }
}






/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cadd_dot_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Accumulator. Each step computes `z[i] += conj(x) * y[i]`.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_dot_cc().
 @code{.c}
 libis_cvec_add_dot_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_dot_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_cadd_dot_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 各要素を `z[i] += conj(x) * y[i]` で更新する。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_dot_cc() に従う。
 @code{.c}
 libis_cvec_add_dot_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_dot_cc()
 @endif
 */
void libis_cvec_add_dot_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_dot_cc(z[i],x,y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cadd_dot_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Accumulator. Each step computes `z[i] += conj(x[i]) * y`.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_dot_cc().
 @code{.c}
 libis_cvec_add_dot_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cadd_dot_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_cadd_dot_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 各要素を `z[i] += conj(x[i]) * y` で更新する。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_dot_cc() に従う。
 @code{.c}
 libis_cvec_add_dot_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cadd_dot_cc()
 @endif
 */
void libis_cvec_add_dot_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_dot_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cadd_dot_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Accumulator. Each step computes `z[i] += conj(x) * y[i]`.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_dot_zc().
 @code{.c}
 libis_cvec_add_dot_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_dot_zc()
 @else
 @brief `0 <= i < n` の各添字で `libis_cadd_dot_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 各要素を `z[i] += conj(x) * y[i]` で更新する。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_dot_zc() に従う。
 @code{.c}
 libis_cvec_add_dot_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cadd_dot_zc()
 @endif
 */
void libis_cvec_add_dot_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_dot_zc(z[i],x,y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_cadd_dot_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Accumulator. Each step computes `z[i] += conj(x[i]) * y`.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cadd_dot_cz().
 @code{.c}
 libis_cvec_add_dot_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cadd_dot_cz()
 @else
 @brief `0 <= i < n` の各添字で `libis_cadd_dot_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 各要素を `z[i] += conj(x[i]) * y` で更新する。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cadd_dot_cz() に従う。
 @code{.c}
 libis_cvec_add_dot_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cadd_dot_cz()
 @endif
 */
void libis_cvec_add_dot_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ libis_cadd_dot_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_csub_dot_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Accumulator. Each step computes `z[i] -= conj(x[i]) * y[i]`.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_dot_cc().
 @code{.c}
 libis_cvec_sub_dot_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_csub_dot_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_csub_dot_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 各要素を `z[i] -= conj(x[i]) * y[i]` で更新する。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_dot_cc() に従う。
 @code{.c}
 libis_cvec_sub_dot_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_csub_dot_cc()
 @endif
 */
void libis_cvec_sub_dot_cvec_cvec(int n, cmulti **z, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_dot_cc(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_csub_dot_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Accumulator. Each step computes `z[i] -= conj(x) * y[i]`.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_dot_cc().
 @code{.c}
 libis_cvec_sub_dot_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_csub_dot_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_csub_dot_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 各要素を `z[i] -= conj(x) * y[i]` で更新する。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_dot_cc() に従う。
 @code{.c}
 libis_cvec_sub_dot_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_csub_dot_cc()
 @endif
 */
void libis_cvec_sub_dot_cscalar_cvec(int n, cmulti **z, cmulti *x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_dot_cc(z[i],x,y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_csub_dot_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Accumulator. Each step computes `z[i] -= conj(x[i]) * y`.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_dot_cc().
 @code{.c}
 libis_cvec_sub_dot_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_csub_dot_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_csub_dot_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 各要素を `z[i] -= conj(x[i]) * y` で更新する。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_dot_cc() に従う。
 @code{.c}
 libis_cvec_sub_dot_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_csub_dot_cc()
 @endif
 */
void libis_cvec_sub_dot_cvec_cscalar(int n, cmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_dot_cc(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_csub_dot_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Accumulator. Each step computes `z[i] -= conj(x) * y[i]`.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_dot_zc().
 @code{.c}
 libis_cvec_sub_dot_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_csub_dot_zc()
 @else
 @brief `0 <= i < n` の各添字で `libis_csub_dot_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 各要素を `z[i] -= conj(x) * y[i]` で更新する。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_dot_zc() に従う。
 @code{.c}
 libis_cvec_sub_dot_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_csub_dot_zc()
 @endif
 */
void libis_cvec_sub_dot_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_dot_zc(z[i],x,y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_csub_dot_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Accumulator. Each step computes `z[i] -= conj(x[i]) * y`.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_csub_dot_cz().
 @code{.c}
 libis_cvec_sub_dot_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_csub_dot_cz()
 @else
 @brief `0 <= i < n` の各添字で `libis_csub_dot_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 各要素を `z[i] -= conj(x[i]) * y` で更新する。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_csub_dot_cz() に従う。
 @code{.c}
 libis_cvec_sub_dot_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_csub_dot_cz()
 @endif
 */
void libis_cvec_sub_dot_cvec_zscalar(int n, cmulti **z, cmulti **x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ libis_csub_dot_cz(z[i],x[i],y); }
}

/**
 @if en
 @brief Matrix-vector operation `y = A x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y Output vector of length m.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input vector of length n.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_mul_cmat_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_zero(), libis_cadd_mul_cc(), libis_cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y = A x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 長さ m の出力ベクトル。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ n の入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_mul_cmat_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_zero(), libis_cadd_mul_cc(), libis_cvec_copy_cvec()
 @endif
 */
void libis_cvec_mul_cmat_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=libis_cvec_allocate_prec(m,libis_cvec_get_prec_max(m,y));
  for(i=0; i<m; i++){
    libis_cset_zero(z[i]); // z=0
    for(j=0; j<n; j++){
      libis_cadd_mul_cc(z[i],MAT(A,i,j,LDA),x[j]); // z+=A*x
    }
  }
  libis_cvec_copy_cvec(m,y,z); // y=z
  z=libis_cvec_free(m,z);
}

/**
 @if en
 @brief Matrix-vector operation `y += A x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y Vector of length m updated in place.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input vector of length n.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_add_mul_cmat_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_c(), libis_cadd_mul_cc(), libis_cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y += A x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y 長さ m のベクトルを更新。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ n の入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_add_mul_cmat_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_c(), libis_cadd_mul_cc(), libis_cvec_copy_cvec()
 @endif
 */
void libis_cvec_add_mul_cmat_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=libis_cvec_allocate_prec(m,libis_cvec_get_prec_max(m,y));
  for(i=0; i<m; i++){
    libis_cset_c(z[i],y[i]); // z=y
    for(j=0; j<n; j++){
      libis_cadd_mul_cc(z[i],MAT(A,i,j,LDA),x[j]); // z+=A*x
    }
  }
  libis_cvec_copy_cvec(m,y,z); // y=z
  z=libis_cvec_free(m,z);
}

/**
 @if en
 @brief Matrix-vector operation `y -= A x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y Vector of length m updated in place.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input vector of length n.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_sub_mul_cmat_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_c(), libis_csub_mul_cc(), libis_cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y -= A x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y 長さ m のベクトルを更新。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ n の入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_sub_mul_cmat_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_c(), libis_csub_mul_cc(), libis_cvec_copy_cvec()
 @endif
 */
void libis_cvec_sub_mul_cmat_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=libis_cvec_allocate_prec(m,libis_cvec_get_prec_max(m,y));
  for(i=0; i<m; i++){
    libis_cset_c(z[i],y[i]); // z=y
    for(j=0; j<n; j++){
      libis_csub_mul_cc(z[i],MAT(A,i,j,LDA),x[j]); // z-=A*x
    }
  }
  libis_cvec_copy_cvec(m,y,z); // y=z
  z=libis_cvec_free(m,z);
}

/**
 @if en
 @brief Matrix-vector operation `y = A^T x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y Output vector of length n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input vector of length m.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_mul_cmat_t_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_zero(), libis_cadd_mul_cc(), libis_cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y = A^T x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 長さ n の出力ベクトル。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ m の入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_mul_cmat_t_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_zero(), libis_cadd_mul_cc(), libis_cvec_copy_cvec()
 @endif
 */
void libis_cvec_mul_cmat_t_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=libis_cvec_allocate_prec(n,libis_cvec_get_prec_max(n,y));
  for(j=0; j<n; j++){
    libis_cset_zero(z[j]); // z=0
    for(i=0; i<m; i++){
      libis_cadd_mul_cc(z[j],MAT(A,i,j,LDA),x[i]); // z=A^T*x
    }
  }
  libis_cvec_copy_cvec(n,y,z); // y=z
  z=libis_cvec_free(n,z);
}

/**
 @if en
 @brief Matrix-vector operation `y += A^T x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y Vector of length n updated in place.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input vector of length m.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_add_mul_cmat_t_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_c(), libis_cadd_mul_cc(), libis_cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y += A^T x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y 長さ n のベクトルを更新。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ m の入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_add_mul_cmat_t_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_c(), libis_cadd_mul_cc(), libis_cvec_copy_cvec()
 @endif
 */
void libis_cvec_add_mul_cmat_t_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=libis_cvec_allocate_prec(n,libis_cvec_get_prec_max(n,y));
  for(j=0; j<n; j++){
    libis_cset_c(z[j],y[j]); // z=y
    for(i=0; i<m; i++){
      libis_cadd_mul_cc(z[j],MAT(A,i,j,LDA),x[i]); // z+=A^T*x
    }
  }
  libis_cvec_copy_cvec(n,y,z); // y=z
  z=libis_cvec_free(n,z);
}

/**
 @if en
 @brief Matrix-vector operation `y -= A^T x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y Vector of length n updated in place.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input vector of length m.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_sub_mul_cmat_t_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_c(), libis_csub_mul_cc(), libis_cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y -= A^T x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y 長さ n のベクトルを更新。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ m の入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_sub_mul_cmat_t_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_c(), libis_csub_mul_cc(), libis_cvec_copy_cvec()
 @endif
 */
void libis_cvec_sub_mul_cmat_t_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=libis_cvec_allocate_prec(n,libis_cvec_get_prec_max(n,y));
  for(j=0; j<n; j++){
    libis_cset_c(z[j],y[j]); // z=y
    for(i=0; i<m; i++){
      libis_csub_mul_cc(z[j],MAT(A,i,j,LDA),x[i]); // z-=A^T*x
    }
  }
  libis_cvec_copy_cvec(n,y,z); // y=z
  z=libis_cvec_free(n,z);
}

/**
 @if en
 @brief Matrix-vector operation `y = A^H x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y Output vector of length n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input vector of length m.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_mul_cmat_ct_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_zero(), libis_cadd_dot_cc(), libis_cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y = A^H x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 長さ n の出力ベクトル。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ m の入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_mul_cmat_ct_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_zero(), libis_cadd_dot_cc(), libis_cvec_copy_cvec()
 @endif
 */
void libis_cvec_mul_cmat_ct_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=libis_cvec_allocate_prec(n,libis_cvec_get_prec_max(n,y));
  for(j=0; j<n; j++){
    libis_cset_zero(z[j]); // z=0
    for(i=0; i<m; i++){
      libis_cadd_dot_cc(z[j],MAT(A,i,j,LDA),x[i]); // z=A'*x
    }
  }
  libis_cvec_copy_cvec(n,y,z); // y=z
  z=libis_cvec_free(n,z);
}

/**
 @if en
 @brief Matrix-vector operation `y += A^H x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y Vector of length n updated in place.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input vector of length m.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_add_mul_cmat_ct_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_c(), libis_cadd_dot_cc(), libis_cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y += A^H x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y 長さ n のベクトルを更新。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ m の入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_add_mul_cmat_ct_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_c(), libis_cadd_dot_cc(), libis_cvec_copy_cvec()
 @endif
 */
void libis_cvec_add_mul_cmat_ct_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=libis_cvec_allocate_prec(n,libis_cvec_get_prec_max(n,y));
  for(j=0; j<n; j++){
    libis_cset_c(z[j],y[j]); // z=y
    for(i=0; i<m; i++){
      libis_cadd_dot_cc(z[j],MAT(A,i,j,LDA),x[i]); // z+=A'*x
    }
  }
  libis_cvec_copy_cvec(n,y,z); // y=z
  z=libis_cvec_free(n,z);
}

/**
 @if en
 @brief Matrix-vector operation `y -= A^H x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y Vector of length n updated in place.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input vector of length m.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_sub_mul_cmat_ct_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_c(), libis_csub_dot_cc(), libis_cvec_copy_cvec()
 @else
 @brief 行列ベクトル演算 `y -= A^H x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y 長さ n のベクトルを更新。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ m の入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_sub_mul_cmat_ct_cvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cvec_get_prec_max(), libis_cset_c(), libis_csub_dot_cc(), libis_cvec_copy_cvec()
 @endif
 */
void libis_cvec_sub_mul_cmat_ct_cvec(int m, int n, cmulti **y, cmulti **A, int LDA, cmulti **x)
{
  int i,j;
  cmulti **z=NULL;
  z=libis_cvec_allocate_prec(n,libis_cvec_get_prec_max(n,y));
  for(j=0; j<n; j++){
    libis_cset_c(z[j],y[j]); // z=y
    for(i=0; i<m; i++){
      libis_csub_dot_cc(z[j],MAT(A,i,j,LDA),x[i]); // z-=A'*x
    }
  }
  libis_cvec_copy_cvec(n,y,z); // y=z
  z=libis_cvec_free(n,z);
}

/**
 @if en
 @brief Sum the entries.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_csum_cvec(value, n, x);
 @endcode
 @see libis_cset_zero(), libis_cadd_cc()
 @else
 @brief 要素の総和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_csum_cvec(value, n, x);
 @endcode
 @see libis_cset_zero(), libis_cadd_cc()
 @endif
 */
void libis_csum_cvec(cmulti *value, int n, cmulti **x)
{
  int i;
  libis_cset_zero(value);
  for(i=0; i<n; i++){ libis_cadd_cc(value,value,x[i]); }
}

/**
 @if en
 @brief Sum of squared magnitudes.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rsum_pow2_abs_cvec(value, n, x);
 @endcode
 @see libis_rset_zero(), libis_radd_abs2_c()
 @else
 @brief 絶対値の二乗和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsum_pow2_abs_cvec(value, n, x);
 @endcode
 @see libis_rset_zero(), libis_radd_abs2_c()
 @endif
 */
void libis_rsum_pow2_abs_cvec(rmulti *value, int n, cmulti **x)
{
  int i;
  libis_rset_zero(value);
  for(i=0; i<n; i++){ libis_radd_abs2_c(value,x[i]); }
}

/**
 @if en
 @brief Hermitian inner product with x conjugated.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cinnprod_cvec_cvec(value, n, x, y);
 @endcode
 @see libis_cset_zero(), libis_cadd_dot_cc()
 @else
 @brief x の共役を取るエルミート内積。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cinnprod_cvec_cvec(value, n, x, y);
 @endcode
 @see libis_cset_zero(), libis_cadd_dot_cc()
 @endif
 */
void libis_cinnprod_cvec_cvec(cmulti *value, int n, cmulti **x, cmulti **y)
{
  int i;
  libis_cset_zero(value);
  for(i=0; i<n; i++){ libis_cadd_dot_cc(value,x[i],y[i]); }
}

/**
 @if en
 @brief Maximum entry.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input vector in the current complex comparison mode.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmax_cvec(value, n, x);
 @endcode
 @see libis_cset_c(), libis_gt_cc()
 @else
 @brief 最大要素。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 現在の複素数比較方式で比較する入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmax_cvec(value, n, x);
 @endcode
 @see libis_cset_c(), libis_gt_cc()
 @endif
 */
void libis_cmax_cvec(cmulti *value, int n, cmulti **x)
{
  int i;
  libis_cset_c(value,x[0]);      // value=x[0]
  for(i=1; i<n; i++){
    if(libis_gt_cc(x[i],value)){ // x[i]>value
      libis_cset_c(value,x[i]);  // value=x[i]
    }
  }
}

/**
 @if en
 @brief Minimum entry.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input vector in the current complex comparison mode.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmin_cvec(value, n, x);
 @endcode
 @see libis_cset_c(), libis_lt_cc()
 @else
 @brief 最小要素。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 現在の複素数比較方式で比較する入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmin_cvec(value, n, x);
 @endcode
 @see libis_cset_c(), libis_lt_cc()
 @endif
 */
void libis_cmin_cvec(cmulti *value, int n, cmulti **x)
{
  int i;
  libis_cset_c(value,x[0]);      // value=x[0]
  for(i=1; i<n; i++){
    if(libis_lt_cc(x[i],value)){ // x[i]<value
      libis_cset_c(value,x[i]);  // value=x[i]
    }
  }
}

/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_cc().
 @code{.c}
 libis_cvec_pow_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_cc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_cc() に従う。
 @code{.c}
 libis_cvec_pow_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_cc()
 @endif
 */
void libis_cvec_pow_cvec_cvec(int n, cmulti **z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_cc(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_cr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_cr().
 @code{.c}
 libis_cvec_pow_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_cpow_cr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_cr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_cr() に従う。
 @code{.c}
 libis_cvec_pow_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_cpow_cr()
 @endif
 */
void libis_cvec_pow_cvec_rvec(int n, cmulti **z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_cr(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_rc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_rc().
 @code{.c}
 libis_cvec_pow_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_rc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_rc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_rc() に従う。
 @code{.c}
 libis_cvec_pow_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_rc()
 @endif
 */
void libis_cvec_pow_rvec_cvec(int n, cmulti **z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_rc(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_rr().
 @code{.c}
 libis_cvec_pow_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_cpow_rr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_rr() に従う。
 @code{.c}
 libis_cvec_pow_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_cpow_rr()
 @endif
 */
void libis_cvec_pow_rvec_rvec(int n, cmulti **z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_rr(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_cz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_cz().
 @code{.c}
 libis_cvec_pow_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_cpow_cz()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_cz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_cz() に従う。
 @code{.c}
 libis_cvec_pow_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_cpow_cz()
 @endif
 */
void libis_cvec_pow_cvec_zvec(int n, cmulti **z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ libis_cpow_cz(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_zc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_zc().
 @code{.c}
 libis_cvec_pow_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_zc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_zc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_zc() に従う。
 @code{.c}
 libis_cvec_pow_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_zc()
 @endif
 */
void libis_cvec_pow_zvec_cvec(int n, cmulti **z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_zc(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_cd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_cd().
 @code{.c}
 libis_cvec_pow_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_cpow_cd()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_cd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_cd() に従う。
 @code{.c}
 libis_cvec_pow_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_cpow_cd()
 @endif
 */
void libis_cvec_pow_cvec_dvec(int n, cmulti **z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ libis_cpow_cd(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_dc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_dc().
 @code{.c}
 libis_cvec_pow_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_dc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_dc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_dc() に従う。
 @code{.c}
 libis_cvec_pow_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_dc()
 @endif
 */
void libis_cvec_pow_dvec_cvec(int n, cmulti **z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_dc(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_rz(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_rz().
 @code{.c}
 libis_cvec_pow_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_cpow_rz()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_rz(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_rz() に従う。
 @code{.c}
 libis_cvec_pow_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_cpow_rz()
 @endif
 */
void libis_cvec_pow_rvec_zvec(int n, cmulti **z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ libis_cpow_rz(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_zr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_zr().
 @code{.c}
 libis_cvec_pow_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_cpow_zr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_zr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_zr() に従う。
 @code{.c}
 libis_cvec_pow_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_cpow_zr()
 @endif
 */
void libis_cvec_pow_zvec_rvec(int n, cmulti **z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_zr(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_ci(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_ci().
 @code{.c}
 libis_cvec_pow_cvec_iscalar(n, z, x, y);
 @endcode
 @see libis_cpow_ci()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_ci(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_ci() に従う。
 @code{.c}
 libis_cvec_pow_cvec_iscalar(n, z, x, y);
 @endcode
 @see libis_cpow_ci()
 @endif
 */
void libis_cvec_pow_cvec_iscalar(int n, cmulti **z, cmulti  **x, int      y){ int i; for(i=0; i<n; i++){ libis_cpow_ci(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_cc().
 @code{.c}
 libis_cvec_pow_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cpow_cc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_cc() に従う。
 @code{.c}
 libis_cvec_pow_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cpow_cc()
 @endif
 */
void libis_cvec_pow_cvec_cscalar(int n, cmulti **z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ libis_cpow_cc(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_cr().
 @code{.c}
 libis_cvec_pow_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cpow_cr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_cr() に従う。
 @code{.c}
 libis_cvec_pow_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cpow_cr()
 @endif
 */
void libis_cvec_pow_cvec_rscalar(int n, cmulti **z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ libis_cpow_cr(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_rc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_rc().
 @code{.c}
 libis_cvec_pow_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cpow_rc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_rc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_rc() に従う。
 @code{.c}
 libis_cvec_pow_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cpow_rc()
 @endif
 */
void libis_cvec_pow_rvec_cscalar(int n, cmulti **z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ libis_cpow_rc(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_rr().
 @code{.c}
 libis_cvec_pow_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cpow_rr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_rr() に従う。
 @code{.c}
 libis_cvec_pow_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cpow_rr()
 @endif
 */
void libis_cvec_pow_rvec_rscalar(int n, cmulti **z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ libis_cpow_rr(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_cz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_cz().
 @code{.c}
 libis_cvec_pow_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cpow_cz()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_cz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_cz() に従う。
 @code{.c}
 libis_cvec_pow_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cpow_cz()
 @endif
 */
void libis_cvec_pow_cvec_zscalar(int n, cmulti **z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ libis_cpow_cz(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_zc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_zc().
 @code{.c}
 libis_cvec_pow_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cpow_zc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_zc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_zc() に従う。
 @code{.c}
 libis_cvec_pow_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cpow_zc()
 @endif
 */
void libis_cvec_pow_zvec_cscalar(int n, cmulti **z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ libis_cpow_zc(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_cd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_cd().
 @code{.c}
 libis_cvec_pow_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_cpow_cd()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_cd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_cd() に従う。
 @code{.c}
 libis_cvec_pow_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_cpow_cd()
 @endif
 */
void libis_cvec_pow_cvec_dscalar(int n, cmulti **z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ libis_cpow_cd(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_dc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_dc().
 @code{.c}
 libis_cvec_pow_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cpow_dc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_dc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_dc() に従う。
 @code{.c}
 libis_cvec_pow_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_cpow_dc()
 @endif
 */
void libis_cvec_pow_dvec_cscalar(int n, cmulti **z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ libis_cpow_dc(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_rz(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_rz().
 @code{.c}
 libis_cvec_pow_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cpow_rz()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_rz(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_rz() に従う。
 @code{.c}
 libis_cvec_pow_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_cpow_rz()
 @endif
 */
void libis_cvec_pow_rvec_zscalar(int n, cmulti **z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ libis_cpow_rz(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_zr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_zr().
 @code{.c}
 libis_cvec_pow_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cpow_zr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_zr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_zr() に従う。
 @code{.c}
 libis_cvec_pow_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_cpow_zr()
 @endif
 */
void libis_cvec_pow_zvec_rscalar(int n, cmulti **z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ libis_cpow_zr(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_cc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_cc().
 @code{.c}
 libis_cvec_pow_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_cc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_cc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_cc() に従う。
 @code{.c}
 libis_cvec_pow_cscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_cc()
 @endif
 */
void libis_cvec_pow_cscalar_cvec(int n, cmulti **z, cmulti  *x, cmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_cc(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_cr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_cr().
 @code{.c}
 libis_cvec_pow_cscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cpow_cr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_cr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_cr() に従う。
 @code{.c}
 libis_cvec_pow_cscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cpow_cr()
 @endif
 */
void libis_cvec_pow_cscalar_rvec(int n, cmulti **z, cmulti  *x, rmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_cr(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_rc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_rc().
 @code{.c}
 libis_cvec_pow_rscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_rc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_rc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_rc() に従う。
 @code{.c}
 libis_cvec_pow_rscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_rc()
 @endif
 */
void libis_cvec_pow_rscalar_cvec(int n, cmulti **z, rmulti  *x, cmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_rc(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_rr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_rr().
 @code{.c}
 libis_cvec_pow_rscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cpow_rr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_rr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_rr() に従う。
 @code{.c}
 libis_cvec_pow_rscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cpow_rr()
 @endif
 */
void libis_cvec_pow_rscalar_rvec(int n, cmulti **z, rmulti  *x, rmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_rr(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_cz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_cz().
 @code{.c}
 libis_cvec_pow_cscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cpow_cz()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_cz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_cz() に従う。
 @code{.c}
 libis_cvec_pow_cscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cpow_cz()
 @endif
 */
void libis_cvec_pow_cscalar_zvec(int n, cmulti **z, cmulti  *x, dcomplex *y){ int i; for(i=0; i<n; i++){ libis_cpow_cz(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_zc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_zc().
 @code{.c}
 libis_cvec_pow_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_zc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_zc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_zc() に従う。
 @code{.c}
 libis_cvec_pow_zscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_zc()
 @endif
 */
void libis_cvec_pow_zscalar_cvec(int n, cmulti **z, dcomplex x, cmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_zc(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_cd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_cd().
 @code{.c}
 libis_cvec_pow_cscalar_dvec(n, z, x, y);
 @endcode
 @see libis_cpow_cd()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_cd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_cd() に従う。
 @code{.c}
 libis_cvec_pow_cscalar_dvec(n, z, x, y);
 @endcode
 @see libis_cpow_cd()
 @endif
 */
void libis_cvec_pow_cscalar_dvec(int n, cmulti **z, cmulti  *x, double   *y){ int i; for(i=0; i<n; i++){ libis_cpow_cd(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_dc(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_dc().
 @code{.c}
 libis_cvec_pow_dscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_dc()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_dc(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_dc() に従う。
 @code{.c}
 libis_cvec_pow_dscalar_cvec(n, z, x, y);
 @endcode
 @see libis_cpow_dc()
 @endif
 */
void libis_cvec_pow_dscalar_cvec(int n, cmulti **z, double   x, cmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_dc(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_rz(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_rz().
 @code{.c}
 libis_cvec_pow_rscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cpow_rz()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_rz(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_rz() に従う。
 @code{.c}
 libis_cvec_pow_rscalar_zvec(n, z, x, y);
 @endcode
 @see libis_cpow_rz()
 @endif
 */
void libis_cvec_pow_rscalar_zvec(int n, cmulti **z, rmulti  *x, dcomplex *y){ int i; for(i=0; i<n; i++){ libis_cpow_rz(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_cpow_zr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cpow_zr().
 @code{.c}
 libis_cvec_pow_zscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cpow_zr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_cpow_zr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cpow_zr() に従う。
 @code{.c}
 libis_cvec_pow_zscalar_rvec(n, z, x, y);
 @endcode
 @see libis_cpow_zr()
 @endif
 */
void libis_cvec_pow_zscalar_rvec(int n, cmulti **z, dcomplex x, rmulti  **y){ int i; for(i=0; i<n; i++){ libis_cpow_zr(z[i],x,y[i]); } }

/**
 @if en
 @brief Elementwise log2 of the magnitude.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rvec_log2_abs_cvec(n, y, x);
 @endcode
 @see libis_rabs_c(), libis_rlog2_r()
 @else
 @brief 要素別に絶対値の底 2 の対数を計算。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_log2_abs_cvec(n, y, x);
 @endcode
 @see libis_rabs_c(), libis_rlog2_r()
 @endif
 */
void libis_rvec_log2_abs_cvec(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){
    libis_rabs_c(y[i],x[i]);
    libis_rlog2_r(y[i],y[i]);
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
 libis_cvec_normalize_cvec(n, y, x);
 @endcode
 @see libis_rallocate_prec(), libis_cvec_get_prec_max(), libis_rnorm2_cvec(), libis_rinv_r(), libis_cvec_mul_cvec_rscalar()
 @else
 @brief ノルムの逆数を掛けて正規化。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_cvec_normalize_cvec(n, y, x);
 @endcode
 @see libis_rallocate_prec(), libis_cvec_get_prec_max(), libis_rnorm2_cvec(), libis_rinv_r(), libis_cvec_mul_cvec_rscalar()
 @endif
 */
void libis_cvec_normalize_cvec(int n, cmulti **y, cmulti **x)
{
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_cvec_get_prec_max(n,y));
  libis_rnorm2_cvec(a,n,x);   // a=sqrt(x'*x)
  libis_rinv_r(a,a);           // a=1/sqrt(x'*x)
  libis_cvec_mul_cvec_rscalar(n,y,x,a); // y=x/sqrt(x'*x)
  a=libis_rmfree(a);
}

/**
 @if en
 @brief Normalize to unit length and adjust the first largest-magnitude entry to be positive real.
 @param[in] n Positive element count.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 libis_cvec_normalize_sgn_cvec(n, y, x);
 @endcode
 @see libis_cvec_get_prec_max(), libis_rallocate_prec(), libis_callocate_prec(), libis_rmax_abs_cvec_index(), libis_cnormalize_c()
 @else
 @brief 単位ノルムに正規化し、絶対値最大の最初の要素が正の実数になるように調整。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_cvec_normalize_sgn_cvec(n, y, x);
 @endcode
 @see libis_cvec_get_prec_max(), libis_rallocate_prec(), libis_callocate_prec(), libis_rmax_abs_cvec_index(), libis_cnormalize_c()
 @endif
 */
void libis_cvec_normalize_sgn_cvec(int n, cmulti **y, cmulti **x)
{
  int prec,k=-1;
  rmulti *a=NULL;
  cmulti *b=NULL;
  // allocate
  prec=libis_cvec_get_prec_max(n,y);
  a=libis_rallocate_prec(prec);
  b=libis_callocate_prec(prec);
  // compute
  libis_rmax_abs_cvec_index(a,n,x,&k); // a=abs(x[k])
  libis_cnormalize_c(b,x[k]);     // b=sgn(x[k])
  libis_cconj_c(b,b);             // b=conj(sgn(x[k]))
  libis_rnorm2_cvec(a,n,x);      // a=sqrt(x'*x)
  libis_cdiv_cr(b,b,a);         // b=conj(sgn(x[k]))/sqrt(x'*x)
  libis_cvec_mul_cvec_cscalar(n,y,x,b);    // y=x*(conj(sgn(x[k]))/sqrt(x'*x))
  // done
  a=libis_rmfree(a);
  b=libis_cmfree(b);
}

/**
 @if en
 @brief Remove the projection onto a unit vector.
 @param[in] n Positive element count.
 @param[in,out] y Initial data and updated result.
 @param[in] x Unit vector defining the direction to remove.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_orthogonalize(n, y, x);
 @endcode
 @see libis_callocate_prec(), libis_cvec_get_prec_max(), libis_cinnprod_cvec_cvec(), libis_cvec_sub_mul_cvec_cscalar(), libis_cmfree()
 @else
 @brief 単位ベクトル方向の射影を除去。
 @param[in] n 正の要素数。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 取り除く方向の単位ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_orthogonalize(n, y, x);
 @endcode
 @see libis_callocate_prec(), libis_cvec_get_prec_max(), libis_cinnprod_cvec_cvec(), libis_cvec_sub_mul_cvec_cscalar(), libis_cmfree()
 @endif
 */
void libis_cvec_orthogonalize(int n, cmulti **y, cmulti **x)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_cvec_get_prec_max(n,y));
  libis_cinnprod_cvec_cvec(a,n,x,y);   // a=x'*y
  libis_cvec_sub_mul_cvec_cscalar(n,y,x,a); // y-=x*a
  a=libis_cmfree(a);
}

/**
 @if en
 @brief Euclidean norm.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rnorm2_cvec(value, n, x);
 @endcode
 @see libis_rsum_pow2_abs_cvec(), libis_rsqrt_r()
 @else
 @brief ユークリッドノルム。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rnorm2_cvec(value, n, x);
 @endcode
 @see libis_rsum_pow2_abs_cvec(), libis_rsqrt_r()
 @endif
 */
void libis_rnorm2_cvec(rmulti *value, int n, cmulti **x)
{
  libis_rsum_pow2_abs_cvec(value,n,x); // value=sum(abs(x).^2)
  libis_rsqrt_r(value,value);       // value=sqrt(value)
}

/**
 @if en
 @brief Arithmetic mean, sum divided by n.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_caverage_cvec(value, n, x);
 @endcode
 @see libis_csum_cvec(), libis_cdiv_cd()
 @else
 @brief 算術平均（総和を n で除算）。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_caverage_cvec(value, n, x);
 @endcode
 @see libis_csum_cvec(), libis_cdiv_cd()
 @endif
 */
void libis_caverage_cvec(cmulti *value, int n, cmulti **x)
{
  libis_csum_cvec(value,n,x);
  libis_cdiv_cd(value,value,n);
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
 libis_rmax_pow2_abs_sub_cvec_cvec(value, n, x, y);
 @endcode
 @see libis_callocate_prec(), libis_rget_prec(), libis_rallocate_prec(), libis_csub_cc(), libis_rabs2_c()
 @else
 @brief 差の絶対値の二乗の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmax_pow2_abs_sub_cvec_cvec(value, n, x, y);
 @endcode
 @see libis_callocate_prec(), libis_rget_prec(), libis_rallocate_prec(), libis_csub_cc(), libis_rabs2_c()
 @endif
 */
void libis_rmax_pow2_abs_sub_cvec_cvec(rmulti *value, int n, cmulti **x, cmulti **y)
{
  int i;
  cmulti *a=NULL;
  rmulti *b=NULL;
  a=libis_callocate_prec(libis_rget_prec(value));
  b=libis_rallocate_prec(libis_rget_prec(value));
  libis_csub_cc(a,x[0],y[0]);  // a=x[0]-y[0]
  libis_rabs2_c(value,a);     // value=(abs(x[0]-y[0]))^2
  for(i=1; i<n; i++){
    libis_csub_cc(a,x[i],y[i]); // a=x[i]-y[i]
    libis_rabs2_c(b,a);        // b=(abs(x[i]-y[i]))^2
    if(libis_gt_rr(b,value)){
      libis_rset_r(value,b);     // value=b
    }
  }
  a=libis_cmfree(a);
  b=libis_rmfree(b);
}

/**
 @if en
 @brief Absolute value. For `0 <= i < n`, evaluate `libis_rabs_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rabs_c().
 @code{.c}
 libis_rvec_abs_cvec(n, y, x);
 @endcode
 @see libis_rabs_c()
 @else
 @brief 絶対値。`0 <= i < n` の各添字で `libis_rabs_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rabs_c() に従う。
 @code{.c}
 libis_rvec_abs_cvec(n, y, x);
 @endcode
 @see libis_rabs_c()
 @endif
 */
void libis_rvec_abs_cvec(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rabs_c(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rabs_sub_cc(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rabs_sub_cc().
 @code{.c}
 libis_rvec_abs_sub_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_rabs_sub_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_rabs_sub_cc(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rabs_sub_cc() に従う。
 @code{.c}
 libis_rvec_abs_sub_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_rabs_sub_cc()
 @endif
 */
void libis_rvec_abs_sub_cvec_cvec(int n, rmulti **z, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){
    libis_rabs_sub_cc(z[i],x[i],y[i]);
  }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rabs_sub_cc(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rabs_sub_cc().
 @code{.c}
 libis_rvec_abs_sub_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_rabs_sub_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_rabs_sub_cc(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rabs_sub_cc() に従う。
 @code{.c}
 libis_rvec_abs_sub_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_rabs_sub_cc()
 @endif
 */
void libis_rvec_abs_sub_cvec_cscalar(int n, rmulti **z, cmulti **x, cmulti *y)
{
  int i;
  for(i=0; i<n; i++){
    libis_rabs_sub_cc(z[i],x[i],y);
  }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rabs_sub_cr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rabs_sub_cr().
 @code{.c}
 libis_rvec_abs_sub_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rabs_sub_cr()
 @else
 @brief `0 <= i < n` の各添字で `libis_rabs_sub_cr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rabs_sub_cr() に従う。
 @code{.c}
 libis_rvec_abs_sub_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rabs_sub_cr()
 @endif
 */
void libis_rvec_abs_sub_cvec_rscalar(int n, rmulti **z, cmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){
    libis_rabs_sub_cr(z[i],x[i],y);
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
 libis_rsum_abs_cvec(value, n, x);
 @endcode
 @see libis_rset_zero(), libis_radd_abs_c()
 @else
 @brief 絶対値の総和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsum_abs_cvec(value, n, x);
 @endcode
 @see libis_rset_zero(), libis_radd_abs_c()
 @endif
 */
void libis_rsum_abs_cvec(rmulti *value, int n, cmulti **x)
{
  int i;
  libis_rset_zero(value); // value=0
  for(i=0; i<n; i++){ libis_radd_abs_c(value,x[i]); } // value+=abs(x[i])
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
 libis_rsum_abs_sub_cvec_cvec(value, n, x, y);
 @endcode
 @see libis_callocate_prec(), libis_rget_prec(), libis_rset_zero(), libis_csub_cc(), libis_radd_abs_c()
 @else
 @brief 差の絶対値の総和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsum_abs_sub_cvec_cvec(value, n, x, y);
 @endcode
 @see libis_callocate_prec(), libis_rget_prec(), libis_rset_zero(), libis_csub_cc(), libis_radd_abs_c()
 @endif
 */
void libis_rsum_abs_sub_cvec_cvec(rmulti *value, int n, cmulti **x, cmulti **y)
{
  int i;
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_rget_prec(value));
  libis_rset_zero(value); // value=0
  for(i=0; i<n; i++){
    libis_csub_cc(a,x[i],y[i]); // a=x[i]-y[i]
    libis_radd_abs_c(value,a); // value+=abs(x[i]-y[i])
  }
  a=libis_cmfree(a);
}

/**
 @if en
 @brief Maximum magnitude.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmax_abs_cvec(value, n, x);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs2_c(), libis_gt_rr(), libis_rset_r()
 @else
 @brief 絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmax_abs_cvec(value, n, x);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs2_c(), libis_gt_rr(), libis_rset_r()
 @endif
 */
void libis_rmax_abs_cvec(rmulti *value, int n, cmulti **x)
{
  int i;
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_rget_prec(value));
  libis_rabs2_c(value,x[0]);  // value=abs(x[0])^2
  for(i=1; i<n; i++){
    libis_rabs2_c(a,x[i]);    // a=abs(x[i])^2
    if(libis_gt_rr(a,value)){    // a>value
      libis_rset_r(value,a); // value=a
    }
  }
  libis_rsqrt_r(value,value); // value=sqrt(value)
  a=libis_rmfree(a);            // free
}

/**
 @if en
 @brief Largest absolute component among all real and imaginary parts.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmax_absc_cvec(value, n, x);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @else
 @brief 全要素の実部と虚部を別々に扱ったときの絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmax_absc_cvec(value, n, x);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @endif
 */
void libis_rmax_absc_cvec(rmulti *value, int n, cmulti **x)
{
  int i;
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_rget_prec(value));
  libis_rabs_r(value,C_R(x[0]));
  libis_rabs_r(a,C_I(x[0]));
  if(libis_gt_rr(a,value)){ libis_rset_r(value,a); }
  for(i=1; i<n; i++){
    libis_rabs_r(a,C_R(x[i]));
    if(libis_gt_rr(a,value)){ libis_rset_r(value,a); }
    libis_rabs_r(a,C_I(x[i]));
    if(libis_gt_rr(a,value)){ libis_rset_r(value,a); }
  }
  a=libis_rmfree(a);
}

/**
 @if en
 @brief Maximum magnitude.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[out] I First extremum index (zero-based), or NULL to omit.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmax_abs_cvec_index(value, n, x, I);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs2_c(), libis_gt_rr(), libis_rset_r()
 @else
 @brief 絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 最初の極値の添字（0 始まり）。不要なら NULL。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmax_abs_cvec_index(value, n, x, I);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs2_c(), libis_gt_rr(), libis_rset_r()
 @endif
 */
void libis_rmax_abs_cvec_index(rmulti *value, int n, cmulti **x, int *I)
{
  int i;
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_rget_prec(value));
  libis_rabs2_c(value,x[0]);   // value=abs(x[0])^2
  if(I!=NULL){ (*I)=0; }  // I=i
  for(i=1; i<n; i++){
    libis_rabs2_c(a,x[i]);     // a=abs(x[i])^2
    if(libis_gt_rr(a,value)){     // a>value
      libis_rset_r(value,a);  // value=a
      if(I!=NULL){ (*I)=i; } // I=i
    }
  }
  libis_rsqrt_r(value,value); // value=sqrt(value)
  a=libis_rmfree(a);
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
 libis_rmax_abs_sub_cvec_cvec(value, n, x, y);
 @endcode
 @see libis_callocate_prec(), libis_rget_prec(), libis_rallocate_prec(), libis_csub_cc(), libis_rabs2_c()
 @else
 @brief 差の絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmax_abs_sub_cvec_cvec(value, n, x, y);
 @endcode
 @see libis_callocate_prec(), libis_rget_prec(), libis_rallocate_prec(), libis_csub_cc(), libis_rabs2_c()
 @endif
 */
void libis_rmax_abs_sub_cvec_cvec(rmulti *value, int n, cmulti **x, cmulti **y)
{
  int i;
  cmulti *a=NULL;
  rmulti *b=NULL;
  a=libis_callocate_prec(libis_rget_prec(value));
  b=libis_rallocate_prec(libis_rget_prec(value));
  libis_csub_cc(a,x[0],y[0]);  // a=x[0]-y[0]
  libis_rabs2_c(value,a);     // value=abs(x[0]-y[0])^2
  for(i=1; i<n; i++){
    libis_csub_cc(a,x[i],y[i]); // a=x[i]-y[i]
    libis_rabs2_c(b,a);        // b=abs(x[i]-y[i])^2
    if(libis_gt_rr(b,value)){
      libis_rset_r(value,b);  // value=b
    }
  }
  libis_rsqrt_r(value,value); // value=sqrt(value)
  a=libis_cmfree(a);
  b=libis_rmfree(b);
}

/**
 @if en
 @brief Minimum magnitude.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmin_abs_cvec(value, n, x);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs2_c(), libis_lt_rr(), libis_rset_r()
 @else
 @brief 絶対値の最小値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmin_abs_cvec(value, n, x);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs2_c(), libis_lt_rr(), libis_rset_r()
 @endif
 */
void libis_rmin_abs_cvec(rmulti *value, int n, cmulti **x)
{
  int i;
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_rget_prec(value));
  libis_rabs2_c(value,x[0]);  // value=abs(x[0])^2
  for(i=1; i<n; i++){
    libis_rabs2_c(a,x[i]);    // a=abs(x[i])^2
    if(libis_lt_rr(a,value)){    // a<value
      libis_rset_r(value,a); // value=a
    }
  }
  libis_rsqrt_r(value,value); // value=sqrt(value)
  a=libis_rmfree(a);
}

/**
 @if en
 @brief Minimum magnitude.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[out] I First extremum index (zero-based), or NULL to omit.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmin_abs_cvec_index(value, n, x, I);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs2_c(), libis_lt_rr(), libis_rset_r()
 @else
 @brief 絶対値の最小値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 最初の極値の添字（0 始まり）。不要なら NULL。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmin_abs_cvec_index(value, n, x, I);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rabs2_c(), libis_lt_rr(), libis_rset_r()
 @endif
 */
void libis_rmin_abs_cvec_index(rmulti *value, int n, cmulti **x, int *I)
{
  int i;
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_rget_prec(value));
  libis_rabs2_c(value,x[0]);   // value=abs(x[0])^2
  if(I!=NULL){ (*I)=0; }  // I=i
  for(i=1; i<n; i++){
    libis_rabs2_c(a,x[i]);     // a=abs(x[i])^2
    if(libis_lt_rr(a,value)){     // a<value
      libis_rset_r(value,a);  // value=a
      if(I!=NULL){ (*I)=i; } // I=i
    }
  }
  libis_rsqrt_r(value,value); // value=sqrt(value)
  a=libis_rmfree(a);
}


/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rarg_c(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rarg_c().
 @code{.c}
 libis_rvec_arg_cvec(n, y, x);
 @endcode
 @see libis_rarg_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_rarg_c(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rarg_c() に従う。
 @code{.c}
 libis_rvec_arg_cvec(n, y, x);
 @endcode
 @see libis_rarg_c()
 @endif
 */
void libis_rvec_arg_cvec(int n, rmulti **y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rarg_c(y[i],x[i]); }
}



/**
 @if en
 @brief Hermitian inner product with x conjugated, divided by the product of both norms.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 libis_cdcos_cvec_cvec(value, n, x, y);
 @endcode
 @see libis_rallocate_prec(), libis_cget_prec(), libis_cinnprod_cvec_cvec(), libis_rnorm2_cvec(), libis_cdiv_cr()
 @else
 @brief x の共役を取るエルミート内積を両ノルムの積で割る。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_cdcos_cvec_cvec(value, n, x, y);
 @endcode
 @see libis_rallocate_prec(), libis_cget_prec(), libis_cinnprod_cvec_cvec(), libis_rnorm2_cvec(), libis_cdiv_cr()
 @endif
 */
void libis_cdcos_cvec_cvec(cmulti *value, int n, cmulti **x, cmulti **y)
{
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_cget_prec(value));
  libis_cinnprod_cvec_cvec(value,n,x,y); // value=x'*y
  libis_rnorm2_cvec(a,n,x);         // a=sqrt(x'*x)
  libis_cdiv_cr(value,value,a);    // value=x'*y/sqrt(x'*x)
  libis_rnorm2_cvec(a,n,y);         // a=sqrt(y'*y)
  libis_cdiv_cr(value,value,a);    // value=x'*y/sqrt(x'*x)/sqrt(y'*y)
  a=libis_rmfree(a);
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
 libis_rdcos_abs_cvec_cvec(value, n, x, y);
 @endcode
 @see libis_callocate_prec(), libis_rget_prec(), libis_cdcos_cvec_cvec(), libis_rabs_c(), libis_cmfree()
 @else
 @brief 方向余弦の絶対値。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_rdcos_abs_cvec_cvec(value, n, x, y);
 @endcode
 @see libis_callocate_prec(), libis_rget_prec(), libis_cdcos_cvec_cvec(), libis_rabs_c(), libis_cmfree()
 @endif
 */
void libis_rdcos_abs_cvec_cvec(rmulti *value, int n, cmulti **x, cmulti **y)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_rget_prec(value));
  libis_cdcos_cvec_cvec(a,n,x,y);
  libis_rabs_c(value,a);
  a=libis_cmfree(a);
}

/**
 @if en
 @brief Angle from the absolute normalized inner product, in radians from 0 to π/2.
 @param[out] theta Result storage for theta.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 libis_rangle_cvec_cvec(theta, n, x, y);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rdcos_abs_cvec_cvec(), libis_gt_rd(), libis_rset_d()
 @else
 @brief 正規化内積の絶対値から求める角度。0 から π/2 ラジアン。
 @param[out] theta 結果 theta の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_rangle_cvec_cvec(theta, n, x, y);
 @endcode
 @see libis_rallocate_prec(), libis_rget_prec(), libis_rdcos_abs_cvec_cvec(), libis_gt_rd(), libis_rset_d()
 @endif
 */
void libis_rangle_cvec_cvec(rmulti *theta, int n, cmulti **x, cmulti **y)
{
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_rget_prec(theta));
  libis_rdcos_abs_cvec_cvec(a,n,x,y); // a=abs(x'*y)/sqrt(x'*x)/sqrt(y'*y)
  if(libis_gt_rd(a,1)){ libis_rset_d(a,1); }
  libis_racos_r(theta,a); // theta=acos(dcos)
  a=libis_rmfree(a);
}

/**
 @if en
 @brief Angle from the absolute normalized inner product, in degrees from 0 to 90.
 @param[out] theta Result storage for theta.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 libis_rdeg_angle_cvec_cvec(theta, n, x, y);
 @endcode
 @see libis_rangle_cvec_cvec(), libis_rmul_rd()
 @else
 @brief 正規化内積の絶対値から求める角度。0 から 90 度。
 @param[out] theta 結果 theta の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_rdeg_angle_cvec_cvec(theta, n, x, y);
 @endcode
 @see libis_rangle_cvec_cvec(), libis_rmul_rd()
 @endif
 */
void libis_rdeg_angle_cvec_cvec(rmulti *theta, int n, cmulti **x, cmulti **y)
{
  rmulti *pi=libis_rallocate_prec(libis_rget_prec(theta));
  libis_rangle_cvec_cvec(theta,n,x,y);
  mpfr_const_pi(pi,libis_get_round_mode());
  libis_rmul_rd(theta,theta,180);
  libis_rdiv_rr(theta,theta,pi);
  libis_rmfree(pi);
}

/** @} */


////////////////////////////////////////////////////////////////////////

/** @name cmulti型の値の比較に関する関数 */
/** @{ */

/**
 @if en
 @brief Compare entries in storage order.
 @param[in] n Length of x.
 @param[in] x Input x.
 @param[in] m Length of y.
 @param[in] y Input y.
 @return First nonzero comparison result. If the shared prefix matches, return −1, 0 or 1 as n is less than, equal to or greater than m.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_cmp(n, x, m, y);
 @endcode
 @see libis_cmp_cc()
 @else
 @brief 格納順に要素を比較。
 @param[in] n x の長さ。
 @param[in] x 入力 x。
 @param[in] m y の長さ。
 @param[in] y 入力 y。
 @return 最初の非零の比較結果。共通範囲が等しければ n が m より小さい、等しい、大きい順に −1、0、1。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_cmp(n, x, m, y);
 @endcode
 @see libis_cmp_cc()
 @endif
 */
int libis_cvec_cmp(int n, cmulti **x, int m, cmulti **y)
{
  int i,value;
  for(i=0; i<MIN2(n,m); i++){
    value=libis_cmp_cc(x[i],y[i]);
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
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_eq(n, x, y);
 @endcode
 @see libis_eq_cc()
 @else
 @brief 全要素対で `==` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_eq(n, x, y);
 @endcode
 @see libis_eq_cc()
 @endif
 */
int libis_cvec_eq(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_eq_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test every pair for `>`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_gt(n, x, y);
 @endcode
 @see libis_gt_cc()
 @else
 @brief 全要素対で `>` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_gt(n, x, y);
 @endcode
 @see libis_gt_cc()
 @endif
 */
int libis_cvec_gt(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_gt_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test every pair for `>=`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_ge(n, x, y);
 @endcode
 @see libis_ge_cc()
 @else
 @brief 全要素対で `>=` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_ge(n, x, y);
 @endcode
 @see libis_ge_cc()
 @endif
 */
int libis_cvec_ge(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_ge_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test every pair for `<`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_lt(n, x, y);
 @endcode
 @see libis_lt_cc()
 @else
 @brief 全要素対で `<` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_lt(n, x, y);
 @endcode
 @see libis_lt_cc()
 @endif
 */
int libis_cvec_lt(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_lt_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test every pair for `<=`.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_le(n, x, y);
 @endcode
 @see libis_le_cc()
 @else
 @brief 全要素対で `<=` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_le(n, x, y);
 @endcode
 @see libis_le_cc()
 @endif
 */
int libis_cvec_le(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_le_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test both components for `==` at every index.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_eqc(n, x, y);
 @endcode
 @see libis_ceq_cc()
 @else
 @brief 実部と虚部の両方が各添字で `==` を満たすか判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_eqc(n, x, y);
 @endcode
 @see libis_ceq_cc()
 @endif
 */
int libis_cvec_eqc(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_ceq_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test both components for `>` at every index.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_gtc(n, x, y);
 @endcode
 @see libis_cgt_cc()
 @else
 @brief 実部と虚部の両方が各添字で `>` を満たすか判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_gtc(n, x, y);
 @endcode
 @see libis_cgt_cc()
 @endif
 */
int libis_cvec_gtc(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_cgt_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test both components for `>=` at every index.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_gec(n, x, y);
 @endcode
 @see libis_cge_cc()
 @else
 @brief 実部と虚部の両方が各添字で `>=` を満たすか判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_gec(n, x, y);
 @endcode
 @see libis_cge_cc()
 @endif
 */
int libis_cvec_gec(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_cge_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test both components for `<` at every index.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_ltc(n, x, y);
 @endcode
 @see libis_clt_cc()
 @else
 @brief 実部と虚部の両方が各添字で `<` を満たすか判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_ltc(n, x, y);
 @endcode
 @see libis_clt_cc()
 @endif
 */
int libis_cvec_ltc(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_clt_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test both components for `<=` at every index.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_cvec_lec(n, x, y);
 @endcode
 @see libis_cle_cc()
 @else
 @brief 実部と虚部の両方が各添字で `<=` を満たすか判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_cvec_lec(n, x, y);
 @endcode
 @see libis_cle_cc()
 @endif
 */
int libis_cvec_lec(int n, cmulti **x, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_cle_cc(x[i],y[i])){ return 0; } }
  return 1;
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name cmulti型のベクトルの要素の問合せに関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_cis_nan(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cis_nan().
 @code{.c}
 libis_isnan_cvec(n, y, x);
 @endcode
 @see libis_cis_nan()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_cis_nan(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cis_nan() に従う。
 @code{.c}
 libis_isnan_cvec(n, y, x);
 @endcode
 @see libis_cis_nan()
 @endif
 */
void libis_isnan_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_cis_nan(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_cis_inf(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cis_inf().
 @code{.c}
 libis_isinf_cvec(n, y, x);
 @endcode
 @see libis_cis_inf()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_cis_inf(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cis_inf() に従う。
 @code{.c}
 libis_isinf_cvec(n, y, x);
 @endcode
 @see libis_cis_inf()
 @endif
 */
void libis_isinf_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_cis_inf(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_cis_number(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cis_number().
 @code{.c}
 libis_isfinite_cvec(n, y, x);
 @endcode
 @see libis_cis_number()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_cis_number(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cis_number() に従う。
 @code{.c}
 libis_isfinite_cvec(n, y, x);
 @endcode
 @see libis_cis_number()
 @endif
 */
void libis_isfinite_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_cis_number(x[i]); }
  return;
}

/**
 @if en
 @brief Compute a number mask for individual entries.
 @param[in] n Dimension n.
 @param[out] y Mask of finite entries (1 for finite, 0 otherwise).
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_isnumber_cvec(n, y, x);
 @endcode
 @see libis_isfinite_cvec()
 @else
 @brief 要素ごとの数値判定を格納。
 @param[in] n 寸法 n。
 @param[out] y 有限値のマスク（有限なら 1、それ以外は 0）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_isnumber_cvec(n, y, x);
 @endcode
 @see libis_isfinite_cvec()
 @endif
 */
void libis_isnumber_cvec(int n, int *y, cmulti **x)
{
  libis_isfinite_cvec(n, y, x);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_cis_zero(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cis_zero().
 @code{.c}
 libis_iszero_cvec(n, y, x);
 @endcode
 @see libis_cis_zero()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_cis_zero(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cis_zero() に従う。
 @code{.c}
 libis_iszero_cvec(n, y, x);
 @endcode
 @see libis_cis_zero()
 @endif
 */
void libis_iszero_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_cis_zero(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_cis_real(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cis_real().
 @code{.c}
 libis_isreal_cvec(n, y, x);
 @endcode
 @see libis_cis_real()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_cis_real(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cis_real() に従う。
 @code{.c}
 libis_isreal_cvec(n, y, x);
 @endcode
 @see libis_cis_real()
 @endif
 */
void libis_isreal_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_cis_real(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_cis_pure_imaginary(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cis_pure_imaginary().
 @code{.c}
 libis_ispureimaginary_cvec(n, y, x);
 @endcode
 @see libis_cis_pure_imaginary()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_cis_pure_imaginary(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cis_pure_imaginary() に従う。
 @code{.c}
 libis_ispureimaginary_cvec(n, y, x);
 @endcode
 @see libis_cis_pure_imaginary()
 @endif
 */
void libis_ispureimaginary_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_cis_pure_imaginary(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_cis_imaginary(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_cis_imaginary().
 @code{.c}
 libis_isimaginary_cvec(n, y, x);
 @endcode
 @see libis_cis_imaginary()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_cis_imaginary(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_cis_imaginary() に従う。
 @code{.c}
 libis_isimaginary_cvec(n, y, x);
 @endcode
 @see libis_cis_imaginary()
 @endif
 */
void libis_isimaginary_cvec(int n, int *y, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_cis_imaginary(x[i]); }
  return;
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name 比較関数 */
/** @{ */

/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_cc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_eq_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_cc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_eq_cc()
 @endif
 */
void libis_eq_cvec_cvec(int n, int *z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_cc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_cr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_eq_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_cr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_eq_cr()
 @endif
 */
void libis_eq_cvec_rvec(int n, int *z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_cr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_rc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_eq_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_rc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_eq_rc()
 @endif
 */
void libis_eq_rvec_cvec(int n, int *z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_rc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_cz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_eq_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_cz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_cz() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_eq_cz()
 @endif
 */
void libis_eq_cvec_zvec(int n, int *z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_cz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_zc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_eq_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_zc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_zc() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_eq_zc()
 @endif
 */
void libis_eq_zvec_cvec(int n, int *z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_zc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_cd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_eq_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_cd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_cd() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_eq_cd()
 @endif
 */
void libis_eq_cvec_dvec(int n, int *z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_cd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_dc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_eq_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_dc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_dc() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_eq_dc()
 @endif
 */
void libis_eq_dvec_cvec(int n, int *z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_dc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_cc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_ne_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_cc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_ne_cc()
 @endif
 */
void libis_ne_cvec_cvec(int n, int *z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_cc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_cr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_ne_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_cr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_ne_cr()
 @endif
 */
void libis_ne_cvec_rvec(int n, int *z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_cr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_rc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_ne_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_rc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_ne_rc()
 @endif
 */
void libis_ne_rvec_cvec(int n, int *z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_rc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_cz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_ne_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_cz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_cz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_ne_cz()
 @endif
 */
void libis_ne_cvec_zvec(int n, int *z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_cz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_zc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_ne_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_zc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_zc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_ne_zc()
 @endif
 */
void libis_ne_zvec_cvec(int n, int *z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_zc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_cd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_ne_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_cd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_cd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_ne_cd()
 @endif
 */
void libis_ne_cvec_dvec(int n, int *z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_cd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_dc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_ne_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_dc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_dc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_ne_dc()
 @endif
 */
void libis_ne_dvec_cvec(int n, int *z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_dc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_cc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_gt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_cc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_gt_cc()
 @endif
 */
void libis_gt_cvec_cvec(int n, int *z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_cc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_cr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_gt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_cr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_gt_cr()
 @endif
 */
void libis_gt_cvec_rvec(int n, int *z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_cr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_rc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_gt_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_rc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_gt_rc()
 @endif
 */
void libis_gt_rvec_cvec(int n, int *z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_rc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_cz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_gt_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_cz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_cz() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_gt_cz()
 @endif
 */
void libis_gt_cvec_zvec(int n, int *z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_cz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_zc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_gt_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_zc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_zc() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_gt_zc()
 @endif
 */
void libis_gt_zvec_cvec(int n, int *z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_zc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_cd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_gt_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_cd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_cd() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_gt_cd()
 @endif
 */
void libis_gt_cvec_dvec(int n, int *z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_cd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_dc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_gt_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_dc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_dc() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_gt_dc()
 @endif
 */
void libis_gt_dvec_cvec(int n, int *z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_dc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_cc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_ge_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_cc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_ge_cc()
 @endif
 */
void libis_ge_cvec_cvec(int n, int *z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_cc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_cr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_ge_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_cr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_ge_cr()
 @endif
 */
void libis_ge_cvec_rvec(int n, int *z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_cr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_rc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_ge_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_rc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_ge_rc()
 @endif
 */
void libis_ge_rvec_cvec(int n, int *z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_rc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_cz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_ge_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_cz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_cz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_ge_cz()
 @endif
 */
void libis_ge_cvec_zvec(int n, int *z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_cz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_zc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_ge_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_zc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_zc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_ge_zc()
 @endif
 */
void libis_ge_zvec_cvec(int n, int *z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_zc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_cd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_ge_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_cd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_cd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_ge_cd()
 @endif
 */
void libis_ge_cvec_dvec(int n, int *z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_cd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_dc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_ge_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_dc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_dc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_ge_dc()
 @endif
 */
void libis_ge_dvec_cvec(int n, int *z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_dc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_cc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_lt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_cc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_lt_cc()
 @endif
 */
void libis_lt_cvec_cvec(int n, int *z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_cc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_cr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_lt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_cr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_lt_cr()
 @endif
 */
void libis_lt_cvec_rvec(int n, int *z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_cr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_rc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_lt_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_rc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_lt_rc()
 @endif
 */
void libis_lt_rvec_cvec(int n, int *z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_rc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_cz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_lt_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_cz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_cz() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_lt_cz()
 @endif
 */
void libis_lt_cvec_zvec(int n, int *z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_cz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_zc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_lt_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_zc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_zc() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_lt_zc()
 @endif
 */
void libis_lt_zvec_cvec(int n, int *z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_zc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_cd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_lt_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_cd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_cd() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_lt_cd()
 @endif
 */
void libis_lt_cvec_dvec(int n, int *z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_cd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_dc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_lt_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_dc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_dc() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_lt_dc()
 @endif
 */
void libis_lt_dvec_cvec(int n, int *z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_dc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_cc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_le_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_cc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_cvec_cvec(n, z, x, y);
 @endcode
 @see libis_le_cc()
 @endif
 */
void libis_le_cvec_cvec(int n, int *z, cmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_cc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_cr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_le_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_cr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_cvec_rvec(n, z, x, y);
 @endcode
 @see libis_le_cr()
 @endif
 */
void libis_le_cvec_rvec(int n, int *z, cmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_cr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_rc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_le_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_rc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_rvec_cvec(n, z, x, y);
 @endcode
 @see libis_le_rc()
 @endif
 */
void libis_le_rvec_cvec(int n, int *z, rmulti  **x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_rc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_cz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_le_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_cz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_cz() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_cvec_zvec(n, z, x, y);
 @endcode
 @see libis_le_cz()
 @endif
 */
void libis_le_cvec_zvec(int n, int *z, cmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_cz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_zc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_le_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_zc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_zc() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_zvec_cvec(n, z, x, y);
 @endcode
 @see libis_le_zc()
 @endif
 */
void libis_le_zvec_cvec(int n, int *z, dcomplex *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_zc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_cd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_le_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_cd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_cd() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_cvec_dvec(n, z, x, y);
 @endcode
 @see libis_le_cd()
 @endif
 */
void libis_le_cvec_dvec(int n, int *z, cmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_cd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_dc(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_le_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_dc(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_dc() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_dvec_cvec(n, z, x, y);
 @endcode
 @see libis_le_dc()
 @endif
 */
void libis_le_dvec_cvec(int n, int *z, double   *x, cmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_dc(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_cc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_eq_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_cc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_eq_cc()
 @endif
 */
void libis_eq_cvec_cscalar(int n, int *z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_cc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_cr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_eq_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_cr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_eq_cr()
 @endif
 */
void libis_eq_cvec_rscalar(int n, int *z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_cr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_rc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_eq_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_rc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_eq_rc()
 @endif
 */
void libis_eq_rvec_cscalar(int n, int *z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_rc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_cz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_eq_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_cz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_cz() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_eq_cz()
 @endif
 */
void libis_eq_cvec_zscalar(int n, int *z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_cz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_zc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_eq_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_zc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_zc() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_eq_zc()
 @endif
 */
void libis_eq_zvec_cscalar(int n, int *z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_zc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_cd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_eq_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_cd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_cd() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_eq_cd()
 @endif
 */
void libis_eq_cvec_dscalar(int n, int *z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_cd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_dc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_eq_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_dc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_dc() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_eq_dc()
 @endif
 */
void libis_eq_dvec_cscalar(int n, int *z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_dc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_cc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ne_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_cc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ne_cc()
 @endif
 */
void libis_ne_cvec_cscalar(int n, int *z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_cc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_cr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ne_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_cr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ne_cr()
 @endif
 */
void libis_ne_cvec_rscalar(int n, int *z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_cr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_rc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ne_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_rc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ne_rc()
 @endif
 */
void libis_ne_rvec_cscalar(int n, int *z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_rc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_cz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ne_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_cz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_cz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ne_cz()
 @endif
 */
void libis_ne_cvec_zscalar(int n, int *z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_cz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_zc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ne_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_zc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_zc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ne_zc()
 @endif
 */
void libis_ne_zvec_cscalar(int n, int *z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_zc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_cd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ne_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_cd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_cd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ne_cd()
 @endif
 */
void libis_ne_cvec_dscalar(int n, int *z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_cd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_dc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ne_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_dc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_dc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ne_dc()
 @endif
 */
void libis_ne_dvec_cscalar(int n, int *z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_dc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_cc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_gt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_cc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_gt_cc()
 @endif
 */
void libis_gt_cvec_cscalar(int n, int *z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_cc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_cr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_gt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_cr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_gt_cr()
 @endif
 */
void libis_gt_cvec_rscalar(int n, int *z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_cr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_rc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_gt_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_rc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_gt_rc()
 @endif
 */
void libis_gt_rvec_cscalar(int n, int *z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_rc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_cz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_gt_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_cz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_cz() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_gt_cz()
 @endif
 */
void libis_gt_cvec_zscalar(int n, int *z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_cz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_zc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_gt_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_zc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_zc() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_gt_zc()
 @endif
 */
void libis_gt_zvec_cscalar(int n, int *z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_zc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_cd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_gt_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_cd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_cd() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_gt_cd()
 @endif
 */
void libis_gt_cvec_dscalar(int n, int *z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_cd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_dc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_gt_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_dc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_dc() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_gt_dc()
 @endif
 */
void libis_gt_dvec_cscalar(int n, int *z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_dc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_cc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ge_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_cc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ge_cc()
 @endif
 */
void libis_ge_cvec_cscalar(int n, int *z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_cc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_cr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ge_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_cr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ge_cr()
 @endif
 */
void libis_ge_cvec_rscalar(int n, int *z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_cr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_rc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ge_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_rc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ge_rc()
 @endif
 */
void libis_ge_rvec_cscalar(int n, int *z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_rc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_cz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ge_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_cz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_cz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ge_cz()
 @endif
 */
void libis_ge_cvec_zscalar(int n, int *z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_cz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_zc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ge_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_zc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_zc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ge_zc()
 @endif
 */
void libis_ge_zvec_cscalar(int n, int *z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_zc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_cd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ge_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_cd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_cd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ge_cd()
 @endif
 */
void libis_ge_cvec_dscalar(int n, int *z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_cd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_dc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ge_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_dc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_dc() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_ge_dc()
 @endif
 */
void libis_ge_dvec_cscalar(int n, int *z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_dc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_cc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_lt_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_cc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_lt_cc()
 @endif
 */
void libis_lt_cvec_cscalar(int n, int *z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_cc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_cr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_lt_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_cr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_lt_cr()
 @endif
 */
void libis_lt_cvec_rscalar(int n, int *z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_cr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_rc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_lt_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_rc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_lt_rc()
 @endif
 */
void libis_lt_rvec_cscalar(int n, int *z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_rc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_cz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_lt_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_cz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_cz() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_lt_cz()
 @endif
 */
void libis_lt_cvec_zscalar(int n, int *z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_cz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_zc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_lt_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_zc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_zc() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_lt_zc()
 @endif
 */
void libis_lt_zvec_cscalar(int n, int *z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_zc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_cd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_lt_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_cd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_cd() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_lt_cd()
 @endif
 */
void libis_lt_cvec_dscalar(int n, int *z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_cd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_dc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_lt_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_dc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_dc() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_lt_dc()
 @endif
 */
void libis_lt_dvec_cscalar(int n, int *z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_dc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_cc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_cc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_le_cc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_cc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_cc() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_cvec_cscalar(n, z, x, y);
 @endcode
 @see libis_le_cc()
 @endif
 */
void libis_le_cvec_cscalar(int n, int *z, cmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_cc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_cr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_cr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_le_cr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_cr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_cr() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_cvec_rscalar(n, z, x, y);
 @endcode
 @see libis_le_cr()
 @endif
 */
void libis_le_cvec_rscalar(int n, int *z, cmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_cr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_rc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_rc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_le_rc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_rc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_rc() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_rvec_cscalar(n, z, x, y);
 @endcode
 @see libis_le_rc()
 @endif
 */
void libis_le_rvec_cscalar(int n, int *z, rmulti  **x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_rc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_cz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_cz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_le_cz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_cz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_cz() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_cvec_zscalar(n, z, x, y);
 @endcode
 @see libis_le_cz()
 @endif
 */
void libis_le_cvec_zscalar(int n, int *z, cmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_cz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_zc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_zc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_le_zc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_zc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_zc() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_zvec_cscalar(n, z, x, y);
 @endcode
 @see libis_le_zc()
 @endif
 */
void libis_le_zvec_cscalar(int n, int *z, dcomplex *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_zc(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_cd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_cd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_le_cd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_cd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_cd() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_cvec_dscalar(n, z, x, y);
 @endcode
 @see libis_le_cd()
 @endif
 */
void libis_le_cvec_dscalar(int n, int *z, cmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_cd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_dc(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_dc() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_le_dc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_dc(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_dc() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_dvec_cscalar(n, z, x, y);
 @endcode
 @see libis_le_dc()
 @endif
 */
void libis_le_dvec_cscalar(int n, int *z, double   *x, cmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_dc(x[i],y); }}



/** @} */

////////////////////////////////////////////////////////////////////////




////////////////////////////////////////////////////////////////////////

/** @name */
/** @{ */
/** @} */

////////////////////////////////////////////////////////////////////////


//EOF
