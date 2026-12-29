/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<ctype.h>
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_svec.h"
#include"is_rmulti.h"
#include"is_ivec.h"
#include"is_rvec.h"
#include"is_zvec.h"
#include"is_dvec.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_irvec.h"
#include"is_icvec.h"
#include"is_func.h"


#include "libis_storage.h"

/**
 @file  rvec.c
 @brief 多倍長精度実数型rmultiのベクトルに関する関数の定義
 @details rmulti型の関数に関する定義は @ref rmulti.c を参照のこと.
          rmulti型の行列の関数に関する定義は @ref rmat.c を参照のこと.
 */


/////////////////////////////////////////////////////

#define FR(F) libis_func_retain(F)
#define RAp(X,Y)   ((X)=libis_rallocate_prec(libis_rget_prec(Y)))
#define RAP(X,Y,N) ((X)=libis_rallocate_prec(libis_rvec_get_prec_max(N,Y)))
#define RF(X)      ((X)=libis_rmfree(X))
#define RVAp(X,Y,N){ X=libis_rvec_allocate_prec(N,libis_rvec_get_prec_max(N,Y)); }
#define RVF(X,N)   { X=libis_rvec_free(N,X); }

#define FILE_NAME_LENGTH_MAX 100000

/////////////////////////////////////////////////////

/** @name rmulti型のベクトルの初期化に関する関数 */
/** @{ */

/**
 @if en
 @brief Allocate n real pointers and their NaN values at default precision.
 @param[in] n Number of elements.
 @return Owned storage for positive dimensions. Release with libis_rvec_free() using the same dimensions.
 A zero-size allocation may return NULL. Use nonnegative sizes with a product fitting int. Allocation failure invokes LIBIS_FAIL. No rounding.
 @see MPFR mpfr_init2 and samples/c/solve.c.
 @code{.c}
 rmulti ** result = libis_rvec_allocate(n);
 @endcode
 @else
 @brief  既定精度の NaN で初期化した n 個の実数とポインタ配列を確保する。
 @param[in] n 要素数。
 @return 既定精度の NaN を n 個持つ領域。同じ寸法で libis_rvec_free() を呼ぶ。
 寸法は非負で要素数は int に収まること。要素数が 0 の場合は NULL を返すことがある。確保失敗は LIBIS_FAIL。丸めなし。MPFR の mpfr_init2 と samples/c/solve.c 参照。
 @code{.c}
 rmulti ** result = libis_rvec_allocate(n);
 @endcode
 @endif
 */
rmulti **libis_rvec_allocate(int n)
{
  rmulti **x=libis_try_reals(n,mpfr_get_default_prec(),NULL);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate element storage.
 @param[in] n Number of elements.
 @param[in] prec Valid significand precision in bits.
 @return Owned storage. An empty allocation may return NULL. Release with libis_rvec_free() using the same dimensions.
 @details Initialize all components to NaN. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @details The precision of each allocated entry is prec bits.
 @code{.c}
 rmulti ** result = libis_rvec_allocate_prec(n, prec);
 @endcode
 @see rvec.c
 @else
 @brief 要素領域を確保。
 @param[in] n 要素数。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_rvec_free() を呼んで解放する。
 @details 全成分を NaN で初期化する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @details 各要素の確保時の精度は prec ビット。
 @code{.c}
 rmulti ** result = libis_rvec_allocate_prec(n, prec);
 @endcode
 @see rvec.c
 @endif
 */
rmulti **libis_rvec_allocate_prec(int n, int prec)
{
  rmulti **x=libis_try_reals(n,prec,NULL);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Number of elements.
 @param[in] y Input y.
 @return Owned storage. An empty allocation may return NULL. Release with libis_rvec_free() using the same dimensions.
 @details Copy values and their individual precisions into independent storage. Use nonnegative dimensions with products fitting int. Allocation failure for nonempty storage invokes LIBIS_FAIL.
 @code{.c}
 rmulti ** result = libis_rvec_allocate_clone_rvec(n, y);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief 独立した複製を確保。
 @param[in] n 要素数。
 @param[in] y 入力 y。
 @return 呼出側が所有する領域。要素数が 0 なら NULL の場合がある。同じ寸法で libis_rvec_free() を呼んで解放する。
 @details 値と各成分の精度を独立した領域に複製する。 寸法は非負で積が int に収まること。要素数が正で確保に失敗すると LIBIS_FAIL を呼ぶ。
 @code{.c}
 rmulti ** result = libis_rvec_allocate_clone_rvec(n, y);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
rmulti **libis_rvec_allocate_clone_rvec(int n, rmulti **y)
{
  if(n && !y) LIBIS_FAIL();
  rmulti **x=libis_try_reals(n,mpfr_get_default_prec(),y);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Release all n entries and the pointer array.
 @param[in] n Number of elements.
 @param[in] x Original allocation or NULL. Use the original dimensions.
 @return NULL. All aliases become invalid. No rounding.
 @see libis_rmfree(), MPFR mpfr_clear and samples/c/solve.c.
 @code{.c}
 rmulti ** result = libis_rvec_free(n, x);
 @endcode
 @else
 @brief   n 個の要素とポインタ配列を解放する。
 @param[in] n 要素数。
 @param[in] x 確保時の領域または NULL。寸法は確保時と同じ値を使う。
 @return NULL。全ての別名も無効になる。丸めなし。MPFR の mpfr_clear と samples/c/solve.c 参照。
 @code{.c}
 rmulti ** result = libis_rvec_free(n, x);
 @endcode
 @endif
 */
rmulti **libis_rvec_free(int n, rmulti **x)
{
  int i;
  if(x==NULL){ return NULL; }
  for(i=0; i<n; i++){ x[i]=libis_rmfree(x[i]); }
  free(x);
  x=NULL;
  return x;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rround(x[i],prec)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] x Initial value and updated result.
 @param[in] prec New precision in bits.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rround().
 @code{.c}
 libis_rvec_round_rvec(n, x, prec);
 @endcode
 @see libis_rround()
 @else
 @brief `0 <= i < n` の各添字で `libis_rround(x[i],prec)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] x 初期値と更新結果。
 @param[in] prec 変更後の精度（ビット）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rround() に従う。
 @code{.c}
 libis_rvec_round_rvec(n, x, prec);
 @endcode
 @see libis_rround()
 @endif
 */
void libis_rvec_round_rvec(int n, rmulti **x, int prec)
{
  int i;
  for(i=0; i<n; i++){ libis_rround(x[i],prec); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rclone_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rclone_r().
 @code{.c}
 libis_rvec_clone_rvec(n, y, x);
 @endcode
 @see libis_rclone_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rclone_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rclone_r() に従う。
 @code{.c}
 libis_rvec_clone_rvec(n, y, x);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_rvec_clone_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rclone_r(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rclone_r(y[i],x[I[i]])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] I Valid zero-based indices.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rclone_r().
 @code{.c}
 libis_rvec_clone_rvec_index(n, y, x, I);
 @endcode
 @see libis_rclone_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rclone_r(y[i],x[I[i]])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] I 範囲内の添字列（0 始まり）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rclone_r() に従う。
 @code{.c}
 libis_rvec_clone_rvec_index(n, y, x, I);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_rvec_clone_rvec_index(int n, rmulti **y, rmulti **x, int *I)
{
  int i;
  for(i=0; i<n; i++){ libis_rclone_r(y[i],x[I[i]]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rclone_r(y[I[i]],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] I Valid zero-based indices.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rclone_r().
 @code{.c}
 libis_rvec_index_clone_rvec(n, y, I, x);
 @endcode
 @see libis_rclone_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rclone_r(y[I[i]],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rclone_r() に従う。
 @code{.c}
 libis_rvec_index_clone_rvec(n, y, I, x);
 @endcode
 @see libis_rclone_r()
 @endif
 */
void libis_rvec_index_clone_rvec(int n, rmulti **y, int *I, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rclone_r(y[I[i]],x[i]); }
}

/**
 @if en
 @brief Exchange. For `0 <= i < n`, evaluate `libis_rswap(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] x Initial value and updated result.
 @param[in,out] y Initial value and updated result.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rswap().
 @code{.c}
 libis_rvec_swap(n, x, y);
 @endcode
 @see libis_rswap()
 @else
 @brief 交換。`0 <= i < n` の各添字で `libis_rswap(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] x 初期値と更新結果。
 @param[in,out] y 初期値と更新結果。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rswap() に従う。
 @code{.c}
 libis_rvec_swap(n, x, y);
 @endcode
 @see libis_rswap()
 @endif
 */
void libis_rvec_swap(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rswap(x[i],y[i]); }
}

/** @} */

/////////////////////////////////////////////////////

/** @name rmulti型のベクトルのメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=libis_rget_prec(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rget_prec().
 @code{.c}
 libis_rvec_get_prec(n, p, x);
 @endcode
 @see libis_rget_prec()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=libis_rget_prec(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rget_prec() に従う。
 @code{.c}
 libis_rvec_get_prec(n, p, x);
 @endcode
 @see libis_rget_prec()
 @endif
 */
void libis_rvec_get_prec(int n, int *p, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ p[i]=libis_rget_prec(x[i]); }
}

/**
 @if en
 @brief Largest significand precision in bits.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Largest significand precision in bits (int). Return 0 for an empty vector.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_get_prec_max(n, x);
 @endcode
 @see libis_rget_prec()
 @else
 @brief 仮数精度の最大値（ビット）。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 仮数精度の最大値（ビット）（int）。 空ベクトルでは 0 を返す。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_get_prec_max(n, x);
 @endcode
 @see libis_rget_prec()
 @endif
 */
int libis_rvec_get_prec_max(int n, rmulti **x)
{
  if(n<=0) return 0;
  int value,p,i=0;
  value=libis_rget_prec(x[i]);
  for(i=1; i<n; i++){
    p=libis_rget_prec(x[i]);
    if(p>=value){ value=p; }
  }
  return value;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=libis_rget_exp(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rget_exp().
 @code{.c}
 libis_rvec_get_exp(n, p, x);
 @endcode
 @see libis_rget_exp()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=libis_rget_exp(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rget_exp() に従う。
 @code{.c}
 libis_rvec_get_exp(n, p, x);
 @endcode
 @see libis_rget_exp()
 @endif
 */
void libis_rvec_get_exp(int n, int *p, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ p[i]=libis_rget_exp(x[i]); }
}

/**
 @if en
 @brief Largest element exponent.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Largest element exponent (int). Return 0 for an empty vector.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_get_exp_max(n, x);
 @endcode
 @see libis_rget_exp()
 @else
 @brief 要素の指数の最大値。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 要素の指数の最大値（int）。 空ベクトルでは 0 を返す。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_get_exp_max(n, x);
 @endcode
 @see libis_rget_exp()
 @endif
 */
int libis_rvec_get_exp_max(int n, rmulti **x)
{
  if(n<=0) return 0;
  int value,p,i=0;
  value=libis_rget_exp(x[i]);
  for(i=1; i<n; i++){
    p=libis_rget_exp(x[i]);
    if(p>=value){ value=p; }
  }
  return value;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=libis_rget_sgn(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rget_sgn().
 @code{.c}
 libis_rvec_get_sgn(n, p, x);
 @endcode
 @see libis_rget_sgn()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=libis_rget_sgn(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rget_sgn() に従う。
 @code{.c}
 libis_rvec_get_sgn(n, p, x);
 @endcode
 @see libis_rget_sgn()
 @endif
 */
void libis_rvec_get_sgn(int n, int *p, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ p[i]=libis_rget_sgn(x[i]); }
}

/**
 @if en
 @brief Test all entries using the scalar number predicate.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Test all entries using the scalar number predicate (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_is_number(n, x);
 @endcode
 @see libis_ris_number()
 @else
 @brief 全要素の数値判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 全要素の数値判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_is_number(n, x);
 @endcode
 @see libis_ris_number()
 @endif
 */
int libis_rvec_is_number(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_ris_number(x[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test finiteness of all entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Test finiteness of all entries (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_is_finite(n, x);
 @endcode
 @see rvec.c
 @else
 @brief 全要素が有限かを判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 全要素が有限かを判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_is_finite(n, x);
 @endcode
 @see rvec.c
 @endif
 */
int libis_rvec_is_finite(int n, rmulti **x)
{
    return libis_rvec_is_number(n,x);
}

/**
 @if en
 @brief Detect a nonfinite entry.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Detect a nonfinite entry (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_has_nonfinite(n, x);
 @endcode
 @see libis_ris_number()
 @else
 @brief 非有限値を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 非有限値を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_has_nonfinite(n, x);
 @endcode
 @see libis_ris_number()
 @endif
 */
int libis_rvec_has_nonfinite(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_ris_number(x[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Detect NaN.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Detect NaN (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_has_nan(n, x);
 @endcode
 @see libis_ris_nan()
 @else
 @brief NaN を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return NaN を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_has_nan(n, x);
 @endcode
 @see libis_ris_nan()
 @endif
 */
int libis_rvec_has_nan(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(libis_ris_nan(x[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Detect infinity.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Detect infinity (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_has_inf(n, x);
 @endcode
 @see libis_ris_inf()
 @else
 @brief 無限大を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 無限大を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_has_inf(n, x);
 @endcode
 @see libis_ris_inf()
 @endif
 */
int libis_rvec_has_inf(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(libis_ris_inf(x[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Detect a negative entry.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Detect a negative entry (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_has_negative(n, x);
 @endcode
 @see libis_ris_negative()
 @else
 @brief 負の要素を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 負の要素を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_has_negative(n, x);
 @endcode
 @see libis_ris_negative()
 @endif
 */
int libis_rvec_has_negative(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(libis_ris_negative(x[i])){ return 1; } }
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
 int result = libis_rvec_has_nan_finite(n, x, y);
 @endcode
 @see libis_ris_nan(), libis_ris_finite()
 @else
 @brief x が NaN で y が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return x が NaN で y が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_has_nan_finite(n, x, y);
 @endcode
 @see libis_ris_nan(), libis_ris_finite()
 @endif
 */
int libis_rvec_has_nan_finite(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(libis_ris_nan(x[i]) && libis_ris_finite(y[i])){ return 1; } }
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
 int result = libis_rvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see libis_ris_nan(), libis_ris_finite()
 @else
 @brief x が NaN で y と z が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @param[in] z 入力 z。
 @return x が NaN で y と z が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see libis_ris_nan(), libis_ris_finite()
 @endif
 */
int libis_rvec_has_nan_finite_finite(int n, rmulti **x, rmulti **y, rmulti **z)
{
  int i;
  for(i=0; i<n; i++){ if(libis_ris_nan(x[i]) && libis_ris_finite(y[i]) && libis_ris_finite(z[i])){ return 1; } }
  return 0;
}


/** @} */

////////////////////////////////////////////////////////////////////////


/** @name rmulti型のベクトルの入出力に関する関数 */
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
 libis_rvec_print(n, x, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_rvec_get_svec(), libis_svec_print(), libis_svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。省略時は NULL。
 @param[in] format f、e、g のいずれか。その他は g。
 @param[in] digits 負の場合は 6。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_print(n, x, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_rvec_get_svec(), libis_svec_print(), libis_svec_free()
 @endif
 */
void libis_rvec_print(int n, rmulti **x, char *name, char format, int digits)
{
  char **s=NULL;
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=libis_svec_allocate(n);
  libis_rvec_get_svec(n,s,x,format,digits);
  libis_svec_print(n,s,name);
  s=libis_svec_free(n,s);
}

/**
 @if en
 @brief Print the significand in decimal followed by b and a base-two exponent (0 for zero and nonfinite values).
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] name Optional display label (NULL to omit).
 @param[in] digits Digit count. Outside 0 through INT_MAX−4, use 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rvec_print_bin(n, x, name, digits);
 @endcode
 @see libis_rallocate(), mpfr_div_2si(), mpfr_get_exp(), mpfr_printf(), libis_rmfree()
 @else
 @brief 十進表記の仮数に b と二進指数を付けて表示。ゼロと非有限値の表示指数は 0。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。省略時は NULL。
 @param[in] digits 桁数。0 から INT_MAX−4 の範囲外なら 6。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_print_bin(n, x, name, digits);
 @endcode
 @see libis_rallocate(), mpfr_div_2si(), mpfr_get_exp(), mpfr_printf(), libis_rmfree()
 @endif
 */
void libis_rvec_print_bin(int n, rmulti **x, const char *name, int digits)
{
  int i;
  char format[128];
  rmulti *a;
  if(!x){ printf("%s=NULL\n",name ? name : ""); return; }
  if(digits<0 || digits>INT_MAX-4) digits=6;
  LIBIS_FORMAT(format,"%%%d.%dRfb%%ld\n",digits+4,digits);
  if(name) printf("%s\n",name);
  a=libis_rallocate();
  for(i=0;i<n;i++){
    long e=mpfr_regular_p(x[i]) ? (long)mpfr_get_exp(x[i])-1 : 0;
    mpfr_set_prec(a,mpfr_get_prec(x[i]));
    mpfr_div_2si(a,x[i],e,libis_get_round_mode());
    mpfr_printf(format,a,e);
  }
  libis_rmfree(a);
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
 libis_rvec_print_prec(n, x, name, f, digits);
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
 libis_rvec_print_prec(n, x, name, f, digits);
 @endcode
 @see mpfr_printf(), libis_rget_prec()
 @endif
 */
void libis_rvec_print_prec(int n, rmulti **x, const char *name, const char *f, int digits)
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
  LIBIS_FORMAT(format,"%%%d.%dR%s [%%d]\n",digits+k,digits,f);
  if(x==NULL){
    printf("%s=NULL\n",name ? name : "");
    return;
  }
  if(name) printf("%s\n",name);
  for(i=0; i<n; i++){
    mpfr_printf(format,x[i],libis_rget_prec(x[i]));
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
 libis_rvec_print_exp(n, x, name);
 @endcode
 @see libis_ris_zero(), mpfr_printf(), libis_rget_exp()
 @else
 @brief 各成分の二進指数を表示。ゼロは −Inf と表示。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。省略時は NULL。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_print_exp(n, x, name);
 @endcode
 @see libis_ris_zero(), mpfr_printf(), libis_rget_exp()
 @endif
 */
void libis_rvec_print_exp(int n, rmulti **x, const char *name)
{
  int i;
  if(x==NULL){
    if(name){ printf("%s=NULL\n",name); } else { puts("NULL"); }
    return;
  }
  if(name){ printf("%s\n",name); }
  for(i=0; i<n; i++){
    if(libis_ris_zero(x[i])){
      mpfr_printf("-Inf\n");
    }else{
      mpfr_printf("%4d\n",libis_rget_exp(x[i]));
    }
  }
}

/**
 @if en
 @brief Write i + offset and x[i] on each line.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] digits Digit count.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_rvec_save(n, x, offset, digits, "%s", "vector.txt");
 @endcode
 @see mpfr_fprintf()
 @else
 @brief 各行に i + offset と x[i] を書き出す。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] digits 桁数。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_rvec_save(n, x, offset, digits, "%s", "vector.txt");
 @endcode
 @see mpfr_fprintf()
 @endif
 */
void libis_rvec_save(int n, rmulti **x, int offset, int digits, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  char gmpfmt[128];
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); }
  // write
  LIBIS_FORMAT(gmpfmt,"%%lld\t%%+.%dRe\n",digits);
  for(i=0;i<n;i++){ if(mpfr_fprintf(fid,gmpfmt,(long long)i+offset,x[i])<0){ ERROR_AT; LIBIS_FAIL(); } }
  // close
  if(fclose(fid)!=0){ LIBIS_FAIL(); }
}

/**
 @if en
 @brief Write i + offset and log2(abs(x[i])) on each line.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] digits Digit count.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_rvec_save_log2_abs(n, x, offset, digits, "%s", "vector.txt");
 @endcode
 @see libis_rallocate(), libis_rabs_r(), libis_rlog2_r(), mpfr_fprintf(), libis_rmfree()
 @else
 @brief 各行に i + offset と log2(abs(x[i])) を書き出す。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] digits 桁数。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_rvec_save_log2_abs(n, x, offset, digits, "%s", "vector.txt");
 @endcode
 @see libis_rallocate(), libis_rabs_r(), libis_rlog2_r(), mpfr_fprintf(), libis_rmfree()
 @endif
 */
void libis_rvec_save_log2_abs(int n, rmulti **x,int offset, int digits, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  char gmpfmt[128];
  rmulti *value=NULL;  
  // allocation
  value=libis_rallocate();
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); }
  // write
  LIBIS_FORMAT(gmpfmt,"%%lld\t%%.%dRe\n",digits);
  for(i=0;i<n;i++){
    libis_rabs_r(value,x[i]);
    libis_rlog2_r(value,value);
    if(mpfr_fprintf(fid,gmpfmt,(long long)i+offset,value)<0){ ERROR_AT; LIBIS_FAIL(); }
  }
  // close
  if(fclose(fid)!=0){ LIBIS_FAIL(); }
  value=libis_rmfree(value);
}

/**
 @if en
 @brief Write consecutive pairs x[i-1], x[i] for i = 1 through n−1.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] digits Digit count.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_rvec_save_itrmap(n, x, digits, "%s", "vector.txt");
 @endcode
 @see mpfr_fprintf()
 @else
 @brief i = 1 から n−1 の隣接対 x[i−1], x[i] を書き出す。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] digits 桁数。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_rvec_save_itrmap(n, x, digits, "%s", "vector.txt");
 @endcode
 @see mpfr_fprintf()
 @endif
 */
void libis_rvec_save_itrmap(int n, rmulti **x, int digits, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  char format[128];
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); }
  // loop
  LIBIS_FORMAT(format,"%%+.%dRe\t%%+.%dRe\n",digits,digits);
  for(i=1;i<n;i++){
    if(mpfr_fprintf(fid,format,x[i-1],x[i])<0){ ERROR_AT; LIBIS_FAIL(); }
  }
  // close
  if(fclose(fid)!=0){ LIBIS_FAIL(); }
}

/**
 @if en
 @brief Read text data into existing storage. Read n whitespace-separated values. Index columns from libis_rvec_save are not skipped.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_rvec_load(n, x, "%s", "vector.txt");
 @endcode
 @see libis_rset_s()
 @else
 @brief 既存領域へテキストデータを読込。 空白区切りの数値を n 個読む。libis_rvec_save の添字列は読み飛ばさない。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_rvec_load(n, x, "%s", "vector.txt");
 @endcode
 @see libis_rset_s()
 @endif
 */
void libis_rvec_load(int n, rmulti **x, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  char str[100000];
  // file name
  va_start(argp,fmt);
  int len=vsnprintf(fname,sizeof(fname),fmt,argp);
  va_end(argp);
  if(len<0 || (size_t)len>=sizeof(fname)){ ERROR_EXIT("Invalid file name format: %s\n",fmt); }
  // open file
  if((fid=fopen(fname,"r"))==0){ ERROR_EXIT("Cannot open file: %s\n",fname); }
  // real
  for(i=0;i<n;i++){
    if(fscanf(fid,"%99999s",str)!=1 || (!isspace(fgetc(fid)) && !feof(fid))){
      ERROR_EXIT("Missing or oversized numeric token: %s\n",fname);
    }
    libis_rset_s(x[i],str);
  }
  // close
  fclose(fid);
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
 libis_rvec_bin_save(n, x, "%s", "data.bin");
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
 libis_rvec_bin_save(n, x, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void libis_rvec_bin_save(int n, rmulti **x, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  if(libis_binary_save(path,'r',0,n,1,x,n)) LIBIS_FAIL();
}

/**
 @if en
 @brief Allocate and load binary data.
 @param[out] n Dimension read from file.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return Owned storage. Check for NULL and release with libis_rvec_free().
 @details Format a path using a literal format such as "%s". Missing files and unrecognized or unsupported headers return NULL and zero the dimensions. Invalid sizes or data after an accepted header and close errors invoke LIBIS_FAIL.
 @code{.c}
 rmulti ** result = libis_rvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、libis_rvec_free() で解放する。
 @details 「%s」などの固定書式でパスを指定する。ファイルを開けない場合や形式が不明・未対応の場合は NULL を返し、寸法を 0 にする。形式認識後の寸法やデータの異常、またはクローズ失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 rmulti ** result = libis_rvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
rmulti **libis_rvec_bin_load(int *n, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  int cols;
  void *out;
  if(libis_binary_load(path,'r',0,n,&cols,&out)==2) LIBIS_FAIL();
  return out;
}

/** @} */

/////////////////////////////////////////////////////////

/** @name rmulti型のベクトルの値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rset_nan(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_nan().
 @code{.c}
 libis_rvec_set_nan(n, x);
 @endcode
 @see libis_rset_nan()
 @else
 @brief `0 <= i < n` の各添字で `libis_rset_nan(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_nan() に従う。
 @code{.c}
 libis_rvec_set_nan(n, x);
 @endcode
 @see libis_rset_nan()
 @endif
 */
void libis_rvec_set_nan(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_nan(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rset_inf(x[i],sgn)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] sgn Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_inf().
 @code{.c}
 libis_rvec_set_inf(n, x, sgn);
 @endcode
 @see libis_rset_inf()
 @else
 @brief `0 <= i < n` の各添字で `libis_rset_inf(x[i],sgn)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] sgn 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_inf() に従う。
 @code{.c}
 libis_rvec_set_inf(n, x, sgn);
 @endcode
 @see libis_rset_inf()
 @endif
 */
void libis_rvec_set_inf(int n, rmulti **x, int sgn)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_inf(x[i],sgn); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rset_s(x[i],str[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] str Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_s().
 @code{.c}
 libis_rvec_set_svec(n, x, str);
 @endcode
 @see libis_rset_s()
 @else
 @brief `0 <= i < n` の各添字で `libis_rset_s(x[i],str[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] str 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_s() に従う。
 @code{.c}
 libis_rvec_set_svec(n, x, str);
 @endcode
 @see libis_rset_s()
 @endif
 */
void libis_rvec_set_svec(int n, rmulti **x, char **str)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_s(x[i],str[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rset_i(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_i().
 @code{.c}
 libis_rvec_set_ivec(n, y, x);
 @endcode
 @see libis_rset_i()
 @else
 @brief `0 <= i < n` の各添字で `libis_rset_i(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_i() に従う。
 @code{.c}
 libis_rvec_set_ivec(n, y, x);
 @endcode
 @see libis_rset_i()
 @endif
 */
void libis_rvec_set_ivec(int n, rmulti **y, int *x)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_i(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rset_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_r().
 @code{.c}
 libis_rvec_set_rvec(n, y, x);
 @endcode
 @see libis_rset_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rset_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_r() に従う。
 @code{.c}
 libis_rvec_set_rvec(n, y, x);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rvec_set_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_r(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rset_d(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_d().
 @code{.c}
 libis_rvec_set_dvec(n, y, x);
 @endcode
 @see libis_rset_d()
 @else
 @brief `0 <= i < n` の各添字で `libis_rset_d(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_d() に従う。
 @code{.c}
 libis_rvec_set_dvec(n, y, x);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_rvec_set_dvec(int n, rmulti **y, double *x)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_d(y[i],x[i]); }
}

// y=x
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_rget_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rget_d().
 @code{.c}
 libis_dvec_set_rvec(n, y, x);
 @endcode
 @see libis_rget_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_rget_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rget_d() に従う。
 @code{.c}
 libis_dvec_set_rvec(n, y, x);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_dvec_set_rvec(int n, double *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_rget_d(x[i]); }
}

// y=x
/**
 @if en
 @brief Convert and assign entries.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_zvec_set_rvec(n, y, x);
 @endcode
 @see libis_rget_d()
 @else
 @brief 各要素を変換して格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_zvec_set_rvec(n, y, x);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_zvec_set_rvec(int n, dcomplex *y, rmulti **x)
{
  double a;
  int i;
  for(i=0; i<n; i++){
    a=libis_rget_d(x[i]);
    Z_SET(y[i],a,0);
  }
}

/**
 @if en
 @brief Keep only the real part. For `0 <= i < n`, evaluate `libis_rset_d(y[i],Z_R(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_d().
 @code{.c}
 libis_rvec_set_zvec(n, y, x);
 @endcode
 @see libis_rset_d()
 @else
 @brief 実部だけを取り出す。`0 <= i < n` の各添字で `libis_rset_d(y[i],Z_R(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_d() に従う。
 @code{.c}
 libis_rvec_set_zvec(n, y, x);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_rvec_set_zvec(int n, rmulti **y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_d(y[i],Z_R(x[i])); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rset_d(x[i],a)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_d().
 @code{.c}
 libis_rvec_set_all_d(n, x, a);
 @endcode
 @see libis_rset_d()
 @else
 @brief `0 <= i < n` の各添字で `libis_rset_d(x[i],a)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_d() に従う。
 @code{.c}
 libis_rvec_set_all_d(n, x, a);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_rvec_set_all_d(int n, rmulti **x, double a)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_d(x[i],a); }
}

/**
 @if en
 @brief Fill with zeros.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rvec_set_zeros(n, x);
 @endcode
 @see libis_rvec_set_all_d()
 @else
 @brief ゼロで埋める。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_set_zeros(n, x);
 @endcode
 @see libis_rvec_set_all_d()
 @endif
 */
void libis_rvec_set_zeros(int n, rmulti **x)
{
  libis_rvec_set_all_d(n,x,0);
}

/**
 @if en
 @brief Fill with ones.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rvec_set_ones(n, x);
 @endcode
 @see libis_rvec_set_all_d()
 @else
 @brief 1 で埋める。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_set_ones(n, x);
 @endcode
 @see libis_rvec_set_all_d()
 @endif
 */
void libis_rvec_set_ones(int n, rmulti **x)
{
  libis_rvec_set_all_d(n,x,1);
}

/**
 @if en
 @brief Set coordinate vector e_k.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] k Zero-based position, 0 ≤ k < n.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rvec_set_unit(n, x, k);
 @endcode
 @see libis_rvec_set_zeros(), libis_rset_d()
 @else
 @brief 第 k 基本ベクトルを設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] k 1 を置く位置。0 ≤ k < n。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_set_unit(n, x, k);
 @endcode
 @see libis_rvec_set_zeros(), libis_rset_d()
 @endif
 */
void libis_rvec_set_unit(int n, rmulti **x, int k)
{
  libis_rvec_set_zeros(n,x);
  libis_rset_d(x[k],1);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rset_d(x[i],i)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_d().
 @code{.c}
 libis_rvec_set_grid(n, x);
 @endcode
 @see libis_rset_d()
 @else
 @brief `0 <= i < n` の各添字で `libis_rset_d(x[i],i)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_d() に従う。
 @code{.c}
 libis_rvec_set_grid(n, x);
 @endcode
 @see libis_rset_d()
 @endif
 */
void libis_rvec_set_grid(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_d(x[i],i); }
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
 libis_rvec_set_rand(n, x, a, b);
 @endcode
 @see libis_rset_rand(), libis_rmul_rd(), libis_radd_rd()
 @else
 @brief 倍率 a、オフセット b で疑似乱数を設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_set_rand(n, x, a, b);
 @endcode
 @see libis_rset_rand(), libis_rmul_rd(), libis_radd_rd()
 @endif
 */
void libis_rvec_set_rand(int n, rmulti **x, double a, double b)
{
  int i;
  for(i=0; i<n; i++){
    libis_rset_rand(x[i]);
    libis_rmul_rd(x[i],x[i],a);
    libis_radd_rd(x[i],x[i],b);
  }
}

/** @} */


////////////////////////////////////////////////////////////////////////


/** @name rmulti型のベクトルの型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief Truncate each element toward zero. Clamp to int range and map NaN to zero.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Convert directly with MPFR_RNDZ, without an intermediate double. Provide n writable integers disjoint from the input. No return value.
 @code{.c}
 libis_rvec_get_ivec(n, y, x);
 @endcode
 @see MPFR mpfr_fits_sint_p and mpfr_get_si.
 @else
 @brief 各要素をゼロ方向に丸める。int の範囲を超えれば端値、NaN は零。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details double に変換せず MPFR_RNDZ で直接整数化する。入力とは別に n 個の整数を書き込める領域を用意する。戻り値なし。
 @code{.c}
 libis_rvec_get_ivec(n, y, x);
 @endcode
 @see MPFR の mpfr_fits_sint_p と mpfr_get_si。
 @endif
 */
void libis_rvec_get_ivec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0;i<n;i++){ y[i]=libis_int_from_real(x[i],MPFR_RNDZ); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_rget_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rget_d().
 @code{.c}
 libis_rvec_get_dvec(n, y, x);
 @endcode
 @see libis_rget_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_rget_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rget_d() に従う。
 @code{.c}
 libis_rvec_get_dvec(n, y, x);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_rvec_get_dvec(int n, double *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_rget_d(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(y[i],libis_rget_d(x[i]),0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rget_d().
 @code{.c}
 libis_rvec_get_zvec(n, y, x);
 @endcode
 @see libis_rget_d()
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(y[i],libis_rget_d(x[i]),0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rget_d() に従う。
 @code{.c}
 libis_rvec_get_zvec(n, y, x);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_rvec_get_zvec(int n, dcomplex *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(y[i],libis_rget_d(x[i]),0); }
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
 libis_rvec_get_svec(n, y, x, format, digits);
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
 libis_rvec_get_svec(n, y, x, format, digits);
 @endcode
 @see libis_char_renew()
 @endif
 */
void libis_rvec_get_svec(int n, char **y, rmulti **x, char format, int digits)
{
  if(n<=0) return;
  if(format!='e' && format!='f' && format!='g') format='g';
  if(digits<0) digits=6;
  char f[1024],buf[1<<13];
  int i;
  LIBIS_FORMAT(f,"%%-.%dR%c",digits,format);
  for(i=0; i<n; i++){
    LIBIS_MPFR_FORMAT(buf,f,x[i]);
    y[i]=libis_char_renew(y[i],buf,NULL);
  }
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name rmulti型のベクトルの要素の配置に関する関数 */
/** @{ */

/**
 @if en
 @brief Reverse the element order in place.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rvec_reverse(n, x);
 @endcode
 @see libis_rswap()
 @else
 @brief 要素順を反転。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_reverse(n, x);
 @endcode
 @see libis_rswap()
 @endif
 */
void libis_rvec_reverse(int n, rmulti **x)
{
  int i;
  for(i=0; i<n/2; i++){
    libis_rswap(x[i],x[n-i-1]);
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
 libis_rvec_swap_at(x, i, j);
 @endcode
 @see libis_rswap()
 @else
 @brief 指定した二つの要素を交換。
 @param[in,out] x 初期値と更新後の値。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_swap_at(x, i, j);
 @endcode
 @see libis_rswap()
 @endif
 */
void libis_rvec_swap_at(rmulti **x, int i, int j)
{
  libis_rswap(x[i],x[j]);
}

/**
 @if en
 @brief Permute entries using I.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] I Permutation of 0 through n-1 without duplicates.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rvec_swap_index(n, x, I);
 @endcode
 @see libis_rvec_allocate_prec(), libis_rswap(), libis_rvec_swap(), libis_rvec_free()
 @else
 @brief I に従って要素を並べ替え。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] I 0 から n-1 を一度ずつ含む置換。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_swap_index(n, x, I);
 @endcode
 @see libis_rvec_allocate_prec(), libis_rswap(), libis_rvec_swap(), libis_rvec_free()
 @endif
 */
void libis_rvec_swap_index(int n, rmulti **x, const int *I)
{
  int i;
  rmulti **y=NULL;
  y=libis_rvec_allocate_prec(n,53);
  for(i=0; i<n; i++){ libis_rswap(y[i],x[I[i]]); }
  libis_rvec_swap(n,x,y);
  y=libis_rvec_free(n,y);
}

/**
 @if en
 @brief Sort entries in place.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rvec_sort(n, x, I);
 @endcode
 @see libis_ivec_set_grid(), libis_rvec_quick_sort()
 @else
 @brief 要素をその場で整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_sort(n, x, I);
 @endcode
 @see libis_ivec_set_grid(), libis_rvec_quick_sort()
 @endif
 */
void libis_rvec_sort(int n, rmulti **x, int *I)
{
  if(I!=NULL){ libis_ivec_set_grid(n,I); }
  libis_rvec_quick_sort(n,x,I,0,n-1);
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
 libis_rvec_quick_sort(n, x, I, left, right);
 @endcode
 @see libis_rswap(), libis_ivec_swap_at(), libis_lt_rr()
 @else
 @brief left から right の範囲を分割して整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in,out] I x と同時に並べ替える初期化済みの添字列。省略時は NULL。
 @param[in] left 左端。
 @param[in] right 右端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_quick_sort(n, x, I, left, right);
 @endcode
 @see libis_rswap(), libis_ivec_swap_at(), libis_lt_rr()
 @endif
 */
void libis_rvec_quick_sort(int n, rmulti **x, int *I, int left, int right)
{
  int i,last;
  /* Recurse only on the shorter partition to bound stack use. */
  while(left<right){
    int pivot=left+(right-left)/2;
    libis_rswap(x[left],x[pivot]);
    if(I!=NULL) libis_ivec_swap_at(I,left,pivot);
    last=left;
    for(i=left+1; i<=right; i++){
      if(libis_lt_rr(x[i],x[left])){
        ++last;
        libis_rswap(x[last],x[i]);
        if(I!=NULL) libis_ivec_swap_at(I,last,i);
      }
    }
    libis_rswap(x[left],x[last]);
    if(I!=NULL) libis_ivec_swap_at(I,left,last);
    if(last-left<right-last){
      libis_rvec_quick_sort(n,x,I,left,last-1);
      left=last+1;
    }else{
      libis_rvec_quick_sort(n,x,I,last+1,right);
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
 libis_rvec_sort_index(I, n, X);
 @endcode
 @see libis_rvec_allocate_clone_rvec(), libis_rvec_sort(), libis_rvec_free()
 @else
 @brief 整列順の添字を I に格納。
 @param[out] I 結果 I の格納先。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_sort_index(I, n, X);
 @endcode
 @see libis_rvec_allocate_clone_rvec(), libis_rvec_sort(), libis_rvec_free()
 @endif
 */
void libis_rvec_sort_index(int *I, int n, rmulti **X)
{
  rmulti **Y=NULL;
  Y=libis_rvec_allocate_clone_rvec(n,X);
  libis_rvec_sort(n,Y,I);
  Y=libis_rvec_free(n,Y);
}


/** @} */

////////////////////////////////////////////////////////////////////////

/** @name rmulti型のベクトルの数学関数に関する関数 */
/** @{ */

/**
 @if en
 @brief Copy entries from the source.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Use disjoint storage or the same vector for x and y. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rvec_copy_rvec(n, y, x);
 @endcode
 @see libis_rset_r()
 @else
 @brief 入力から各要素をコピー。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、x と y は同一ベクトルまたは重ならない領域にする。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_copy_rvec(n, y, x);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rvec_copy_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  if(y==x){ return; }
  for(i=0; i<n; i++){ libis_rset_r(y[i],x[i]); }
}

/**
 @if en
 @brief Copy from the indexed source.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @param[in] I Source indices for y[i] = x[I[i]]. For in-place use, pass a permutation.
 @details Use valid dimensions and indices. Use disjoint storage or the same vector for x and y. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @details For y == x the index array must be a permutation.
 @code{.c}
 libis_rvec_copy_rvec_index(n, y, x, I);
 @endcode
 @see libis_rvec_swap_index(), libis_rset_r()
 @else
 @brief 添字で指定した入力から複製。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @param[in] I y[i] = x[I[i]] の入力添字。同一領域の場合は置換を渡す。
 @details 有効な寸法と添字を使い、x と y は同一ベクトルまたは重ならない領域にする。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @details y == x の場合、添字列は置換とする。
 @code{.c}
 libis_rvec_copy_rvec_index(n, y, x, I);
 @endcode
 @see libis_rvec_swap_index(), libis_rset_r()
 @endif
 */
void libis_rvec_copy_rvec_index(int n, rmulti **y, rmulti **x, int *I)
{
  int i;
  if(y==x){ libis_rvec_swap_index(n,x,I); return; }
  for(i=0; i<n; i++){ libis_rset_r(y[i],x[I[i]]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rset_r(y[I[i]],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] I Valid zero-based indices.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rset_r().
 @code{.c}
 libis_rvec_index_copy_rvec(n, y, I, x);
 @endcode
 @see libis_rset_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rset_r(y[I[i]],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rset_r() に従う。
 @code{.c}
 libis_rvec_index_copy_rvec(n, y, I, x);
 @endcode
 @see libis_rset_r()
 @endif
 */
void libis_rvec_index_copy_rvec(int n, rmulti **y, int *I, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rset_r(y[I[i]],x[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_rmul_2exp(y[i],x[i],p)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] p Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmul_2exp().
 @code{.c}
 libis_rvec_mul_2exp_rvec(n, y, x, p);
 @endcode
 @see libis_rmul_2exp()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_rmul_2exp(y[i],x[i],p)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] p 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmul_2exp() に従う。
 @code{.c}
 libis_rvec_mul_2exp_rvec(n, y, x, p);
 @endcode
 @see libis_rmul_2exp()
 @endif
 */
void libis_rvec_mul_2exp_rvec(int n, rmulti **y, rmulti **x, int p)
{
  int i;
  for(i=0; i<n; i++){ libis_rmul_2exp(y[i],x[i],p); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_rdiv_2exp(y[i],x[i],p)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] p Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rdiv_2exp().
 @code{.c}
 libis_rvec_div_2exp_rvec(n, y, x, p);
 @endcode
 @see libis_rdiv_2exp()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_rdiv_2exp(y[i],x[i],p)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] p 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rdiv_2exp() に従う。
 @code{.c}
 libis_rvec_div_2exp_rvec(n, y, x, p);
 @endcode
 @see libis_rdiv_2exp()
 @endif
 */
void libis_rvec_div_2exp_rvec(int n, rmulti **y, rmulti **x, int p)
{
  int i;
  for(i=0; i<n; i++){ libis_rdiv_2exp(y[i],x[i],p); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rintfloor_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rintfloor_r().
 @code{.c}
 libis_rvec_intfloor_rvec(n, y, x);
 @endcode
 @see libis_rintfloor_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rintfloor_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rintfloor_r() に従う。
 @code{.c}
 libis_rvec_intfloor_rvec(n, y, x);
 @endcode
 @see libis_rintfloor_r()
 @endif
 */
void libis_rvec_intfloor_rvec(int n, rmulti **y, rmulti **x){ int i; for(i=0; i<n; i++){ libis_rintfloor_r(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rintceil_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rintceil_r().
 @code{.c}
 libis_rvec_intceil_rvec(n, y, x);
 @endcode
 @see libis_rintceil_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rintceil_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rintceil_r() に従う。
 @code{.c}
 libis_rvec_intceil_rvec(n, y, x);
 @endcode
 @see libis_rintceil_r()
 @endif
 */
void libis_rvec_intceil_rvec (int n, rmulti **y, rmulti **x){ int i; for(i=0; i<n; i++){ libis_rintceil_r(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rintround_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rintround_r().
 @code{.c}
 libis_rvec_intround_rvec(n, y, x);
 @endcode
 @see libis_rintround_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rintround_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rintround_r() に従う。
 @code{.c}
 libis_rvec_intround_rvec(n, y, x);
 @endcode
 @see libis_rintround_r()
 @endif
 */
void libis_rvec_intround_rvec(int n, rmulti **y, rmulti **x){ int i; for(i=0; i<n; i++){ libis_rintround_r(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rinttrunc_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rinttrunc_r().
 @code{.c}
 libis_rvec_inttrunc_rvec(n, y, x);
 @endcode
 @see libis_rinttrunc_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rinttrunc_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rinttrunc_r() に従う。
 @code{.c}
 libis_rvec_inttrunc_rvec(n, y, x);
 @endcode
 @see libis_rinttrunc_r()
 @endif
 */
void libis_rvec_inttrunc_rvec(int n, rmulti **y, rmulti **x){ int i; for(i=0; i<n; i++){ libis_rinttrunc_r(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rtrunc10_r(y[i],x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rtrunc10_r().
 @code{.c}
 libis_rvec_trunc10_rvec(n, y, x, digits);
 @endcode
 @see libis_rtrunc10_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rtrunc10_r(y[i],x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rtrunc10_r() に従う。
 @code{.c}
 libis_rvec_trunc10_rvec(n, y, x, digits);
 @endcode
 @see libis_rtrunc10_r()
 @endif
 */
void libis_rvec_trunc10_rvec(int n, rmulti **y, rmulti **x, int digits){ int i; for(i=0; i<n; i++){ libis_rtrunc10_r(y[i],x[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rtrunc2_r(y[i],x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rtrunc2_r().
 @code{.c}
 libis_rvec_trunc2_rvec(n, y, x, digits);
 @endcode
 @see libis_rtrunc2_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rtrunc2_r(y[i],x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rtrunc2_r() に従う。
 @code{.c}
 libis_rvec_trunc2_rvec(n, y, x, digits);
 @endcode
 @see libis_rtrunc2_r()
 @endif
 */
void libis_rvec_trunc2_rvec (int n, rmulti **y, rmulti **x, int digits){ int i; for(i=0; i<n; i++){ libis_rtrunc2_r (y[i],x[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rtrunc10_r(y[i],x[i],count)` with `count` obtained from digits[i] as described below.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Counts truncated toward zero and clamped to int range. NaN gives zero.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rtrunc10_r().
 @code{.c}
 libis_rvec_trunc10_rvec_dvec(n, y, x, digits);
 @endcode
 @see libis_rtrunc10_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rtrunc10_r(y[i],x[i],count)` を実行する。count は下記の規則で digits[i] を整数化した値。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 桁数はゼロ方向に丸めて int の範囲に制限。NaN は零。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rtrunc10_r() に従う。
 @code{.c}
 libis_rvec_trunc10_rvec_dvec(n, y, x, digits);
 @endcode
 @see libis_rtrunc10_r()
 @endif
 */
void libis_rvec_trunc10_rvec_dvec(int n, rmulti **y, rmulti **x, double *digits){ int i; for(i=0; i<n; i++){ libis_rtrunc10_r(y[i],x[i],libis_int_from_double(digits[i])); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rtrunc2_r(y[i],x[i],count)` with `count` obtained from digits[i] as described below.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Counts truncated toward zero and clamped to int range. NaN gives zero.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rtrunc2_r().
 @code{.c}
 libis_rvec_trunc2_rvec_dvec(n, y, x, digits);
 @endcode
 @see libis_rtrunc2_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_rtrunc2_r(y[i],x[i],count)` を実行する。count は下記の規則で digits[i] を整数化した値。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 桁数はゼロ方向に丸めて int の範囲に制限。NaN は零。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rtrunc2_r() に従う。
 @code{.c}
 libis_rvec_trunc2_rvec_dvec(n, y, x, digits);
 @endcode
 @see libis_rtrunc2_r()
 @endif
 */
void libis_rvec_trunc2_rvec_dvec (int n, rmulti **y, rmulti **x, double *digits){ int i; for(i=0; i<n; i++){ libis_rtrunc2_r (y[i],x[i],libis_int_from_double(digits[i])); }}

/**
 @if en
 @brief Negation. For `0 <= i < n`, evaluate `libis_rneg_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rneg_r().
 @code{.c}
 libis_rvec_neg_rvec(n, y, x);
 @endcode
 @see libis_rneg_r()
 @else
 @brief 符号反転。`0 <= i < n` の各添字で `libis_rneg_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rneg_r() に従う。
 @code{.c}
 libis_rvec_neg_rvec(n, y, x);
 @endcode
 @see libis_rneg_r()
 @endif
 */
void libis_rvec_neg_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rneg_r(y[i],x[i]); }
}

/**
 @if en
 @brief Absolute value. For `0 <= i < n`, evaluate `libis_rabs_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rabs_r().
 @code{.c}
 libis_rvec_abs_rvec(n, y, x);
 @endcode
 @see libis_rabs_r()
 @else
 @brief 絶対値。`0 <= i < n` の各添字で `libis_rabs_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rabs_r() に従う。
 @code{.c}
 libis_rvec_abs_rvec(n, y, x);
 @endcode
 @see libis_rabs_r()
 @endif
 */
void libis_rvec_abs_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rabs_r(y[i],x[i]); }
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `libis_rsqrt_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsqrt_r().
 @code{.c}
 libis_rvec_sqrt_rvec(n, y, x);
 @endcode
 @see libis_rsqrt_r()
 @else
 @brief 平方根。`0 <= i < n` の各添字で `libis_rsqrt_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsqrt_r() に従う。
 @code{.c}
 libis_rvec_sqrt_rvec(n, y, x);
 @endcode
 @see libis_rsqrt_r()
 @endif
 */
void libis_rvec_sqrt_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rsqrt_r(y[i],x[i]); }
}

/**
 @if en
 @brief Exponential. For `0 <= i < n`, evaluate `libis_rexp_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rexp_r().
 @code{.c}
 libis_rvec_exp_rvec(n, y, x);
 @endcode
 @see libis_rexp_r()
 @else
 @brief 指数関数。`0 <= i < n` の各添字で `libis_rexp_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rexp_r() に従う。
 @code{.c}
 libis_rvec_exp_rvec(n, y, x);
 @endcode
 @see libis_rexp_r()
 @endif
 */
void libis_rvec_exp_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rexp_r(y[i],x[i]); }
}

/**
 @if en
 @brief Natural logarithm. For `0 <= i < n`, evaluate `libis_rlog_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rlog_r().
 @code{.c}
 libis_rvec_log_rvec(n, y, x);
 @endcode
 @see libis_rlog_r()
 @else
 @brief 自然対数。`0 <= i < n` の各添字で `libis_rlog_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rlog_r() に従う。
 @code{.c}
 libis_rvec_log_rvec(n, y, x);
 @endcode
 @see libis_rlog_r()
 @endif
 */
void libis_rvec_log_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rlog_r(y[i],x[i]); }
}

/**
 @if en
 @brief Base-2 logarithm. For `0 <= i < n`, evaluate `libis_rlog2_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rlog2_r().
 @code{.c}
 libis_rvec_log2_rvec(n, y, x);
 @endcode
 @see libis_rlog2_r()
 @else
 @brief 底 2 の対数。`0 <= i < n` の各添字で `libis_rlog2_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rlog2_r() に従う。
 @code{.c}
 libis_rvec_log2_rvec(n, y, x);
 @endcode
 @see libis_rlog2_r()
 @endif
 */
void libis_rvec_log2_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rlog2_r(y[i],x[i]); }
}

/**
 @if en
 @brief Base-10 logarithm. For `0 <= i < n`, evaluate `libis_rlog10_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rlog10_r().
 @code{.c}
 libis_rvec_log10_rvec(n, y, x);
 @endcode
 @see libis_rlog10_r()
 @else
 @brief 常用対数。`0 <= i < n` の各添字で `libis_rlog10_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rlog10_r() に従う。
 @code{.c}
 libis_rvec_log10_rvec(n, y, x);
 @endcode
 @see libis_rlog10_r()
 @endif
 */
void libis_rvec_log10_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_rlog10_r(y[i],x[i]); }
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_radd_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_radd_rr().
 @code{.c}
 libis_rvec_add_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_radd_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_radd_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_radd_rr() に従う。
 @code{.c}
 libis_rvec_add_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_radd_rr()
 @endif
 */
void libis_rvec_add_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_radd_rr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_radd_rd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_radd_rd().
 @code{.c}
 libis_rvec_add_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_radd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_radd_rd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_radd_rd() に従う。
 @code{.c}
 libis_rvec_add_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_radd_rd()
 @endif
 */
void libis_rvec_add_rvec_dvec(int n, rmulti **z, rmulti **x, double *y)
{
  int i;
  for(i=0; i<n; i++){ libis_radd_rd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_radd_rd(z[i],y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_radd_rd().
 @code{.c}
 libis_rvec_add_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_radd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_radd_rd(z[i],y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_radd_rd() に従う。
 @code{.c}
 libis_rvec_add_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_radd_rd()
 @endif
 */
void libis_rvec_add_dvec_rvec(int n, rmulti **z, double *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_radd_rd(z[i],y[i],x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_radd_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_radd_rr().
 @code{.c}
 libis_rvec_add_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_radd_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_radd_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_radd_rr() に従う。
 @code{.c}
 libis_rvec_add_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_radd_rr()
 @endif
 */
void libis_rvec_add_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_radd_rr(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_radd_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_radd_rd().
 @code{.c}
 libis_rvec_add_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_radd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_radd_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_radd_rd() に従う。
 @code{.c}
 libis_rvec_add_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_radd_rd()
 @endif
 */
void libis_rvec_add_rvec_dscalar(int n, rmulti **z, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ libis_radd_rd(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_radd_rd(z[i],y,x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_radd_rd().
 @code{.c}
 libis_rvec_add_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_radd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_radd_rd(z[i],y,x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_radd_rd() に従う。
 @code{.c}
 libis_rvec_add_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_radd_rd()
 @endif
 */
void libis_rvec_add_dvec_rscalar(int n, rmulti **z, double *x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_radd_rd(z[i],y,x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_radd_rr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_radd_rr().
 @code{.c}
 libis_rvec_add_rscalar_rvec(n, z, x, y);
 @endcode
 @see libis_radd_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_radd_rr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_radd_rr() に従う。
 @code{.c}
 libis_rvec_add_rscalar_rvec(n, z, x, y);
 @endcode
 @see libis_radd_rr()
 @endif
 */
void libis_rvec_add_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_radd_rr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_radd_rd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_radd_rd().
 @code{.c}
 libis_rvec_add_rscalar_dvec(n, z, x, y);
 @endcode
 @see libis_radd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_radd_rd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_radd_rd() に従う。
 @code{.c}
 libis_rvec_add_rscalar_dvec(n, z, x, y);
 @endcode
 @see libis_radd_rd()
 @endif
 */
void libis_rvec_add_rscalar_dvec(int n, rmulti **z, rmulti *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ libis_radd_rd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_radd_dr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_radd_dr().
 @code{.c}
 libis_rvec_add_dscalar_rvec(n, z, x, y);
 @endcode
 @see libis_radd_dr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_radd_dr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_radd_dr() に従う。
 @code{.c}
 libis_rvec_add_dscalar_rvec(n, z, x, y);
 @endcode
 @see libis_radd_dr()
 @endif
 */
void libis_rvec_add_dscalar_rvec(int n, rmulti **z, double x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_radd_dr(z[i],x,y[i]); }
}

//////////////////////////////////////////////////////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_rsub_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsub_rr().
 @code{.c}
 libis_rvec_sub_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rsub_rr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_rsub_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsub_rr() に従う。
 @code{.c}
 libis_rvec_sub_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rsub_rr()
 @endif
 */
void libis_rvec_sub_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rsub_rr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_rsub_rd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsub_rd().
 @code{.c}
 libis_rvec_sub_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_rsub_rd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_rsub_rd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsub_rd() に従う。
 @code{.c}
 libis_rvec_sub_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_rsub_rd()
 @endif
 */
void libis_rvec_sub_rvec_dvec(int n, rmulti **z, rmulti **x, double *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rsub_rd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_rsub_dr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsub_dr().
 @code{.c}
 libis_rvec_sub_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_rsub_dr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_rsub_dr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsub_dr() に従う。
 @code{.c}
 libis_rvec_sub_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_rsub_dr()
 @endif
 */
void libis_rvec_sub_dvec_rvec(int n, rmulti **z, double *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rsub_dr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_rsub_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsub_rr().
 @code{.c}
 libis_rvec_sub_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rsub_rr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_rsub_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsub_rr() に従う。
 @code{.c}
 libis_rvec_sub_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rsub_rr()
 @endif
 */
void libis_rvec_sub_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rsub_rr(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_rsub_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsub_rd().
 @code{.c}
 libis_rvec_sub_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_rsub_rd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_rsub_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsub_rd() に従う。
 @code{.c}
 libis_rvec_sub_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_rsub_rd()
 @endif
 */
void libis_rvec_sub_rvec_dscalar(int n, rmulti **z, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ libis_rsub_rd(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_rsub_dr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsub_dr().
 @code{.c}
 libis_rvec_sub_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rsub_dr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_rsub_dr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsub_dr() に従う。
 @code{.c}
 libis_rvec_sub_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rsub_dr()
 @endif
 */
void libis_rvec_sub_dvec_rscalar(int n, rmulti **z, double *x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rsub_dr(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_rsub_rr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsub_rr().
 @code{.c}
 libis_rvec_sub_rscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rsub_rr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_rsub_rr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsub_rr() に従う。
 @code{.c}
 libis_rvec_sub_rscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rsub_rr()
 @endif
 */
void libis_rvec_sub_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rsub_rr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_rsub_rd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsub_rd().
 @code{.c}
 libis_rvec_sub_rscalar_dvec(n, z, x, y);
 @endcode
 @see libis_rsub_rd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_rsub_rd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsub_rd() に従う。
 @code{.c}
 libis_rvec_sub_rscalar_dvec(n, z, x, y);
 @endcode
 @see libis_rsub_rd()
 @endif
 */
void libis_rvec_sub_rscalar_dvec(int n, rmulti **z, rmulti *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rsub_rd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_rsub_dr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsub_dr().
 @code{.c}
 libis_rvec_sub_dscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rsub_dr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_rsub_dr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsub_dr() に従う。
 @code{.c}
 libis_rvec_sub_dscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rsub_dr()
 @endif
 */
void libis_rvec_sub_dscalar_rvec(int n, rmulti **z, double x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rsub_dr(z[i],x,y[i]); }
}

//////////////////////////////////////////////////////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_rmul_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmul_rr().
 @code{.c}
 libis_rvec_mul_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rmul_rr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_rmul_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmul_rr() に従う。
 @code{.c}
 libis_rvec_mul_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rmul_rr()
 @endif
 */
void libis_rvec_mul_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rmul_rr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_rmul_rd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmul_rd().
 @code{.c}
 libis_rvec_mul_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_rmul_rd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_rmul_rd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmul_rd() に従う。
 @code{.c}
 libis_rvec_mul_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_rmul_rd()
 @endif
 */
void libis_rvec_mul_rvec_dvec(int n, rmulti **z, rmulti **x, double *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rmul_rd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_rmul_dr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmul_dr().
 @code{.c}
 libis_rvec_mul_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_rmul_dr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_rmul_dr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmul_dr() に従う。
 @code{.c}
 libis_rvec_mul_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_rmul_dr()
 @endif
 */
void libis_rvec_mul_dvec_rvec(int n, rmulti **z, double *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rmul_dr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_rmul_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmul_rr().
 @code{.c}
 libis_rvec_mul_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rmul_rr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_rmul_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmul_rr() に従う。
 @code{.c}
 libis_rvec_mul_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rmul_rr()
 @endif
 */
void libis_rvec_mul_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rmul_rr(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_rmul_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmul_rd().
 @code{.c}
 libis_rvec_mul_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_rmul_rd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_rmul_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmul_rd() に従う。
 @code{.c}
 libis_rvec_mul_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_rmul_rd()
 @endif
 */
void libis_rvec_mul_rvec_dscalar(int n, rmulti **z, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ libis_rmul_rd(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_rmul_dr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmul_dr().
 @code{.c}
 libis_rvec_mul_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rmul_dr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_rmul_dr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmul_dr() に従う。
 @code{.c}
 libis_rvec_mul_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rmul_dr()
 @endif
 */
void libis_rvec_mul_dvec_rscalar(int n, rmulti **z, double *x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rmul_dr(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_rmul_rr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmul_rr().
 @code{.c}
 libis_rvec_mul_rscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rmul_rr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_rmul_rr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmul_rr() に従う。
 @code{.c}
 libis_rvec_mul_rscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rmul_rr()
 @endif
 */
void libis_rvec_mul_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rmul_rr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_rmul_rd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmul_rd().
 @code{.c}
 libis_rvec_mul_rscalar_dvec(n, z, x, y);
 @endcode
 @see libis_rmul_rd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_rmul_rd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmul_rd() に従う。
 @code{.c}
 libis_rvec_mul_rscalar_dvec(n, z, x, y);
 @endcode
 @see libis_rmul_rd()
 @endif
 */
void libis_rvec_mul_rscalar_dvec(int n, rmulti **z, rmulti *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rmul_rd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_rmul_dr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmul_dr().
 @code{.c}
 libis_rvec_mul_dscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rmul_dr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_rmul_dr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmul_dr() に従う。
 @code{.c}
 libis_rvec_mul_dscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rmul_dr()
 @endif
 */
void libis_rvec_mul_dscalar_rvec(int n, rmulti **z, double x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rmul_dr(z[i],x,y[i]); }
}


//////////////////////////////////////////////////////////

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_rdiv_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rdiv_rr().
 @code{.c}
 libis_rvec_div_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rdiv_rr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_rdiv_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rdiv_rr() に従う。
 @code{.c}
 libis_rvec_div_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rdiv_rr()
 @endif
 */
void libis_rvec_div_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rdiv_rr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_rdiv_rd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rdiv_rd().
 @code{.c}
 libis_rvec_div_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_rdiv_rd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_rdiv_rd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rdiv_rd() に従う。
 @code{.c}
 libis_rvec_div_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_rdiv_rd()
 @endif
 */
void libis_rvec_div_rvec_dvec(int n, rmulti **z, rmulti **x, double *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rdiv_rd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_rdiv_dr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rdiv_dr().
 @code{.c}
 libis_rvec_div_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_rdiv_dr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_rdiv_dr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rdiv_dr() に従う。
 @code{.c}
 libis_rvec_div_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_rdiv_dr()
 @endif
 */
void libis_rvec_div_dvec_rvec(int n, rmulti **z, double *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rdiv_dr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_rdiv_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rdiv_rr().
 @code{.c}
 libis_rvec_div_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rdiv_rr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_rdiv_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rdiv_rr() に従う。
 @code{.c}
 libis_rvec_div_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rdiv_rr()
 @endif
 */
void libis_rvec_div_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rdiv_rr(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_rdiv_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rdiv_rd().
 @code{.c}
 libis_rvec_div_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_rdiv_rd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_rdiv_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rdiv_rd() に従う。
 @code{.c}
 libis_rvec_div_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_rdiv_rd()
 @endif
 */
void libis_rvec_div_rvec_dscalar(int n, rmulti **z, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ libis_rdiv_rd(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_rdiv_dr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rdiv_dr().
 @code{.c}
 libis_rvec_div_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rdiv_dr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_rdiv_dr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rdiv_dr() に従う。
 @code{.c}
 libis_rvec_div_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rdiv_dr()
 @endif
 */
void libis_rvec_div_dvec_rscalar(int n, rmulti **z, double *x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rdiv_dr(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_rdiv_rr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rdiv_rr().
 @code{.c}
 libis_rvec_div_rscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rdiv_rr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_rdiv_rr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rdiv_rr() に従う。
 @code{.c}
 libis_rvec_div_rscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rdiv_rr()
 @endif
 */
void libis_rvec_div_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rdiv_rr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_rdiv_rd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rdiv_rd().
 @code{.c}
 libis_rvec_div_rscalar_dvec(n, z, x, y);
 @endcode
 @see libis_rdiv_rd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_rdiv_rd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rdiv_rd() に従う。
 @code{.c}
 libis_rvec_div_rscalar_dvec(n, z, x, y);
 @endcode
 @see libis_rdiv_rd()
 @endif
 */
void libis_rvec_div_rscalar_dvec(int n, rmulti **z, rmulti *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rdiv_rd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_rdiv_dr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rdiv_dr().
 @code{.c}
 libis_rvec_div_dscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rdiv_dr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_rdiv_dr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rdiv_dr() に従う。
 @code{.c}
 libis_rvec_div_dscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rdiv_dr()
 @endif
 */
void libis_rvec_div_dscalar_rvec(int n, rmulti **z, double x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rdiv_dr(z[i],x,y[i]); }
}


//////////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_radd_mul_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_radd_mul_rr().
 @code{.c}
 libis_rvec_add_mul_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_radd_mul_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_radd_mul_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_radd_mul_rr() に従う。
 @code{.c}
 libis_rvec_add_mul_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_radd_mul_rr()
 @endif
 */
void libis_rvec_add_mul_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_radd_mul_rr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_radd_mul_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_radd_mul_rr().
 @code{.c}
 libis_rvec_add_mul_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_radd_mul_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_radd_mul_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_radd_mul_rr() に従う。
 @code{.c}
 libis_rvec_add_mul_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_radd_mul_rr()
 @endif
 */
void libis_rvec_add_mul_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_radd_mul_rr(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_radd_mul_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_radd_mul_rd().
 @code{.c}
 libis_rvec_add_mul_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_radd_mul_rd()
 @else
 @brief `0 <= i < n` の各添字で `libis_radd_mul_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_radd_mul_rd() に従う。
 @code{.c}
 libis_rvec_add_mul_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_radd_mul_rd()
 @endif
 */
void libis_rvec_add_mul_rvec_dscalar(int n, rmulti **z, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ libis_radd_mul_rd(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rsub_mul_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsub_mul_rr().
 @code{.c}
 libis_rvec_sub_mul_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rsub_mul_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_rsub_mul_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsub_mul_rr() に従う。
 @code{.c}
 libis_rvec_sub_mul_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rsub_mul_rr()
 @endif
 */
void libis_rvec_sub_mul_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_rsub_mul_rr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rsub_mul_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsub_mul_rr().
 @code{.c}
 libis_rvec_sub_mul_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rsub_mul_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_rsub_mul_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsub_mul_rr() に従う。
 @code{.c}
 libis_rvec_sub_mul_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rsub_mul_rr()
 @endif
 */
void libis_rvec_sub_mul_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ libis_rsub_mul_rr(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rsub_mul_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rsub_mul_rd().
 @code{.c}
 libis_rvec_sub_mul_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_rsub_mul_rd()
 @else
 @brief `0 <= i < n` の各添字で `libis_rsub_mul_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rsub_mul_rd() に従う。
 @code{.c}
 libis_rvec_sub_mul_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_rsub_mul_rd()
 @endif
 */
void libis_rvec_sub_mul_rvec_dscalar(int n, rmulti **z, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ libis_rsub_mul_rd(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rabs_sub_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rabs_sub_rr().
 @code{.c}
 libis_rvec_abs_sub_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rabs_sub_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_rabs_sub_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rabs_sub_rr() に従う。
 @code{.c}
 libis_rvec_abs_sub_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rabs_sub_rr()
 @endif
 */
void libis_rvec_abs_sub_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){
    libis_rabs_sub_rr(z[i],x[i],y[i]);
  }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rabs_sub_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rabs_sub_rr().
 @code{.c}
 libis_rvec_abs_sub_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rabs_sub_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_rabs_sub_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rabs_sub_rr() に従う。
 @code{.c}
 libis_rvec_abs_sub_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rabs_sub_rr()
 @endif
 */
void libis_rvec_abs_sub_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){
    libis_rabs_sub_rr(z[i],x[i],y);
  }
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
 libis_rvec_mul_rmat_rvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_rset_zero(), libis_radd_mul_rr(), libis_rvec_copy_rvec()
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
 libis_rvec_mul_rmat_rvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_rset_zero(), libis_radd_mul_rr(), libis_rvec_copy_rvec()
 @endif
 */
void libis_rvec_mul_rmat_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x)
{
  int i,j;
  rmulti **z=NULL;
  RVAp(z,y,m);
  for(i=0; i<m; i++){
    libis_rset_zero(z[i]); // z=0
    for(j=0; j<n; j++){
      libis_radd_mul_rr(z[i],MAT(A,i,j,LDA),x[j]); // z+=A*x
    }
  }
  libis_rvec_copy_rvec(m,y,z); // y=z
  RVF(z,m);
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
 libis_rvec_add_mul_rmat_rvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_rset_r(), libis_radd_mul_rr(), libis_rvec_copy_rvec()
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
 libis_rvec_add_mul_rmat_rvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_rset_r(), libis_radd_mul_rr(), libis_rvec_copy_rvec()
 @endif
 */
void libis_rvec_add_mul_rmat_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x)
{
  int i,j;
  rmulti **z=NULL;
  RVAp(z,y,m);
  for(i=0; i<m; i++){
    libis_rset_r(z[i],y[i]); // z=y
    for(j=0; j<n; j++){
      libis_radd_mul_rr(z[i],MAT(A,i,j,LDA),x[j]); // z+=A*x
    }
  }
  libis_rvec_copy_rvec(m,y,z); // y=z
  RVF(z,m);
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
 libis_rvec_sub_mul_rmat_rvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_rset_r(), libis_rsub_mul_rr(), libis_rvec_copy_rvec()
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
 libis_rvec_sub_mul_rmat_rvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_rset_r(), libis_rsub_mul_rr(), libis_rvec_copy_rvec()
 @endif
 */
void libis_rvec_sub_mul_rmat_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x)
{
  int i,j;
  rmulti **z=NULL;
  RVAp(z,y,m);
  for(i=0; i<m; i++){
    libis_rset_r(z[i],y[i]); // z=y
    for(j=0; j<n; j++){
      libis_rsub_mul_rr(z[i],MAT(A,i,j,LDA),x[j]); // z-=A*x
    }
  }
  libis_rvec_copy_rvec(m,y,z); // y=z
  RVF(z,m);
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
 libis_rvec_mul_rmat_t_rvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_rset_zero(), libis_radd_mul_rr(), libis_rvec_copy_rvec()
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
 libis_rvec_mul_rmat_t_rvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_rset_zero(), libis_radd_mul_rr(), libis_rvec_copy_rvec()
 @endif
 */
void libis_rvec_mul_rmat_t_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x)
{
  int i,j;
  rmulti **z=NULL;
  RVAp(z,y,n);
  for(j=0; j<n; j++){
    libis_rset_zero(z[j]); // z=0
    for(i=0; i<m; i++){
      libis_radd_mul_rr(z[j],MAT(A,i,j,LDA),x[i]); // z=A'*x
    }
  }
  libis_rvec_copy_rvec(n,y,z); // y=z
  RVF(z,n);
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
 libis_rvec_add_mul_rmat_t_rvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_rset_r(), libis_radd_mul_rr(), libis_rvec_copy_rvec()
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
 libis_rvec_add_mul_rmat_t_rvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_rset_r(), libis_radd_mul_rr(), libis_rvec_copy_rvec()
 @endif
 */
void libis_rvec_add_mul_rmat_t_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x)
{
  int i,j;
  rmulti **z=NULL;
  RVAp(z,y,n);
  for(j=0; j<n; j++){
    libis_rset_r(z[j],y[j]); // z=y
    for(i=0; i<m; i++){
      libis_radd_mul_rr(z[j],MAT(A,i,j,LDA),x[i]); // z+=A'*x
    }
  }
  libis_rvec_copy_rvec(n,y,z); // y=z
  RVF(z,n);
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
 libis_rvec_sub_mul_rmat_t_rvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_rset_r(), libis_rsub_mul_rr(), libis_rvec_copy_rvec()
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
 libis_rvec_sub_mul_rmat_t_rvec(m, n, y, A, LDA, x);
 @endcode
 @see libis_rset_r(), libis_rsub_mul_rr(), libis_rvec_copy_rvec()
 @endif
 */
void libis_rvec_sub_mul_rmat_t_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x)
{
  int i,j;
  rmulti **z=NULL;
  RVAp(z,y,n);
  for(j=0; j<n; j++){
    libis_rset_r(z[j],y[j]); // z=y
    for(i=0; i<m; i++){
      libis_rsub_mul_rr(z[j],MAT(A,i,j,LDA),x[i]); // z-=A'*x
    }
  }
  libis_rvec_copy_rvec(n,y,z); // y=z
  RVF(z,n);
}

/**
 @if en
 @brief Sum the entries.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rsum_rvec(value, n, x);
 @endcode
 @see libis_rset_zero(), libis_radd_rr()
 @else
 @brief 要素の総和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsum_rvec(value, n, x);
 @endcode
 @see libis_rset_zero(), libis_radd_rr()
 @endif
 */
void libis_rsum_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  libis_rset_zero(value);
  for(i=0; i<n; i++){ libis_radd_rr(value,value,x[i]); }
}

/**
 @if en
 @brief Sum of magnitudes.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rsum_abs_rvec(value, n, x);
 @endcode
 @see libis_rset_zero(), libis_radd_abs_r()
 @else
 @brief 絶対値の総和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsum_abs_rvec(value, n, x);
 @endcode
 @see libis_rset_zero(), libis_radd_abs_r()
 @endif
 */
void libis_rsum_abs_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  libis_rset_zero(value); // value=0
  for(i=0; i<n; i++){ libis_radd_abs_r(value,x[i]); } // value+=abs(x[i])
}

/**
 @if en
 @brief Sum of squared magnitudes.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rsum_pow2_abs_rvec(value, n, x);
 @endcode
 @see libis_rset_zero(), libis_radd_mul_rr()
 @else
 @brief 絶対値の二乗和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsum_pow2_abs_rvec(value, n, x);
 @endcode
 @see libis_rset_zero(), libis_radd_mul_rr()
 @endif
 */
void libis_rsum_pow2_abs_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  libis_rset_zero(value);
  for(i=0; i<n; i++){ libis_radd_mul_rr(value,x[i],x[i]); }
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
 libis_rinnprod_rvec_rvec(value, n, x, y);
 @endcode
 @see libis_rset_zero(), libis_radd_mul_rr()
 @else
 @brief 内積。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rinnprod_rvec_rvec(value, n, x, y);
 @endcode
 @see libis_rset_zero(), libis_radd_mul_rr()
 @endif
 */
void libis_rinnprod_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y)
{
  int i;
  libis_rset_zero(value);
  for(i=0; i<n; i++){ libis_radd_mul_rr(value,x[i],y[i]); }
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
 libis_rsum_abs_sub_rvec_rvec(value, n, x, y);
 @endcode
 @see libis_rset_zero(), libis_rsub_rr(), libis_radd_abs_r()
 @else
 @brief 差の絶対値の総和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsum_abs_sub_rvec_rvec(value, n, x, y);
 @endcode
 @see libis_rset_zero(), libis_rsub_rr(), libis_radd_abs_r()
 @endif
 */
void libis_rsum_abs_sub_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y)
{
  int i;
  rmulti *a=NULL;
  RAp(a,value);
  libis_rset_zero(value); // value=0
  for(i=0; i<n; i++){
    libis_rsub_rr(a,x[i],y[i]); // a=x[i]-y[i]
    libis_radd_abs_r(value,a); // value+=abs(x[i]-y[i])
  }
  RF(a);
}

/**
 @if en
 @brief Maximum entry.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmax_rvec(value, n, x);
 @endcode
 @see libis_rset_r(), libis_gt_rr()
 @else
 @brief 最大要素。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmax_rvec(value, n, x);
 @endcode
 @see libis_rset_r(), libis_gt_rr()
 @endif
 */
void libis_rmax_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  libis_rset_r(value,x[0]);      // value=x[0]
  for(i=1; i<n; i++){
    if(libis_gt_rr(x[i],value)){ // x[i]>value
      libis_rset_r(value,x[i]);  // value=x[i]
    }
  }
}

/**
 @if en
 @brief Maximum magnitude.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmax_abs_rvec(value, n, x);
 @endcode
 @see libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @else
 @brief 絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmax_abs_rvec(value, n, x);
 @endcode
 @see libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @endif
 */
void libis_rmax_abs_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  rmulti *a=NULL;
  RAp(a,value);
  libis_rabs_r(value,x[0]);   // value=abs(x[0])
  for(i=1; i<n; i++){
    libis_rabs_r(a,x[i]);     // a=abs(x[i])
    if(libis_gt_rr(a,value)){    // a>value
      libis_rset_r(value,a); // value=a
    }
  }
  RF(a);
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
 libis_rmax_abs_rvec_index(value, n, x, I);
 @endcode
 @see libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @else
 @brief 絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 最初の極値の添字（0 始まり）。不要なら NULL。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmax_abs_rvec_index(value, n, x, I);
 @endcode
 @see libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @endif
 */
void libis_rmax_abs_rvec_index(rmulti *value, int n, rmulti **x, int *I)
{
  int i;
  rmulti *a=NULL;
  RAp(a,value);
  libis_rabs_r(value,x[0]);       // value=abs(x[0])
  if(I!=NULL){ (*I)=0; }     // I=i
  for(i=1; i<n; i++){
    libis_rabs_r(a,x[i]);         // a=abs(x[i])
    if(libis_gt_rr(a,value)){        // a>value
      libis_rset_r(value,a);        // value=a
      if(I!=NULL){ (*I)=i; } // I=i
    }
  }
  RF(a);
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
 libis_rmax_abs_sub_rvec_rvec(value, n, x, y);
 @endcode
 @see libis_rsub_rr(), libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @else
 @brief 差の絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmax_abs_sub_rvec_rvec(value, n, x, y);
 @endcode
 @see libis_rsub_rr(), libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @endif
 */
void libis_rmax_abs_sub_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y)
{
  int i;
  rmulti *a=NULL;
  RAp(a,value);
  libis_rsub_rr(a,x[0],y[0]);   // a=x[0]-y[0]
  libis_rabs_r(value,a);       // value=abs(x[0]-y[0])
  for(i=1; i<n; i++){
    libis_rsub_rr(a,x[i],y[i]); // a=x[i]-y[i]
    libis_rabs_r(a,a);         // a=abs(x[i]-y[i])
    if(libis_gt_rr(a,value)){
      libis_rset_r(value,a);  // value=a
    }
  }
  RF(a);
}

/**
 @if en
 @brief Minimum entry.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmin_rvec(value, n, x);
 @endcode
 @see libis_rset_r(), libis_lt_rr()
 @else
 @brief 最小要素。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmin_rvec(value, n, x);
 @endcode
 @see libis_rset_r(), libis_lt_rr()
 @endif
 */
void libis_rmin_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  libis_rset_r(value,x[0]);      // value=x[0]
  for(i=1; i<n; i++){
    if(libis_lt_rr(x[i],value)){ // x[i]<value
      libis_rset_r(value,x[i]);  // value=x[i]
    }
  }
}

/**
 @if en
 @brief Minimum magnitude.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmin_abs_rvec(value, n, x);
 @endcode
 @see libis_rabs_r(), libis_lt_rr(), libis_rset_r()
 @else
 @brief 絶対値の最小値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmin_abs_rvec(value, n, x);
 @endcode
 @see libis_rabs_r(), libis_lt_rr(), libis_rset_r()
 @endif
 */
void libis_rmin_abs_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  rmulti *a=NULL;
  RAp(a,value);
  libis_rabs_r(value,x[0]);       // value=abs(x[0])
  for(i=1; i<n; i++){
    libis_rabs_r(a,x[i]);         // a=abs(x[i])
    if(libis_lt_rr(a,value)){     // a<value
      libis_rset_r(value,a);     // value=a
    }
  }
  RF(a);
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
 libis_rmin_abs_rvec_index(value, n, x, I);
 @endcode
 @see libis_rabs_r(), libis_lt_rr(), libis_rset_r()
 @else
 @brief 絶対値の最小値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 最初の極値の添字（0 始まり）。不要なら NULL。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmin_abs_rvec_index(value, n, x, I);
 @endcode
 @see libis_rabs_r(), libis_lt_rr(), libis_rset_r()
 @endif
 */
void libis_rmin_abs_rvec_index(rmulti *value, int n, rmulti **x, int *I)
{
  int i;
  rmulti *a=NULL;
  RAp(a,value);
  libis_rabs_r(value,x[0]);       // value=abs(x[0])
  if(I!=NULL){ (*I)=0; }     // I=i
  for(i=1; i<n; i++){
    libis_rabs_r(a,x[i]);         // a=abs(x[i])
    if(libis_lt_rr(a,value)){        // a<value
      libis_rset_r(value,a);     // value=a
      if(I!=NULL){ (*I)=i; } // I=i
    }
  }
  RF(a);
}

/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_rpow_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rpow_rr().
 @code{.c}
 libis_rvec_pow_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rpow_rr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_rpow_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rpow_rr() に従う。
 @code{.c}
 libis_rvec_pow_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rpow_rr()
 @endif
 */
void libis_rvec_pow_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y){ int i; for(i=0; i<n; i++){ libis_rpow_rr(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_rpow_rd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rpow_rd().
 @code{.c}
 libis_rvec_pow_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_rpow_rd()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_rpow_rd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rpow_rd() に従う。
 @code{.c}
 libis_rvec_pow_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_rpow_rd()
 @endif
 */
void libis_rvec_pow_rvec_dvec(int n, rmulti **z, rmulti **x, double  *y){ int i; for(i=0; i<n; i++){ libis_rpow_rd(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_rpow_dr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rpow_dr().
 @code{.c}
 libis_rvec_pow_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_rpow_dr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_rpow_dr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rpow_dr() に従う。
 @code{.c}
 libis_rvec_pow_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_rpow_dr()
 @endif
 */
void libis_rvec_pow_dvec_rvec(int n, rmulti **z, double  *x, rmulti **y){ int i; for(i=0; i<n; i++){ libis_rpow_dr(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_rpow_ri(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rpow_ri().
 @code{.c}
 libis_rvec_pow_rvec_iscalar(n, z, x, y);
 @endcode
 @see libis_rpow_ri()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_rpow_ri(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rpow_ri() に従う。
 @code{.c}
 libis_rvec_pow_rvec_iscalar(n, z, x, y);
 @endcode
 @see libis_rpow_ri()
 @endif
 */
void libis_rvec_pow_rvec_iscalar(int n, rmulti **z, rmulti **x, int     y){ int i; for(i=0; i<n; i++){ libis_rpow_ri(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_rpow_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rpow_rr().
 @code{.c}
 libis_rvec_pow_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rpow_rr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_rpow_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rpow_rr() に従う。
 @code{.c}
 libis_rvec_pow_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rpow_rr()
 @endif
 */
void libis_rvec_pow_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y){ int i; for(i=0; i<n; i++){ libis_rpow_rr(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_rpow_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rpow_rd().
 @code{.c}
 libis_rvec_pow_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_rpow_rd()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_rpow_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rpow_rd() に従う。
 @code{.c}
 libis_rvec_pow_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_rpow_rd()
 @endif
 */
void libis_rvec_pow_rvec_dscalar(int n, rmulti **z, rmulti **x, double  y){ int i; for(i=0; i<n; i++){ libis_rpow_rd(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_rpow_dr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rpow_dr().
 @code{.c}
 libis_rvec_pow_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rpow_dr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_rpow_dr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rpow_dr() に従う。
 @code{.c}
 libis_rvec_pow_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rpow_dr()
 @endif
 */
void libis_rvec_pow_dvec_rscalar(int n, rmulti **z, double  *x, rmulti *y){ int i; for(i=0; i<n; i++){ libis_rpow_dr(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_rpow_rr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rpow_rr().
 @code{.c}
 libis_rvec_pow_rscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rpow_rr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_rpow_rr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rpow_rr() に従う。
 @code{.c}
 libis_rvec_pow_rscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rpow_rr()
 @endif
 */
void libis_rvec_pow_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y){ int i; for(i=0; i<n; i++){ libis_rpow_rr(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_rpow_rd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rpow_rd().
 @code{.c}
 libis_rvec_pow_rscalar_dvec(n, z, x, y);
 @endcode
 @see libis_rpow_rd()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_rpow_rd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rpow_rd() に従う。
 @code{.c}
 libis_rvec_pow_rscalar_dvec(n, z, x, y);
 @endcode
 @see libis_rpow_rd()
 @endif
 */
void libis_rvec_pow_rscalar_dvec(int n, rmulti **z, rmulti *x, double  *y){ int i; for(i=0; i<n; i++){ libis_rpow_rd(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `libis_rpow_dr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rpow_dr().
 @code{.c}
 libis_rvec_pow_dscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rpow_dr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `libis_rpow_dr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rpow_dr() に従う。
 @code{.c}
 libis_rvec_pow_dscalar_rvec(n, z, x, y);
 @endcode
 @see libis_rpow_dr()
 @endif
 */
void libis_rvec_pow_dscalar_rvec(int n, rmulti **z, double  x, rmulti **y){ int i; for(i=0; i<n; i++){ libis_rpow_dr(z[i],x,y[i]); } }

/**
 @if en
 @brief Elementwise log2 of the magnitude.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rvec_log2_abs_rvec(n, y, x);
 @endcode
 @see libis_rabs_r(), libis_rlog2_r()
 @else
 @brief 要素別に絶対値の底 2 の対数を計算。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_log2_abs_rvec(n, y, x);
 @endcode
 @see libis_rabs_r(), libis_rlog2_r()
 @endif
 */
void libis_rvec_log2_abs_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  rmulti *a=NULL;
  RAP(a,y,n);
  for(i=0; i<n; i++){
    libis_rabs_r(a,x[i]);
    libis_rlog2_r(y[i],a);
  }
  RF(a);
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
 libis_rvec_normalize_rvec(n, y, x);
 @endcode
 @see libis_rnorm2_rvec(), libis_rinv_r(), libis_rvec_mul_rvec_rscalar()
 @else
 @brief ノルムの逆数を掛けて正規化。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_rvec_normalize_rvec(n, y, x);
 @endcode
 @see libis_rnorm2_rvec(), libis_rinv_r(), libis_rvec_mul_rvec_rscalar()
 @endif
 */
void libis_rvec_normalize_rvec(int n, rmulti **y, rmulti **x)
{
  rmulti *a=NULL;
  RAP(a,y,n);
  libis_rnorm2_rvec(a,n,x);   // a=sqrt(x'*x)
  libis_rinv_r(a,a);           // a=1/sqrt(x'*x)
  libis_rvec_mul_rvec_rscalar(n,y,x,a); // y=x/sqrt(x'*x)
  RF(a);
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
 libis_rvec_normalize_sgn_rvec(n, y, x);
 @endcode
 @see libis_rmax_abs_rvec_index(), libis_rnorm2_rvec(), libis_rinv_r(), libis_ris_negative(), libis_rneg_r()
 @else
 @brief 単位ノルムに正規化し、絶対値最大の最初の要素が正の実数になるように調整。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_rvec_normalize_sgn_rvec(n, y, x);
 @endcode
 @see libis_rmax_abs_rvec_index(), libis_rnorm2_rvec(), libis_rinv_r(), libis_ris_negative(), libis_rneg_r()
 @endif
 */
void libis_rvec_normalize_sgn_rvec(int n, rmulti **y, rmulti **x)
{
  int k=-1;
  rmulti *a=NULL;
  RAP(a,y,n);
  libis_rmax_abs_rvec_index(a,n,x,&k);        // a=abs(x[k])
  libis_rnorm2_rvec(a,n,x);                   // a=sqrt(x'*x)
  libis_rinv_r(a,a);                           // a=1/a
  if(libis_ris_negative(x[k])){ libis_rneg_r(a,a); } // a=-a
  libis_rvec_mul_rvec_rscalar(n,y,x,a);                 // y=a*x
  RF(a);
}

/**
 @if en
 @brief Remove the projection onto a unit vector.
 @param[in] n Positive element count.
 @param[in,out] y Initial data and updated result.
 @param[in] x Unit vector defining the direction to remove.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rvec_orthogonalize(n, y, x);
 @endcode
 @see libis_rinnprod_rvec_rvec(), libis_rvec_sub_mul_rvec_rscalar()
 @else
 @brief 単位ベクトル方向の射影を除去。
 @param[in] n 正の要素数。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 取り除く方向の単位ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rvec_orthogonalize(n, y, x);
 @endcode
 @see libis_rinnprod_rvec_rvec(), libis_rvec_sub_mul_rvec_rscalar()
 @endif
 */
void libis_rvec_orthogonalize(int n, rmulti **y, rmulti **x)
{
  rmulti *a=NULL;
  RAP(a,y,n);
  libis_rinnprod_rvec_rvec(a,n,x,y);    // a=x'*y
  libis_rvec_sub_mul_rvec_rscalar(n,y,x,a);  // y-=x*a
  RF(a);
}

/**
 @if en
 @brief Euclidean norm.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rnorm2_rvec(value, n, x);
 @endcode
 @see libis_rsum_pow2_abs_rvec(), libis_rsqrt_r()
 @else
 @brief ユークリッドノルム。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rnorm2_rvec(value, n, x);
 @endcode
 @see libis_rsum_pow2_abs_rvec(), libis_rsqrt_r()
 @endif
 */
void libis_rnorm2_rvec(rmulti *value, int n, rmulti **x)
{
  libis_rsum_pow2_abs_rvec(value,n,x); // value=sum(x.^2)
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
 libis_raverage_rvec(value, n, x);
 @endcode
 @see libis_rsum_rvec(), libis_rdiv_rd()
 @else
 @brief 算術平均（総和を n で除算）。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_raverage_rvec(value, n, x);
 @endcode
 @see libis_rsum_rvec(), libis_rdiv_rd()
 @endif
 */
void libis_raverage_rvec(rmulti *value, int n, rmulti **x)
{
  libis_rsum_rvec(value,n,x);
  libis_rdiv_rd(value,value,n);
}

/**
 @if en
 @brief Maximum ratio of magnitudes.
 @param[out] value Result storage for value.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[in] y Denominators. Use nonzero entries to avoid division by zero.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rmax_div_abs_rvec_rvec(value, n, x, y);
 @endcode
 @see libis_rdiv_rr(), libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @else
 @brief 絶対値の比の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[in] y 分母。ゼロ除算を避けるには各要素を非零にする。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rmax_div_abs_rvec_rvec(value, n, x, y);
 @endcode
 @see libis_rdiv_rr(), libis_rabs_r(), libis_gt_rr(), libis_rset_r()
 @endif
 */
void libis_rmax_div_abs_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y)
{
  int i=0;
  rmulti *a=NULL;
  RAp(a,value);
  libis_rdiv_rr(a,x[i],y[i]);   // a=x[0]/y[0]
  libis_rabs_r(value,a);       // value=abs(x[0]/y[0])
  for(i=1; i<n; i++){
    libis_rdiv_rr(a,x[i],y[i]); // a=x[i]/y[i]
    libis_rabs_r(a,a);         // a=abs(x[i]/y[i])
    if(libis_gt_rr(a,value)){
      libis_rset_r(value,a);     // value=a
    }
  }
  RF(a);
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
 libis_rdcos_rvec_rvec(value, n, x, y);
 @endcode
 @see libis_rnorm2_rvec(), libis_rmul_rr(), libis_rinnprod_rvec_rvec(), libis_rdiv_rr()
 @else
 @brief 方向余弦。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_rdcos_rvec_rvec(value, n, x, y);
 @endcode
 @see libis_rnorm2_rvec(), libis_rmul_rr(), libis_rinnprod_rvec_rvec(), libis_rdiv_rr()
 @endif
 */
void libis_rdcos_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y)
{
  rmulti *a=NULL,*b=NULL;
  RAp(a,value); RAp(b,value);
  libis_rnorm2_rvec(a,n,x); // a=sqrt(x'*x)
  libis_rnorm2_rvec(b,n,y); // b=sqrt(y'*y)
  libis_rmul_rr(a,a,b);       // a=sqrt(x'*x)*sqrt(y'*y)
  libis_rinnprod_rvec_rvec(b,n,x,y); // b=x'*y
  libis_rdiv_rr(value,b,a);   // value=(x'*y)/sqrt(x'*x)/sqrt(y'*y)
  RF(a); RF(b);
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
 libis_rdcos_abs_rvec_rvec(value, n, x, y);
 @endcode
 @see libis_rdcos_rvec_rvec(), libis_rabs_r()
 @else
 @brief 方向余弦の絶対値。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_rdcos_abs_rvec_rvec(value, n, x, y);
 @endcode
 @see libis_rdcos_rvec_rvec(), libis_rabs_r()
 @endif
 */
void libis_rdcos_abs_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y)
{
  libis_rdcos_rvec_rvec(value,n,x,y);
  libis_rabs_r(value,value);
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
 libis_rangle_rvec_rvec(theta, n, x, y);
 @endcode
 @see libis_rdcos_abs_rvec_rvec(), libis_gt_rd(), libis_rset_d(), libis_racos_r()
 @else
 @brief 正規化内積の絶対値から求める角度。0 から π/2 ラジアン。
 @param[out] theta 結果 theta の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_rangle_rvec_rvec(theta, n, x, y);
 @endcode
 @see libis_rdcos_abs_rvec_rvec(), libis_gt_rd(), libis_rset_d(), libis_racos_r()
 @endif
 */
void libis_rangle_rvec_rvec(rmulti *theta, int n, rmulti **x, rmulti **y)
{
  rmulti *a=NULL;
  RAp(a,theta);
  libis_rdcos_abs_rvec_rvec(a,n,x,y); // a=abs(x'*y)/sqrt(x'*x)/sqrt(y'*y)
  if(libis_gt_rd(a,1)){ libis_rset_d(a,1); }
  libis_racos_r(theta,a);         // theta=acos(dcos)
  RF(a);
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
 libis_rdeg_angle_rvec_rvec(theta, n, x, y);
 @endcode
 @see libis_rangle_rvec_rvec(), libis_rmul_rd()
 @else
 @brief 正規化内積の絶対値から求める角度。0 から 90 度。
 @param[out] theta 結果 theta の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_rdeg_angle_rvec_rvec(theta, n, x, y);
 @endcode
 @see libis_rangle_rvec_rvec(), libis_rmul_rd()
 @endif
 */
void libis_rdeg_angle_rvec_rvec(rmulti *theta, int n, rmulti **x, rmulti **y)
{
  rmulti *pi=libis_rallocate_prec(libis_rget_prec(theta));
  libis_rangle_rvec_rvec(theta,n,x,y);
  mpfr_const_pi(pi,libis_get_round_mode());
  libis_rmul_rd(theta,theta,180);
  libis_rdiv_rr(theta,theta,pi);
  libis_rmfree(pi);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rmax2_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmax2_rr().
 @code{.c}
 libis_rvec_max2_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rmax2_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_rmax2_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmax2_rr() に従う。
 @code{.c}
 libis_rvec_max2_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rmax2_rr()
 @endif
 */
void libis_rvec_max2_rvec_rvec   (int n, rmulti **z, rmulti **x, rmulti **y){ int i; for(i=0; i<n; i++){ libis_rmax2_rr(z[i],x[i],y[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rmax2_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmax2_rr().
 @code{.c}
 libis_rvec_max2_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rmax2_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_rmax2_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmax2_rr() に従う。
 @code{.c}
 libis_rvec_max2_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rmax2_rr()
 @endif
 */
void libis_rvec_max2_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti  *y){ int i; for(i=0; i<n; i++){ libis_rmax2_rr(z[i],x[i],y); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rmin2_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmin2_rr().
 @code{.c}
 libis_rvec_min2_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rmin2_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_rmin2_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmin2_rr() に従う。
 @code{.c}
 libis_rvec_min2_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_rmin2_rr()
 @endif
 */
void libis_rvec_min2_rvec_rvec   (int n, rmulti **z, rmulti **x, rmulti **y){ int i; for(i=0; i<n; i++){ libis_rmin2_rr(z[i],x[i],y[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_rmin2_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rmin2_rr().
 @code{.c}
 libis_rvec_min2_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rmin2_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_rmin2_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rmin2_rr() に従う。
 @code{.c}
 libis_rvec_min2_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_rmin2_rr()
 @endif
 */
void libis_rvec_min2_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti  *y){ int i; for(i=0; i<n; i++){ libis_rmin2_rr(z[i],x[i],y); }}

/** @} */


////////////////////////////////////////////////////////////////////////

/** @name rmulti型の値の比較に関する関数 */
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
 int result = libis_rvec_cmp(n, x, m, y);
 @endcode
 @see libis_cmp_rr()
 @else
 @brief 格納順に要素を比較。
 @param[in] n x の長さ。
 @param[in] x 入力 x。
 @param[in] m y の長さ。
 @param[in] y 入力 y。
 @return 最初の非零の比較結果。共通範囲が等しければ n が m より小さい、等しい、大きい順に −1、0、1。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_cmp(n, x, m, y);
 @endcode
 @see libis_cmp_rr()
 @endif
 */
int libis_rvec_cmp(int n, rmulti **x, int m, rmulti **y)
{
  int i,value;
  for(i=0; i<MIN2(n,m); i++){
    value=libis_cmp_rr(x[i],y[i]);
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
 int result = libis_rvec_eq(n, x, y);
 @endcode
 @see libis_eq_rr()
 @else
 @brief 全要素対で `==` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_eq(n, x, y);
 @endcode
 @see libis_eq_rr()
 @endif
 */
int libis_rvec_eq(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_eq_rr(x[i],y[i])){ return 0; } }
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
 int result = libis_rvec_gt(n, x, y);
 @endcode
 @see libis_gt_rr()
 @else
 @brief 全要素対で `>` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_gt(n, x, y);
 @endcode
 @see libis_gt_rr()
 @endif
 */
int libis_rvec_gt(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_gt_rr(x[i],y[i])){ return 0; } }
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
 int result = libis_rvec_ge(n, x, y);
 @endcode
 @see libis_ge_rr()
 @else
 @brief 全要素対で `>=` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_ge(n, x, y);
 @endcode
 @see libis_ge_rr()
 @endif
 */
int libis_rvec_ge(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_ge_rr(x[i],y[i])){ return 0; } }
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
 int result = libis_rvec_lt(n, x, y);
 @endcode
 @see libis_lt_rr()
 @else
 @brief 全要素対で `<` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_lt(n, x, y);
 @endcode
 @see libis_lt_rr()
 @endif
 */
int libis_rvec_lt(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_lt_rr(x[i],y[i])){ return 0; } }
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
 int result = libis_rvec_le(n, x, y);
 @endcode
 @see libis_le_rr()
 @else
 @brief 全要素対で `<=` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_le(n, x, y);
 @endcode
 @see libis_le_rr()
 @endif
 */
int libis_rvec_le(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_le_rr(x[i],y[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Check `x[i] == y` for every i against the same double scalar.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_eq_d2(n, x, y);
 @endcode
 @see libis_eq_rd()
 @else
 @brief 全要素について倍精度スカラー y との比較 `x[i] == y` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_eq_d2(n, x, y);
 @endcode
 @see libis_eq_rd()
 @endif
 */
int libis_rvec_eq_d2(int n, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_eq_rd(x[i],y)){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Check `x[i] > y` for every i against the same double scalar.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_gt_d2(n, x, y);
 @endcode
 @see libis_gt_rd()
 @else
 @brief 全要素について倍精度スカラー y との比較 `x[i] > y` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_gt_d2(n, x, y);
 @endcode
 @see libis_gt_rd()
 @endif
 */
int libis_rvec_gt_d2(int n, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_gt_rd(x[i],y)){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Check `x[i] >= y` for every i against the same double scalar.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_ge_d2(n, x, y);
 @endcode
 @see libis_ge_rd()
 @else
 @brief 全要素について倍精度スカラー y との比較 `x[i] >= y` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_ge_d2(n, x, y);
 @endcode
 @see libis_ge_rd()
 @endif
 */
int libis_rvec_ge_d2(int n, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_ge_rd(x[i],y)){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Check `x[i] < y` for every i against the same double scalar.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_lt_d2(n, x, y);
 @endcode
 @see libis_lt_rd()
 @else
 @brief 全要素について倍精度スカラー y との比較 `x[i] < y` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_lt_d2(n, x, y);
 @endcode
 @see libis_lt_rd()
 @endif
 */
int libis_rvec_lt_d2(int n, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_lt_rd(x[i],y)){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Check `x[i] <= y` for every i against the same double scalar.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if all comparisons hold (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rvec_le_d2(n, x, y);
 @endcode
 @see libis_le_rd()
 @else
 @brief 全要素について倍精度スカラー y との比較 `x[i] <= y` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素で成立すれば 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rvec_le_d2(n, x, y);
 @endcode
 @see libis_le_rd()
 @endif
 */
int libis_rvec_le_d2(int n, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ if(!libis_le_rd(x[i],y)){ return 0; } }
  return 1;
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_ris_nan(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ris_nan().
 @code{.c}
 libis_isnan_rvec(n, y, x);
 @endcode
 @see libis_ris_nan()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_ris_nan(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ris_nan() に従う。
 @code{.c}
 libis_isnan_rvec(n, y, x);
 @endcode
 @see libis_ris_nan()
 @endif
 */
void libis_isnan_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_ris_nan(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_ris_inf(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ris_inf().
 @code{.c}
 libis_isinf_rvec(n, y, x);
 @endcode
 @see libis_ris_inf()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_ris_inf(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ris_inf() に従う。
 @code{.c}
 libis_isinf_rvec(n, y, x);
 @endcode
 @see libis_ris_inf()
 @endif
 */
void libis_isinf_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_ris_inf(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_ris_finite(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ris_finite().
 @code{.c}
 libis_isfinite_rvec(n, y, x);
 @endcode
 @see libis_ris_finite()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_ris_finite(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ris_finite() に従う。
 @code{.c}
 libis_isfinite_rvec(n, y, x);
 @endcode
 @see libis_ris_finite()
 @endif
 */
void libis_isfinite_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_ris_finite(x[i]); }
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
 libis_isnumber_rvec(n, y, x);
 @endcode
 @see libis_isfinite_rvec()
 @else
 @brief 要素ごとの数値判定を格納。
 @param[in] n 寸法 n。
 @param[out] y 有限値のマスク（有限なら 1、それ以外は 0）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_isnumber_rvec(n, y, x);
 @endcode
 @see libis_isfinite_rvec()
 @endif
 */
void libis_isnumber_rvec(int n, int *y, rmulti **x)
{
  libis_isfinite_rvec(n, y, x);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_ris_zero(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ris_zero().
 @code{.c}
 libis_iszero_rvec(n, y, x);
 @endcode
 @see libis_ris_zero()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_ris_zero(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ris_zero() に従う。
 @code{.c}
 libis_iszero_rvec(n, y, x);
 @endcode
 @see libis_ris_zero()
 @endif
 */
void libis_iszero_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_ris_zero(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_ris_positive(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ris_positive().
 @code{.c}
 libis_ispositive_rvec(n, y, x);
 @endcode
 @see libis_ris_positive()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_ris_positive(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ris_positive() に従う。
 @code{.c}
 libis_ispositive_rvec(n, y, x);
 @endcode
 @see libis_ris_positive()
 @endif
 */
void libis_ispositive_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_ris_positive(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_ris_negative(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ris_negative().
 @code{.c}
 libis_isnegative_rvec(n, y, x);
 @endcode
 @see libis_ris_negative()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_ris_negative(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ris_negative() に従う。
 @code{.c}
 libis_isnegative_rvec(n, y, x);
 @endcode
 @see libis_ris_negative()
 @endif
 */
void libis_isnegative_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_ris_negative(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_ris_integer(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ris_integer().
 @code{.c}
 libis_isinteger_rvec(n, y, x);
 @endcode
 @see libis_ris_integer()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_ris_integer(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ris_integer() に従う。
 @code{.c}
 libis_isinteger_rvec(n, y, x);
 @endcode
 @see libis_ris_integer()
 @endif
 */
void libis_isinteger_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_ris_integer(x[i]); }
  return;
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name 比較関数 */
/** @{ */

/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_rr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_eq_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_rr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_eq_rr()
 @endif
 */
void libis_eq_rvec_rvec(int n, int *z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_rr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_rd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_eq_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_rd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_rd() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_eq_rd()
 @endif
 */
void libis_eq_rvec_dvec(int n, int *z, rmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_rd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_dr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_eq_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_dr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_dr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_eq_dr()
 @endif
 */
void libis_eq_dvec_rvec(int n, int *z, double   *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_dr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_rz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_eq_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_rz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_rz() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_eq_rz()
 @endif
 */
void libis_eq_rvec_zvec(int n, int *z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_rz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_zr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_eq_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_zr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_zr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_eq_zr()
 @endif
 */
void libis_eq_zvec_rvec(int n, int *z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_zr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_rr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_ne_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_rr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_ne_rr()
 @endif
 */
void libis_ne_rvec_rvec(int n, int *z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_rr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_rd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_ne_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_rd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_rd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_ne_rd()
 @endif
 */
void libis_ne_rvec_dvec(int n, int *z, rmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_rd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_dr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_ne_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_dr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_dr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_ne_dr()
 @endif
 */
void libis_ne_dvec_rvec(int n, int *z, double   *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_dr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_rz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_ne_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_rz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_rz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_ne_rz()
 @endif
 */
void libis_ne_rvec_zvec(int n, int *z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_rz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_zr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_ne_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_zr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_zr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_ne_zr()
 @endif
 */
void libis_ne_zvec_rvec(int n, int *z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_zr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_rr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_gt_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_rr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_gt_rr()
 @endif
 */
void libis_gt_rvec_rvec(int n, int *z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_rr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_rd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_gt_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_rd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_rd() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_gt_rd()
 @endif
 */
void libis_gt_rvec_dvec(int n, int *z, rmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_rd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_dr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_gt_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_dr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_dr() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_gt_dr()
 @endif
 */
void libis_gt_dvec_rvec(int n, int *z, double   *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_dr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_rz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_gt_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_rz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_rz() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_gt_rz()
 @endif
 */
void libis_gt_rvec_zvec(int n, int *z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_rz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_zr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_gt_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_zr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_zr() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_gt_zr()
 @endif
 */
void libis_gt_zvec_rvec(int n, int *z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_zr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_rr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_ge_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_rr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_ge_rr()
 @endif
 */
void libis_ge_rvec_rvec(int n, int *z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_rr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_rd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_ge_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_rd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_rd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_ge_rd()
 @endif
 */
void libis_ge_rvec_dvec(int n, int *z, rmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_rd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_dr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_ge_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_dr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_dr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_ge_dr()
 @endif
 */
void libis_ge_dvec_rvec(int n, int *z, double   *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_dr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_rz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_ge_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_rz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_rz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_ge_rz()
 @endif
 */
void libis_ge_rvec_zvec(int n, int *z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_rz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_zr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_ge_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_zr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_zr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_ge_zr()
 @endif
 */
void libis_ge_zvec_rvec(int n, int *z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_zr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_rr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_lt_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_rr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_lt_rr()
 @endif
 */
void libis_lt_rvec_rvec(int n, int *z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_rr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_rd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_lt_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_rd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_rd() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_lt_rd()
 @endif
 */
void libis_lt_rvec_dvec(int n, int *z, rmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_rd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_dr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_lt_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_dr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_dr() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_lt_dr()
 @endif
 */
void libis_lt_dvec_rvec(int n, int *z, double   *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_dr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_rz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_lt_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_rz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_rz() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_lt_rz()
 @endif
 */
void libis_lt_rvec_zvec(int n, int *z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_rz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_zr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_lt_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_zr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_zr() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_lt_zr()
 @endif
 */
void libis_lt_zvec_rvec(int n, int *z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_zr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_rr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_le_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_rr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_rvec_rvec(n, z, x, y);
 @endcode
 @see libis_le_rr()
 @endif
 */
void libis_le_rvec_rvec(int n, int *z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_rr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_rd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_le_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_rd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_rd() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_rvec_dvec(n, z, x, y);
 @endcode
 @see libis_le_rd()
 @endif
 */
void libis_le_rvec_dvec(int n, int *z, rmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_rd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_dr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_le_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_dr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_dr() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_dvec_rvec(n, z, x, y);
 @endcode
 @see libis_le_dr()
 @endif
 */
void libis_le_dvec_rvec(int n, int *z, double   *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_dr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_rz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_le_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_rz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_rz() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_rvec_zvec(n, z, x, y);
 @endcode
 @see libis_le_rz()
 @endif
 */
void libis_le_rvec_zvec(int n, int *z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_rz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_zr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_le_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_zr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_zr() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_zvec_rvec(n, z, x, y);
 @endcode
 @see libis_le_zr()
 @endif
 */
void libis_le_zvec_rvec(int n, int *z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_zr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_rr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_eq_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_rr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_eq_rr()
 @endif
 */
void libis_eq_rvec_rscalar(int n, int *z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_rr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_rd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_eq_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_rd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_rd() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_eq_rd()
 @endif
 */
void libis_eq_rvec_dscalar(int n, int *z, rmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_rd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_dr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_eq_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_dr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_dr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_eq_dr()
 @endif
 */
void libis_eq_dvec_rscalar(int n, int *z, double   *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_dr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_rz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_eq_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_rz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_rz() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_eq_rz()
 @endif
 */
void libis_eq_rvec_zscalar(int n, int *z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_rz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_zr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_eq_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_zr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_zr() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_eq_zr()
 @endif
 */
void libis_eq_zvec_rscalar(int n, int *z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_zr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_rr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ne_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_rr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ne_rr()
 @endif
 */
void libis_ne_rvec_rscalar(int n, int *z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_rr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_rd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ne_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_rd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_rd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ne_rd()
 @endif
 */
void libis_ne_rvec_dscalar(int n, int *z, rmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_rd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_dr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ne_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_dr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_dr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ne_dr()
 @endif
 */
void libis_ne_dvec_rscalar(int n, int *z, double   *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_dr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_rz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ne_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_rz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_rz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ne_rz()
 @endif
 */
void libis_ne_rvec_zscalar(int n, int *z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_rz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_zr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ne_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_zr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_zr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ne_zr()
 @endif
 */
void libis_ne_zvec_rscalar(int n, int *z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_zr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_rr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_gt_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_rr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_gt_rr()
 @endif
 */
void libis_gt_rvec_rscalar(int n, int *z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_rr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_rd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_gt_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_rd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_rd() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_gt_rd()
 @endif
 */
void libis_gt_rvec_dscalar(int n, int *z, rmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_rd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_dr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_gt_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_dr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_dr() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_gt_dr()
 @endif
 */
void libis_gt_dvec_rscalar(int n, int *z, double   *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_dr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_rz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_gt_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_rz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_rz() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_gt_rz()
 @endif
 */
void libis_gt_rvec_zscalar(int n, int *z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_rz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_zr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_gt_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_zr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_zr() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_gt_zr()
 @endif
 */
void libis_gt_zvec_rscalar(int n, int *z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_zr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_rr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ge_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_rr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ge_rr()
 @endif
 */
void libis_ge_rvec_rscalar(int n, int *z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_rr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_rd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ge_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_rd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_rd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ge_rd()
 @endif
 */
void libis_ge_rvec_dscalar(int n, int *z, rmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_rd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_dr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ge_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_dr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_dr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ge_dr()
 @endif
 */
void libis_ge_dvec_rscalar(int n, int *z, double   *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_dr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_rz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ge_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_rz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_rz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ge_rz()
 @endif
 */
void libis_ge_rvec_zscalar(int n, int *z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_rz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_zr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ge_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_zr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_zr() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_ge_zr()
 @endif
 */
void libis_ge_zvec_rscalar(int n, int *z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_zr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_rr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_lt_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_rr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_lt_rr()
 @endif
 */
void libis_lt_rvec_rscalar(int n, int *z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_rr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_rd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_lt_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_rd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_rd() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_lt_rd()
 @endif
 */
void libis_lt_rvec_dscalar(int n, int *z, rmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_rd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_dr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_lt_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_dr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_dr() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_lt_dr()
 @endif
 */
void libis_lt_dvec_rscalar(int n, int *z, double   *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_dr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_rz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_lt_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_rz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_rz() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_lt_rz()
 @endif
 */
void libis_lt_rvec_zscalar(int n, int *z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_rz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_zr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_lt_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_zr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_zr() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_lt_zr()
 @endif
 */
void libis_lt_zvec_rscalar(int n, int *z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_zr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_rr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_le_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_rr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_rr() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_rvec_rscalar(n, z, x, y);
 @endcode
 @see libis_le_rr()
 @endif
 */
void libis_le_rvec_rscalar(int n, int *z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_rr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_rd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_le_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_rd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_rd() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_rvec_dscalar(n, z, x, y);
 @endcode
 @see libis_le_rd()
 @endif
 */
void libis_le_rvec_dscalar(int n, int *z, rmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_rd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_dr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_le_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_dr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_dr() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_dvec_rscalar(n, z, x, y);
 @endcode
 @see libis_le_dr()
 @endif
 */
void libis_le_dvec_rscalar(int n, int *z, double   *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_dr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_rz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_le_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_rz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_rz() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_rvec_zscalar(n, z, x, y);
 @endcode
 @see libis_le_rz()
 @endif
 */
void libis_le_rvec_zscalar(int n, int *z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_rz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_zr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_le_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_zr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_zr() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_zvec_rscalar(n, z, x, y);
 @endcode
 @see libis_le_zr()
 @endif
 */
void libis_le_zvec_rscalar(int n, int *z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_zr(x[i],y); }}



/** @} */

////////////////////////////////////////////////////////////////////////

/** @name */
/** @{ */

/** @} */

////////////////////////////////////////////////////////////////////////


//EOF
