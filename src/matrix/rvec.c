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

#define FR(F) func_retain(F)
#define RAp(X,Y)   ((X)=rallocate_prec(rget_prec(Y)))
#define RAP(X,Y,N) ((X)=rallocate_prec(rvec_get_prec_max(N,Y)))
#define RF(X)      ((X)=rmfree(X))
#define RVAp(X,Y,N){ X=rvec_allocate_prec(N,rvec_get_prec_max(N,Y)); }
#define RVF(X,N)   { X=rvec_free(N,X); }

#define FILE_NAME_LENGTH_MAX 100000

/////////////////////////////////////////////////////

/** @name rmulti型のベクトルの初期化に関する関数 */
/** @{ */

/**
 @if en
 @brief Allocate n real pointers and their NaN values at default precision.
 @param[in] n Number of elements.
 @return Owned storage for positive dimensions. Release with rvec_free() using the same dimensions.
 Use positive sizes fitting int. Allocation failure invokes LIBIS_FAIL. No rounding.
 @see MPFR mpfr_init2 and samples/c/solve.c.
 @else
 @brief  rmulti型のベクトルの新規生成.
 @param[in] n 要素数。
 @return 既定精度の NaN を n 個持つ領域。同じ寸法で rvec_free() を呼ぶ。
 要素数は int に収まる正値。確保失敗は LIBIS_FAIL。丸めなし。MPFR の mpfr_init2 と samples/c/solve.c 参照。
 @endif
 */
rmulti **rvec_allocate(int n)
{
  rmulti **x=libis_try_reals(n,mpfr_get_default_prec(),NULL);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate element storage.
 @param[in] n Dimension n.
 @param[in] prec Valid significand precision in bits.
 @return Owned storage. Check for NULL and release with rvec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Failure path: LIBIS_FAIL. Return expressions include `x`.
 @details The precision of each allocated entry is prec bits.
 @code{.c}
 rmulti ** result = rvec_allocate_prec(n, prec);
 @endcode
 @see rvec.c
 @else
 @brief 要素領域を確保。
 @param[in] n 寸法 n。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 呼出側所有。NULL を確認し、rvec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `x`。
 @details 各要素の確保時の精度は prec ビット。
 @code{.c}
 rmulti ** result = rvec_allocate_prec(n, prec);
 @endcode
 @see rvec.c
 @endif
 */
rmulti **rvec_allocate_prec(int n, int prec)
{
  rmulti **x=libis_try_reals(n,prec,NULL);
  if(n && !x) LIBIS_FAIL();
  return x;
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Dimension n.
 @param[in] y Input y.
 @return Owned storage. Check for NULL and release with rvec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Precision comes from prec, the cloned entries or the allocation default as applicable. Failure path: LIBIS_FAIL. Return expressions include `x`.
 @code{.c}
 rmulti ** result = rvec_allocate_clone_rvec(n, y);
 @endcode
 @see mpfr_get_default_prec()
 @else
 @brief 独立した複製を確保。
 @param[in] n 寸法 n。
 @param[in] y 入力 y。
 @return 呼出側所有。NULL を確認し、rvec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 精度は指定値、複製元の要素、または確保時の既定値に従う。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `x`。
 @code{.c}
 rmulti ** result = rvec_allocate_clone_rvec(n, y);
 @endcode
 @see mpfr_get_default_prec()
 @endif
 */
rmulti **rvec_allocate_clone_rvec(int n, rmulti **y)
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
 @see rmfree(), MPFR mpfr_clear and samples/c/solve.c.
 @else
 @brief   rmulti型のベクトルの終了処理.
 @param[in] n 要素数。
 @param[in] x 確保時の領域または NULL。寸法は確保時と同じ値を使う。
 @return NULL。全ての別名も無効になる。丸めなし。MPFR の mpfr_clear と samples/c/solve.c 参照。
 @endif
 */
rmulti **rvec_free(int n, rmulti **x)
{
  int i;
  if(x==NULL){ return NULL; }
  for(i=0; i<n; i++){ x[i]=rmfree(x[i]); }
  free(x);
  x=NULL;
  return x;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rround(x[i],prec)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] x Initial value and updated result.
 @param[in] prec New precision in bits.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rround().
 @code{.c}
 rvec_round_rvec(n, x, prec);
 @endcode
 @see rround()
 @else
 @brief `0 <= i < n` の各添字で `rround(x[i],prec)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] x 初期値と更新結果。
 @param[in] prec 変更後の精度（ビット）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rround() に従う。
 @code{.c}
 rvec_round_rvec(n, x, prec);
 @endcode
 @see rround()
 @endif
 */
void rvec_round_rvec(int n, rmulti **x, int prec)
{
  int i;
  for(i=0; i<n; i++){ rround(x[i],prec); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rclone_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rclone_r().
 @code{.c}
 rvec_clone_rvec(n, y, x);
 @endcode
 @see rclone_r()
 @else
 @brief `0 <= i < n` の各添字で `rclone_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rclone_r() に従う。
 @code{.c}
 rvec_clone_rvec(n, y, x);
 @endcode
 @see rclone_r()
 @endif
 */
void rvec_clone_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rclone_r(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rclone_r(y[i],x[I[i]])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] I Valid zero-based indices.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rclone_r().
 @code{.c}
 rvec_clone_rvec_index(n, y, x, I);
 @endcode
 @see rclone_r()
 @else
 @brief `0 <= i < n` の各添字で `rclone_r(y[i],x[I[i]])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] I 範囲内の添字列（0 始まり）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rclone_r() に従う。
 @code{.c}
 rvec_clone_rvec_index(n, y, x, I);
 @endcode
 @see rclone_r()
 @endif
 */
void rvec_clone_rvec_index(int n, rmulti **y, rmulti **x, int *I)
{
  int i;
  for(i=0; i<n; i++){ rclone_r(y[i],x[I[i]]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rclone_r(y[I[i]],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] I Valid zero-based indices.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rclone_r().
 @code{.c}
 rvec_index_clone_rvec(n, y, x, I);
 @endcode
 @see rclone_r()
 @else
 @brief `0 <= i < n` の各添字で `rclone_r(y[I[i]],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] I 範囲内の添字列（0 始まり）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rclone_r() に従う。
 @code{.c}
 rvec_index_clone_rvec(n, y, x, I);
 @endcode
 @see rclone_r()
 @endif
 */
void rvec_index_clone_rvec(int n, rmulti **y, rmulti **x, int *I)
{
  int i;
  for(i=0; i<n; i++){ rclone_r(y[I[i]],x[i]); }
}

/**
 @if en
 @brief Exchange. For `0 <= i < n`, evaluate `rswap(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] x Initial value and updated result.
 @param[in,out] y Initial value and updated result.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rswap().
 @code{.c}
 rvec_swap(n, x, y);
 @endcode
 @see rswap()
 @else
 @brief 交換。`0 <= i < n` の各添字で `rswap(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] x 初期値と更新結果。
 @param[in,out] y 初期値と更新結果。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rswap() に従う。
 @code{.c}
 rvec_swap(n, x, y);
 @endcode
 @see rswap()
 @endif
 */
void rvec_swap(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rswap(x[i],y[i]); }
}

/** @} */

/////////////////////////////////////////////////////

/** @name rmulti型のベクトルのメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=rget_prec(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rget_prec().
 @code{.c}
 rvec_get_prec(n, p, x);
 @endcode
 @see rget_prec()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=rget_prec(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rget_prec() に従う。
 @code{.c}
 rvec_get_prec(n, p, x);
 @endcode
 @see rget_prec()
 @endif
 */
void rvec_get_prec(int n, int *p, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ p[i]=rget_prec(x[i]); }
}

/**
 @if en
 @brief Largest significand precision in bits.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Largest significand precision in bits (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `value`.
 @code{.c}
 int result = rvec_get_prec_max(n, x);
 @endcode
 @see rget_prec()
 @else
 @brief 仮数精度の最大値（ビット）。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 仮数精度の最大値（ビット）（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `value`。
 @code{.c}
 int result = rvec_get_prec_max(n, x);
 @endcode
 @see rget_prec()
 @endif
 */
int rvec_get_prec_max(int n, rmulti **x)
{
  int value,p,i=0;
  value=rget_prec(x[i]);
  for(i=1; i<n; i++){
    p=rget_prec(x[i]);
    if(p>=value){ value=p; }
  }
  return value;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=rget_exp(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rget_exp().
 @code{.c}
 rvec_get_exp(n, p, x);
 @endcode
 @see rget_exp()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=rget_exp(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rget_exp() に従う。
 @code{.c}
 rvec_get_exp(n, p, x);
 @endcode
 @see rget_exp()
 @endif
 */
void rvec_get_exp(int n, int *p, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ p[i]=rget_exp(x[i]); }
}

/**
 @if en
 @brief Largest element exponent.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Largest element exponent (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `value`.
 @code{.c}
 int result = rvec_get_exp_max(n, x);
 @endcode
 @see rget_exp()
 @else
 @brief 要素の指数の最大値。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 要素の指数の最大値（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `value`。
 @code{.c}
 int result = rvec_get_exp_max(n, x);
 @endcode
 @see rget_exp()
 @endif
 */
int rvec_get_exp_max(int n, rmulti **x)
{
  int value,p,i=0;
  value=rget_exp(x[i]);
  for(i=1; i<n; i++){
    p=rget_exp(x[i]);
    if(p>=value){ value=p; }
  }
  return value;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=rget_sgn(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rget_sgn().
 @code{.c}
 rvec_get_sgn(n, p, x);
 @endcode
 @see rget_sgn()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=rget_sgn(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rget_sgn() に従う。
 @code{.c}
 rvec_get_sgn(n, p, x);
 @endcode
 @see rget_sgn()
 @endif
 */
void rvec_get_sgn(int n, int *p, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ p[i]=rget_sgn(x[i]); }
}

/**
 @if en
 @brief Test all entries using the scalar number predicate.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Test all entries using the scalar number predicate (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `0`, `1`.
 @code{.c}
 int result = rvec_is_number(n, x);
 @endcode
 @see ris_number()
 @else
 @brief 全要素の数値判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 全要素の数値判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = rvec_is_number(n, x);
 @endcode
 @see ris_number()
 @endif
 */
int rvec_is_number(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(!ris_number(x[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Test finiteness of all entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Test finiteness of all entries (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `rvec_is_number(n,x)`.
 @code{.c}
 int result = rvec_is_finite(n, x);
 @endcode
 @see rvec.c
 @else
 @brief 全要素が有限かを判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 全要素が有限かを判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `rvec_is_number(n,x)`。
 @code{.c}
 int result = rvec_is_finite(n, x);
 @endcode
 @see rvec.c
 @endif
 */
int rvec_is_finite(int n, rmulti **x)
{
    return rvec_is_number(n,x);
}

/**
 @if en
 @brief Detect a nonfinite entry.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Detect a nonfinite entry (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `1`, `0`.
 @code{.c}
 int result = rvec_has_infinite(n, x);
 @endcode
 @see ris_number()
 @else
 @brief 非有限値を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 非有限値を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = rvec_has_infinite(n, x);
 @endcode
 @see ris_number()
 @endif
 */
int rvec_has_infinite(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(!ris_number(x[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Detect NaN.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Detect NaN (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `1`, `0`.
 @code{.c}
 int result = rvec_has_nan(n, x);
 @endcode
 @see ris_nan()
 @else
 @brief NaN を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return NaN を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = rvec_has_nan(n, x);
 @endcode
 @see ris_nan()
 @endif
 */
int rvec_has_nan(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(ris_nan(x[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Detect infinity.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Detect infinity (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `1`, `0`.
 @code{.c}
 int result = rvec_has_inf(n, x);
 @endcode
 @see ris_inf()
 @else
 @brief 無限大を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 無限大を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = rvec_has_inf(n, x);
 @endcode
 @see ris_inf()
 @endif
 */
int rvec_has_inf(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(ris_inf(x[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Detect a negative entry.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Detect a negative entry (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `1`, `0`.
 @code{.c}
 int result = rvec_has_negative(n, x);
 @endcode
 @see ris_negative()
 @else
 @brief 負の要素を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 負の要素を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = rvec_has_negative(n, x);
 @endcode
 @see ris_negative()
 @endif
 */
int rvec_has_negative(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ if(ris_negative(x[i])){ return 1; } }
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
 int result = rvec_has_nan_finite(n, x, y);
 @endcode
 @see ris_nan(), ris_finite()
 @else
 @brief x が NaN で y が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return x が NaN で y が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = rvec_has_nan_finite(n, x, y);
 @endcode
 @see ris_nan(), ris_finite()
 @endif
 */
int rvec_has_nan_finite(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(ris_nan(x[i]) && ris_finite(y[i])){ return 1; } }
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
 int result = rvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see ris_nan(), ris_finite()
 @else
 @brief x が NaN で y と z が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @param[in] z 入力 z。
 @return x が NaN で y と z が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = rvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see ris_nan(), ris_finite()
 @endif
 */
int rvec_has_nan_finite_finite(int n, rmulti **x, rmulti **y, rmulti **z)
{
  int i;
  for(i=0; i<n; i++){ if(ris_nan(x[i]) && ris_finite(y[i]) && ris_finite(z[i])){ return 1; } }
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
 @param[in] name Display label.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rvec_print(n, x, name, format, digits);
 @endcode
 @see svec_allocate(), rvec_get_svec(), svec_print(), svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_print(n, x, name, format, digits);
 @endcode
 @see svec_allocate(), rvec_get_svec(), svec_print(), svec_free()
 @endif
 */
void rvec_print(int n, rmulti **x, char *name, char format, int digits)
{
  char **s=NULL;
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=svec_allocate(n);
  rvec_get_svec(n,s,x,format,digits);
  svec_print(n,s,name);
  s=svec_free(n,s);
}

/**
 @if en
 @brief Display binary information.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] name Display label.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rvec_print_bin(n, x, name, digits);
 @endcode
 @see rallocate(), rdiv_2exp(), rget_exp(), mpfr_printf(), rmfree()
 @else
 @brief 二進情報を表示。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_print_bin(n, x, name, digits);
 @endcode
 @see rallocate(), rdiv_2exp(), rget_exp(), mpfr_printf(), rmfree()
 @endif
 */
void rvec_print_bin(int n, rmulti **x, const char *name, int digits)
{
  int i;
  char format[128];
  rmulti *a;
  a=rallocate();
  LIBIS_FORMAT(format,"%%%d.%dRfb%%d\n",digits+4,digits);
  if(x==NULL){
    printf("%s=NULL\n",name);
    return;
  }
  printf("%s\n",name);
  for(i=0; i<n; i++){
    rdiv_2exp(a,x[i],rget_exp(x[i])-1);
    mpfr_printf(format,a,rget_exp(x[i])-1);
  }
  a=rmfree(a);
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
 rvec_print_prec(n, x, name, f, digits);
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
 rvec_print_prec(n, x, name, f, digits);
 @endcode
 @see mpfr_printf(), rget_prec()
 @endif
 */
void rvec_print_prec(int n, rmulti **x, const char *name, const char *f, int digits)
{
  int i,k;
  char format[128];
  if(STR_EQ(f,"f") || STR_EQ(f,"F")){ k=3; }
  else if((strcmp(f,"e")==0) || (strcmp(f,"E")==0)){ k=8; }
  else{ k=3; }
  LIBIS_FORMAT(format,"%%%d.%dR%s [%%d]\n",digits+k,digits,f);
  if(x==NULL){
    printf("%s=NULL\n",name);
    return;
  }
  printf("%s\n",name);
  for(i=0; i<n; i++){
    mpfr_printf(format,x[i],rget_prec(x[i]));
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
 rvec_print_exp(n, x, name);
 @endcode
 @see ris_zero(), mpfr_printf(), rget_exp()
 @else
 @brief 指数を表示。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_print_exp(n, x, name);
 @endcode
 @see ris_zero(), mpfr_printf(), rget_exp()
 @endif
 */
void rvec_print_exp(int n, rmulti **x, const char *name)
{
  int i;
  if(x==NULL){
    printf("%s=NULL\n",name);
    return;
  }
  printf("%s\n",name);
  for(i=0; i<n; i++){
    if(ris_zero(x[i])){
      mpfr_printf("-Inf\n");
    }else{
      mpfr_printf("%4d\n",rget_exp(x[i]));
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
 rvec_save(n, x, offset, digits, "%s", "data.bin");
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
 rvec_save(n, x, offset, digits, "%s", "data.bin");
 @endcode
 @see mpfr_fprintf()
 @endif
 */
void rvec_save(int n, rmulti **x, int offset, int digits, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  char gmpfmt[16];
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); }
  // write
  LIBIS_FORMAT(gmpfmt,"%%d\t%%+.%dRe\n",digits);
  for(i=0;i<n;i++){ if(mpfr_fprintf(fid,gmpfmt,i+offset,x[i])<0){ ERROR_AT; LIBIS_FAIL(); } }
  // close
  fclose(fid);
}

/**
 @if en
 @brief Save log2 of absolute values.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] digits Digit count.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 rvec_save_log2_abs(n, x, offset, digits, "%s", "data.bin");
 @endcode
 @see rallocate(), rabs_r(), rlog2_r(), mpfr_fprintf(), rmfree()
 @else
 @brief 絶対値の底 2 の対数を保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] digits 桁数。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 rvec_save_log2_abs(n, x, offset, digits, "%s", "data.bin");
 @endcode
 @see rallocate(), rabs_r(), rlog2_r(), mpfr_fprintf(), rmfree()
 @endif
 */
void rvec_save_log2_abs(int n, rmulti **x,int offset, int digits, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  char gmpfmt[16];
  rmulti *value=NULL;  
  // allocation
  value=rallocate();
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); }
  // write
  LIBIS_FORMAT(gmpfmt,"%%d\t%%.%dRe\n",digits);
  for(i=0;i<n;i++){
    rabs_r(value,x[i]);
    rlog2_r(value,value);
    if(mpfr_fprintf(fid,gmpfmt,i+offset,value)<0){ ERROR_AT; LIBIS_FAIL(); }
  }
  // close
  fclose(fid);
  value=rmfree(value);
}

/**
 @if en
 @brief Save iteration map data.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] digits Digit count.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 rvec_save_itrmap(n, x, digits, "%s", "data.bin");
 @endcode
 @see mpfr_fprintf()
 @else
 @brief 反復写像のデータを保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] digits 桁数。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 rvec_save_itrmap(n, x, digits, "%s", "data.bin");
 @endcode
 @see mpfr_fprintf()
 @endif
 */
void rvec_save_itrmap(int n, rmulti **x, int digits, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  char format[16];
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open file
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); }
  // loop
  LIBIS_FORMAT(format,"%%+.%dRe\t%%+.%dRe\n",digits,digits);
  for(i=1;i<n;i++){
    if(mpfr_fprintf(fid,format,x[i-1],x[i])<0){ ERROR_AT; LIBIS_FAIL(); }
  }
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
 rvec_load(n, x, "%s", "data.bin");
 @endcode
 @see rset_s()
 @else
 @brief 既存領域へテキストデータを読込。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 rvec_load(n, x, "%s", "data.bin");
 @endcode
 @see rset_s()
 @endif
 */
void rvec_load(int n, rmulti **x, char* fmt, ...)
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
    rset_s(x[i],str);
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
 rvec_bin_save(n, x, "%s", "data.bin");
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
 rvec_bin_save(n, x, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void rvec_bin_save(int n, rmulti **x, char* fmt, ...)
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
 @return Owned storage. Check for NULL and release with rvec_free().
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Pass a literal format such as "%s" for a filename. Precision comes from prec, the cloned entries or the allocation default as applicable. Failure path: LIBIS_FAIL. Return expressions include `out`.
 @code{.c}
 rmulti ** result = rvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、rvec_free() で解放する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 ファイル名は "%s" などの固定書式で渡す。 精度は指定値、複製元の要素、または確保時の既定値に従う。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `out`。
 @code{.c}
 rmulti ** result = rvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
rmulti **rvec_bin_load(int *n, char* fmt, ...)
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
 @brief For `0 <= i < n`, evaluate `rset_nan(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_nan().
 @code{.c}
 rvec_set_nan(n, x);
 @endcode
 @see rset_nan()
 @else
 @brief `0 <= i < n` の各添字で `rset_nan(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_nan() に従う。
 @code{.c}
 rvec_set_nan(n, x);
 @endcode
 @see rset_nan()
 @endif
 */
void rvec_set_nan(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rset_nan(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rset_inf(x[i],sgn)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] sgn Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_inf().
 @code{.c}
 rvec_set_inf(n, x, sgn);
 @endcode
 @see rset_inf()
 @else
 @brief `0 <= i < n` の各添字で `rset_inf(x[i],sgn)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] sgn 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_inf() に従う。
 @code{.c}
 rvec_set_inf(n, x, sgn);
 @endcode
 @see rset_inf()
 @endif
 */
void rvec_set_inf(int n, rmulti **x, int sgn)
{
  int i;
  for(i=0; i<n; i++){ rset_inf(x[i],sgn); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rset_s(x[i],str[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] str Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_s().
 @code{.c}
 rvec_set_svec(n, x, str);
 @endcode
 @see rset_s()
 @else
 @brief `0 <= i < n` の各添字で `rset_s(x[i],str[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] str 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_s() に従う。
 @code{.c}
 rvec_set_svec(n, x, str);
 @endcode
 @see rset_s()
 @endif
 */
void rvec_set_svec(int n, rmulti **x, char **str)
{
  int i;
  for(i=0; i<n; i++){ rset_s(x[i],str[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rset_i(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_i().
 @code{.c}
 rvec_set_ivec(n, y, x);
 @endcode
 @see rset_i()
 @else
 @brief `0 <= i < n` の各添字で `rset_i(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_i() に従う。
 @code{.c}
 rvec_set_ivec(n, y, x);
 @endcode
 @see rset_i()
 @endif
 */
void rvec_set_ivec(int n, rmulti **y, int *x)
{
  int i;
  for(i=0; i<n; i++){ rset_i(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rset_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_r().
 @code{.c}
 rvec_set_rvec(n, y, x);
 @endcode
 @see rset_r()
 @else
 @brief `0 <= i < n` の各添字で `rset_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_r() に従う。
 @code{.c}
 rvec_set_rvec(n, y, x);
 @endcode
 @see rset_r()
 @endif
 */
void rvec_set_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rset_r(y[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rset_d(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_d().
 @code{.c}
 rvec_set_dvec(n, y, x);
 @endcode
 @see rset_d()
 @else
 @brief `0 <= i < n` の各添字で `rset_d(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_d() に従う。
 @code{.c}
 rvec_set_dvec(n, y, x);
 @endcode
 @see rset_d()
 @endif
 */
void rvec_set_dvec(int n, rmulti **y, double *x)
{
  int i;
  for(i=0; i<n; i++){ rset_d(y[i],x[i]); }
}

// y=x
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=rget_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rget_d().
 @code{.c}
 dvec_set_rvec(n, y, x);
 @endcode
 @see rget_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=rget_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rget_d() に従う。
 @code{.c}
 dvec_set_rvec(n, y, x);
 @endcode
 @see rget_d()
 @endif
 */
void dvec_set_rvec(int n, double *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=rget_d(x[i]); }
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
 zvec_set_rvec(n, y, x);
 @endcode
 @see rget_d()
 @else
 @brief 各要素を変換して格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 zvec_set_rvec(n, y, x);
 @endcode
 @see rget_d()
 @endif
 */
void zvec_set_rvec(int n, dcomplex *y, rmulti **x)
{
  double a;
  int i;
  for(i=0; i<n; i++){
    a=rget_d(x[i]);
    Z_SET(y[i],a,0);
  }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rset_d(y[i],Z_R(x[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_d().
 @code{.c}
 rvec_set_zvec(n, y, x);
 @endcode
 @see rset_d()
 @else
 @brief `0 <= i < n` の各添字で `rset_d(y[i],Z_R(x[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_d() に従う。
 @code{.c}
 rvec_set_zvec(n, y, x);
 @endcode
 @see rset_d()
 @endif
 */
void rvec_set_zvec(int n, rmulti **y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ rset_d(y[i],Z_R(x[i])); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rset_d(x[i],a)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_d().
 @code{.c}
 rvec_set_all_d(n, x, a);
 @endcode
 @see rset_d()
 @else
 @brief `0 <= i < n` の各添字で `rset_d(x[i],a)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_d() に従う。
 @code{.c}
 rvec_set_all_d(n, x, a);
 @endcode
 @see rset_d()
 @endif
 */
void rvec_set_all_d(int n, rmulti **x, double a)
{
  int i;
  for(i=0; i<n; i++){ rset_d(x[i],a); }
}

/**
 @if en
 @brief Fill with zeros.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rvec_set_zeros(n, x);
 @endcode
 @see rvec_set_all_d()
 @else
 @brief ゼロで埋める。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_set_zeros(n, x);
 @endcode
 @see rvec_set_all_d()
 @endif
 */
void rvec_set_zeros(int n, rmulti **x)
{
  rvec_set_all_d(n,x,0);
}

/**
 @if en
 @brief Fill with ones.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rvec_set_ones(n, x);
 @endcode
 @see rvec_set_all_d()
 @else
 @brief 1 で埋める。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_set_ones(n, x);
 @endcode
 @see rvec_set_all_d()
 @endif
 */
void rvec_set_ones(int n, rmulti **x)
{
  rvec_set_all_d(n,x,1);
}

/**
 @if en
 @brief Set coordinate vector e_k.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] k Zero-based position, 0 ≤ k < n.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rvec_set_unit(n, x, k);
 @endcode
 @see rvec_set_zeros(), rset_d()
 @else
 @brief 第 k 基本ベクトルを設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] k 1 を置く位置。0 ≤ k < n。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_set_unit(n, x, k);
 @endcode
 @see rvec_set_zeros(), rset_d()
 @endif
 */
void rvec_set_unit(int n, rmulti **x, int k)
{
  rvec_set_zeros(n,x);
  rset_d(x[k],1);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rset_d(x[i],i)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_d().
 @code{.c}
 rvec_set_grid(n, x);
 @endcode
 @see rset_d()
 @else
 @brief `0 <= i < n` の各添字で `rset_d(x[i],i)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_d() に従う。
 @code{.c}
 rvec_set_grid(n, x);
 @endcode
 @see rset_d()
 @endif
 */
void rvec_set_grid(int n, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rset_d(x[i],i); }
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
 rvec_set_rand(n, x, a, b);
 @endcode
 @see rset_rand(), rmul_rd(), radd_rd()
 @else
 @brief 倍率 a、オフセット b で疑似乱数を設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_set_rand(n, x, a, b);
 @endcode
 @see rset_rand(), rmul_rd(), radd_rd()
 @endif
 */
void rvec_set_rand(int n, rmulti **x, double a, double b)
{
  int i;
  for(i=0; i<n; i++){
    rset_rand(x[i]);
    rmul_rd(x[i],x[i],a);
    radd_rd(x[i],x[i],b);
  }
}

/** @} */


////////////////////////////////////////////////////////////////////////


/** @name rmulti型のベクトルの型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=rget_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rget_d().
 @code{.c}
 rvec_get_ivec(n, y, x);
 @endcode
 @see rget_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=rget_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rget_d() に従う。
 @code{.c}
 rvec_get_ivec(n, y, x);
 @endcode
 @see rget_d()
 @endif
 */
void rvec_get_ivec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=rget_d(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=rget_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rget_d().
 @code{.c}
 rvec_get_dvec(n, y, x);
 @endcode
 @see rget_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=rget_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rget_d() に従う。
 @code{.c}
 rvec_get_dvec(n, y, x);
 @endcode
 @see rget_d()
 @endif
 */
void rvec_get_dvec(int n, double *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=rget_d(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(y[i],rget_d(x[i]),0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rget_d().
 @code{.c}
 rvec_get_zvec(n, y, x);
 @endcode
 @see rget_d()
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(y[i],rget_d(x[i]),0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rget_d() に従う。
 @code{.c}
 rvec_get_zvec(n, y, x);
 @endcode
 @see rget_d()
 @endif
 */
void rvec_get_zvec(int n, dcomplex *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(y[i],rget_d(x[i]),0); }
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
 rvec_get_svec(n, y, x, format, digits);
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
 rvec_get_svec(n, y, x, format, digits);
 @endcode
 @see char_renew()
 @endif
 */
void rvec_get_svec(int n, char **y, rmulti **x, char format, int digits)
{
  char f[1024],buf[1<<13];
  int i;
  LIBIS_FORMAT(f,"%%-.%dR%c",digits,format);
  for(i=0; i<n; i++){
    LIBIS_MPFR_FORMAT(buf,f,x[i]);
    y[i]=char_renew(y[i],buf,NULL);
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
 rvec_reverse(n, x);
 @endcode
 @see rswap()
 @else
 @brief 要素順を反転。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_reverse(n, x);
 @endcode
 @see rswap()
 @endif
 */
void rvec_reverse(int n, rmulti **x)
{
  int i;
  for(i=0; i<n/2; i++){
    rswap(x[i],x[n-i-1]);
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
 rvec_swap_at(x, i, j);
 @endcode
 @see rswap()
 @else
 @brief 指定した二つの要素を交換。
 @param[in,out] x 初期値と更新後の値。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_swap_at(x, i, j);
 @endcode
 @see rswap()
 @endif
 */
void rvec_swap_at(rmulti **x, int i, int j)
{
  rswap(x[i],x[j]);
}

/**
 @if en
 @brief Permute entries using I.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rvec_swap_index(n, x, I);
 @endcode
 @see rvec_allocate_prec(), rswap(), rvec_swap(), rvec_free()
 @else
 @brief I に従って要素を並べ替え。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_swap_index(n, x, I);
 @endcode
 @see rvec_allocate_prec(), rswap(), rvec_swap(), rvec_free()
 @endif
 */
void rvec_swap_index(int n, rmulti **x, const int *I)
{
  int i;
  rmulti **y=NULL;
  y=rvec_allocate_prec(n,53);
  for(i=0; i<n; i++){ rswap(y[i],x[I[i]]); }
  rvec_swap(n,x,y);
  y=rvec_free(n,y);
}

/**
 @if en
 @brief Sort entries in place.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rvec_sort(n, x, I);
 @endcode
 @see ivec_set_grid(), rvec_quick_sort()
 @else
 @brief 要素をその場で整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_sort(n, x, I);
 @endcode
 @see ivec_set_grid(), rvec_quick_sort()
 @endif
 */
void rvec_sort(int n, rmulti **x, int *I)
{
  if(I!=NULL){ ivec_set_grid(n,I); }
  rvec_quick_sort(n,x,I,0,n-1);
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
 rvec_quick_sort(n, x, I, left, right);
 @endcode
 @see rswap(), ivec_swap_at(), lt_rr()
 @else
 @brief left から right の範囲を分割して整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @param[in] left 左端。
 @param[in] right 右端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_quick_sort(n, x, I, left, right);
 @endcode
 @see rswap(), ivec_swap_at(), lt_rr()
 @endif
 */
void rvec_quick_sort(int n, rmulti **x, int *I, int left, int right)
{
  int i,last;
  if(left>=right) return;
  rswap(x[left],x[(left+right)/2]);
  if(I!=NULL) ivec_swap_at(I,left,(left+right)/2);
  last=left;
  for(i=left+1; i<=right; i++){
    if(lt_rr(x[i],x[left])){
      ++last;
      rswap(x[last],x[i]);
      if(I!=NULL) ivec_swap_at(I,last,i);      
    }
  }
  rswap(x[left],x[last]);
  if(I!=NULL) ivec_swap_at(I,left,last);
  rvec_quick_sort(n,x,I,left,last-1);
  rvec_quick_sort(n,x,I,last+1,right);
}

/**
 @if en
 @brief Return the sorting permutation in I.
 @param[out] I Result storage for I.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rvec_sort_index(I, n, X);
 @endcode
 @see rvec_allocate_clone_rvec(), rvec_sort(), rvec_free()
 @else
 @brief 整列順の添字を I に格納。
 @param[out] I 結果 I の格納先。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_sort_index(I, n, X);
 @endcode
 @see rvec_allocate_clone_rvec(), rvec_sort(), rvec_free()
 @endif
 */
void rvec_sort_index(int *I, int n, rmulti **X)
{
  rmulti **Y=NULL;
  Y=rvec_allocate_clone_rvec(n,X);
  rvec_sort(n,Y,I);
  Y=rvec_free(n,Y);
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rvec_copy_rvec(n, y, x);
 @endcode
 @see rset_r()
 @else
 @brief 入力から各要素をコピー。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_copy_rvec(n, y, x);
 @endcode
 @see rset_r()
 @endif
 */
void rvec_copy_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  if(y==x){ return; }
  for(i=0; i<n; i++){ rset_r(y[i],x[i]); }
}

/**
 @if en
 @brief Copy from the indexed source.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @details For y == x the index array must be a permutation.
 @code{.c}
 rvec_copy_rvec_index(n, y, x, I);
 @endcode
 @see rvec_swap_index(), rset_r()
 @else
 @brief 添字で指定した入力から複製。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @details y == x の場合、添字列は置換とする。
 @code{.c}
 rvec_copy_rvec_index(n, y, x, I);
 @endcode
 @see rvec_swap_index(), rset_r()
 @endif
 */
void rvec_copy_rvec_index(int n, rmulti **y, rmulti **x, int *I)
{
  int i;
  if(y==x){ rvec_swap_index(n,x,I); return; }
  for(i=0; i<n; i++){ rset_r(y[i],x[I[i]]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rset_r(y[I[i]],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] I Valid zero-based indices.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rset_r().
 @code{.c}
 rvec_index_copy_rvec(n, y, I, x);
 @endcode
 @see rset_r()
 @else
 @brief `0 <= i < n` の各添字で `rset_r(y[I[i]],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] I 範囲内の添字列（0 始まり）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rset_r() に従う。
 @code{.c}
 rvec_index_copy_rvec(n, y, I, x);
 @endcode
 @see rset_r()
 @endif
 */
void rvec_index_copy_rvec(int n, rmulti **y, int *I, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rset_r(y[I[i]],x[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `rmul_2exp(y[i],x[i],p)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] p Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmul_2exp().
 @code{.c}
 rvec_mul_2exp_rvec(n, y, x, p);
 @endcode
 @see rmul_2exp()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `rmul_2exp(y[i],x[i],p)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] p 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmul_2exp() に従う。
 @code{.c}
 rvec_mul_2exp_rvec(n, y, x, p);
 @endcode
 @see rmul_2exp()
 @endif
 */
void rvec_mul_2exp_rvec(int n, rmulti **y, rmulti **x, int p)
{
  int i;
  for(i=0; i<n; i++){ rmul_2exp(y[i],x[i],p); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `rdiv_2exp(y[i],x[i],p)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] p Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rdiv_2exp().
 @code{.c}
 rvec_div_2exp_rvec(n, y, x, p);
 @endcode
 @see rdiv_2exp()
 @else
 @brief 除算。`0 <= i < n` の各添字で `rdiv_2exp(y[i],x[i],p)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] p 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rdiv_2exp() に従う。
 @code{.c}
 rvec_div_2exp_rvec(n, y, x, p);
 @endcode
 @see rdiv_2exp()
 @endif
 */
void rvec_div_2exp_rvec(int n, rmulti **y, rmulti **x, int p)
{
  int i;
  for(i=0; i<n; i++){ rdiv_2exp(y[i],x[i],p); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rintfloor_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rintfloor_r().
 @code{.c}
 rvec_intfloor_rvec(n, y, x);
 @endcode
 @see rintfloor_r()
 @else
 @brief `0 <= i < n` の各添字で `rintfloor_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rintfloor_r() に従う。
 @code{.c}
 rvec_intfloor_rvec(n, y, x);
 @endcode
 @see rintfloor_r()
 @endif
 */
void rvec_intfloor_rvec(int n, rmulti **y, rmulti **x){ int i; for(i=0; i<n; i++){ rintfloor_r(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `rintceil_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rintceil_r().
 @code{.c}
 rvec_intceil_rvec(n, y, x);
 @endcode
 @see rintceil_r()
 @else
 @brief `0 <= i < n` の各添字で `rintceil_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rintceil_r() に従う。
 @code{.c}
 rvec_intceil_rvec(n, y, x);
 @endcode
 @see rintceil_r()
 @endif
 */
void rvec_intceil_rvec (int n, rmulti **y, rmulti **x){ int i; for(i=0; i<n; i++){ rintceil_r(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `rintround_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rintround_r().
 @code{.c}
 rvec_intround_rvec(n, y, x);
 @endcode
 @see rintround_r()
 @else
 @brief `0 <= i < n` の各添字で `rintround_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rintround_r() に従う。
 @code{.c}
 rvec_intround_rvec(n, y, x);
 @endcode
 @see rintround_r()
 @endif
 */
void rvec_intround_rvec(int n, rmulti **y, rmulti **x){ int i; for(i=0; i<n; i++){ rintround_r(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `rinttrunc_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rinttrunc_r().
 @code{.c}
 rvec_inttrunc_rvec(n, y, x);
 @endcode
 @see rinttrunc_r()
 @else
 @brief `0 <= i < n` の各添字で `rinttrunc_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rinttrunc_r() に従う。
 @code{.c}
 rvec_inttrunc_rvec(n, y, x);
 @endcode
 @see rinttrunc_r()
 @endif
 */
void rvec_inttrunc_rvec(int n, rmulti **y, rmulti **x){ int i; for(i=0; i<n; i++){ rinttrunc_r(y[i],x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `rtrunc10_r(y[i],x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rtrunc10_r().
 @code{.c}
 rvec_trunc10_rvec(n, y, x, digits);
 @endcode
 @see rtrunc10_r()
 @else
 @brief `0 <= i < n` の各添字で `rtrunc10_r(y[i],x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rtrunc10_r() に従う。
 @code{.c}
 rvec_trunc10_rvec(n, y, x, digits);
 @endcode
 @see rtrunc10_r()
 @endif
 */
void rvec_trunc10_rvec(int n, rmulti **y, rmulti **x, int digits){ int i; for(i=0; i<n; i++){ rtrunc10_r(y[i],x[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `rtrunc2_r(y[i],x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rtrunc2_r().
 @code{.c}
 rvec_trunc2_rvec(n, y, x, digits);
 @endcode
 @see rtrunc2_r()
 @else
 @brief `0 <= i < n` の各添字で `rtrunc2_r(y[i],x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rtrunc2_r() に従う。
 @code{.c}
 rvec_trunc2_rvec(n, y, x, digits);
 @endcode
 @see rtrunc2_r()
 @endif
 */
void rvec_trunc2_rvec (int n, rmulti **y, rmulti **x, int digits){ int i; for(i=0; i<n; i++){ rtrunc2_r (y[i],x[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `rtrunc10_r(y[i],x[i],digits[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rtrunc10_r().
 @code{.c}
 rvec_trunc10_rvec_dvec(n, y, x, digits);
 @endcode
 @see rtrunc10_r()
 @else
 @brief `0 <= i < n` の各添字で `rtrunc10_r(y[i],x[i],digits[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rtrunc10_r() に従う。
 @code{.c}
 rvec_trunc10_rvec_dvec(n, y, x, digits);
 @endcode
 @see rtrunc10_r()
 @endif
 */
void rvec_trunc10_rvec_dvec(int n, rmulti **y, rmulti **x, double *digits){ int i; for(i=0; i<n; i++){ rtrunc10_r(y[i],x[i],digits[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `rtrunc2_r(y[i],x[i],digits[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rtrunc2_r().
 @code{.c}
 rvec_trunc2_rvec_dvec(n, y, x, digits);
 @endcode
 @see rtrunc2_r()
 @else
 @brief `0 <= i < n` の各添字で `rtrunc2_r(y[i],x[i],digits[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rtrunc2_r() に従う。
 @code{.c}
 rvec_trunc2_rvec_dvec(n, y, x, digits);
 @endcode
 @see rtrunc2_r()
 @endif
 */
void rvec_trunc2_rvec_dvec (int n, rmulti **y, rmulti **x, double *digits){ int i; for(i=0; i<n; i++){ rtrunc2_r (y[i],x[i],digits[i]); }}

/**
 @if en
 @brief Negation. For `0 <= i < n`, evaluate `rneg_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rneg_r().
 @code{.c}
 rvec_neg_rvec(n, y, x);
 @endcode
 @see rneg_r()
 @else
 @brief 符号反転。`0 <= i < n` の各添字で `rneg_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rneg_r() に従う。
 @code{.c}
 rvec_neg_rvec(n, y, x);
 @endcode
 @see rneg_r()
 @endif
 */
void rvec_neg_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rneg_r(y[i],x[i]); }
}

/**
 @if en
 @brief Absolute value. For `0 <= i < n`, evaluate `rabs_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rabs_r().
 @code{.c}
 rvec_abs_rvec(n, y, x);
 @endcode
 @see rabs_r()
 @else
 @brief 絶対値。`0 <= i < n` の各添字で `rabs_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rabs_r() に従う。
 @code{.c}
 rvec_abs_rvec(n, y, x);
 @endcode
 @see rabs_r()
 @endif
 */
void rvec_abs_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rabs_r(y[i],x[i]); }
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `rsqrt_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsqrt_r().
 @code{.c}
 rvec_sqrt_rvec(n, y, x);
 @endcode
 @see rsqrt_r()
 @else
 @brief 平方根。`0 <= i < n` の各添字で `rsqrt_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsqrt_r() に従う。
 @code{.c}
 rvec_sqrt_rvec(n, y, x);
 @endcode
 @see rsqrt_r()
 @endif
 */
void rvec_sqrt_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rsqrt_r(y[i],x[i]); }
}

/**
 @if en
 @brief Exponential. For `0 <= i < n`, evaluate `rexp_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rexp_r().
 @code{.c}
 rvec_exp_rvec(n, y, x);
 @endcode
 @see rexp_r()
 @else
 @brief 指数関数。`0 <= i < n` の各添字で `rexp_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rexp_r() に従う。
 @code{.c}
 rvec_exp_rvec(n, y, x);
 @endcode
 @see rexp_r()
 @endif
 */
void rvec_exp_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rexp_r(y[i],x[i]); }
}

/**
 @if en
 @brief Natural logarithm. For `0 <= i < n`, evaluate `rlog_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rlog_r().
 @code{.c}
 rvec_log_rvec(n, y, x);
 @endcode
 @see rlog_r()
 @else
 @brief 自然対数。`0 <= i < n` の各添字で `rlog_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rlog_r() に従う。
 @code{.c}
 rvec_log_rvec(n, y, x);
 @endcode
 @see rlog_r()
 @endif
 */
void rvec_log_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rlog_r(y[i],x[i]); }
}

/**
 @if en
 @brief Base-2 logarithm. For `0 <= i < n`, evaluate `rlog2_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rlog2_r().
 @code{.c}
 rvec_log2_rvec(n, y, x);
 @endcode
 @see rlog2_r()
 @else
 @brief 底 2 の対数。`0 <= i < n` の各添字で `rlog2_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rlog2_r() に従う。
 @code{.c}
 rvec_log2_rvec(n, y, x);
 @endcode
 @see rlog2_r()
 @endif
 */
void rvec_log2_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rlog2_r(y[i],x[i]); }
}

/**
 @if en
 @brief Base-10 logarithm. For `0 <= i < n`, evaluate `rlog10_r(y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rlog10_r().
 @code{.c}
 rvec_log10_rvec(n, y, x);
 @endcode
 @see rlog10_r()
 @else
 @brief 常用対数。`0 <= i < n` の各添字で `rlog10_r(y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rlog10_r() に従う。
 @code{.c}
 rvec_log10_rvec(n, y, x);
 @endcode
 @see rlog10_r()
 @endif
 */
void rvec_log10_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ rlog10_r(y[i],x[i]); }
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `radd_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow radd_rr().
 @code{.c}
 rvec_add_rvec_rvec(n, z, x, y);
 @endcode
 @see radd_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `radd_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは radd_rr() に従う。
 @code{.c}
 rvec_add_rvec_rvec(n, z, x, y);
 @endcode
 @see radd_rr()
 @endif
 */
void rvec_add_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ radd_rr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `radd_rd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow radd_rd().
 @code{.c}
 rvec_add_rvec_dvec(n, z, x, y);
 @endcode
 @see radd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `radd_rd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは radd_rd() に従う。
 @code{.c}
 rvec_add_rvec_dvec(n, z, x, y);
 @endcode
 @see radd_rd()
 @endif
 */
void rvec_add_rvec_dvec(int n, rmulti **z, rmulti **x, double *y)
{
  int i;
  for(i=0; i<n; i++){ radd_rd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `radd_rd(z[i],y[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow radd_rd().
 @code{.c}
 rvec_add_dvec_rvec(n, z, x, y);
 @endcode
 @see radd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `radd_rd(z[i],y[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは radd_rd() に従う。
 @code{.c}
 rvec_add_dvec_rvec(n, z, x, y);
 @endcode
 @see radd_rd()
 @endif
 */
void rvec_add_dvec_rvec(int n, rmulti **z, double *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ radd_rd(z[i],y[i],x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `radd_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow radd_rr().
 @code{.c}
 rvec_add_rvec_rscalar(n, z, x, y);
 @endcode
 @see radd_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `radd_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは radd_rr() に従う。
 @code{.c}
 rvec_add_rvec_rscalar(n, z, x, y);
 @endcode
 @see radd_rr()
 @endif
 */
void rvec_add_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ radd_rr(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `radd_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow radd_rd().
 @code{.c}
 rvec_add_rvec_dscalar(n, z, x, y);
 @endcode
 @see radd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `radd_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは radd_rd() に従う。
 @code{.c}
 rvec_add_rvec_dscalar(n, z, x, y);
 @endcode
 @see radd_rd()
 @endif
 */
void rvec_add_rvec_dscalar(int n, rmulti **z, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ radd_rd(z[i],x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `radd_rd(z[i],y,x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow radd_rd().
 @code{.c}
 rvec_add_dvec_rscalar(n, z, x, y);
 @endcode
 @see radd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `radd_rd(z[i],y,x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは radd_rd() に従う。
 @code{.c}
 rvec_add_dvec_rscalar(n, z, x, y);
 @endcode
 @see radd_rd()
 @endif
 */
void rvec_add_dvec_rscalar(int n, rmulti **z, double *x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ radd_rd(z[i],y,x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `radd_rr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow radd_rr().
 @code{.c}
 rvec_add_rscalar_rvec(n, z, x, y);
 @endcode
 @see radd_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `radd_rr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは radd_rr() に従う。
 @code{.c}
 rvec_add_rscalar_rvec(n, z, x, y);
 @endcode
 @see radd_rr()
 @endif
 */
void rvec_add_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ radd_rr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `radd_rd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow radd_rd().
 @code{.c}
 rvec_add_rscalar_dvec(n, z, x, y);
 @endcode
 @see radd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `radd_rd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは radd_rd() に従う。
 @code{.c}
 rvec_add_rscalar_dvec(n, z, x, y);
 @endcode
 @see radd_rd()
 @endif
 */
void rvec_add_rscalar_dvec(int n, rmulti **z, rmulti *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ radd_rd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `radd_dr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow radd_dr().
 @code{.c}
 rvec_add_dscalar_rvec(n, z, x, y);
 @endcode
 @see radd_dr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `radd_dr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは radd_dr() に従う。
 @code{.c}
 rvec_add_dscalar_rvec(n, z, x, y);
 @endcode
 @see radd_dr()
 @endif
 */
void rvec_add_dscalar_rvec(int n, rmulti **z, double x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ radd_dr(z[i],x,y[i]); }
}

//////////////////////////////////////////////////////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `rsub_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsub_rr().
 @code{.c}
 rvec_sub_rvec_rvec(n, z, x, y);
 @endcode
 @see rsub_rr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `rsub_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsub_rr() に従う。
 @code{.c}
 rvec_sub_rvec_rvec(n, z, x, y);
 @endcode
 @see rsub_rr()
 @endif
 */
void rvec_sub_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rsub_rr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `rsub_rd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsub_rd().
 @code{.c}
 rvec_sub_rvec_dvec(n, z, x, y);
 @endcode
 @see rsub_rd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `rsub_rd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsub_rd() に従う。
 @code{.c}
 rvec_sub_rvec_dvec(n, z, x, y);
 @endcode
 @see rsub_rd()
 @endif
 */
void rvec_sub_rvec_dvec(int n, rmulti **z, rmulti **x, double *y)
{
  int i;
  for(i=0; i<n; i++){ rsub_rd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `rsub_dr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsub_dr().
 @code{.c}
 rvec_sub_dvec_rvec(n, z, x, y);
 @endcode
 @see rsub_dr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `rsub_dr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsub_dr() に従う。
 @code{.c}
 rvec_sub_dvec_rvec(n, z, x, y);
 @endcode
 @see rsub_dr()
 @endif
 */
void rvec_sub_dvec_rvec(int n, rmulti **z, double *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rsub_dr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `rsub_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsub_rr().
 @code{.c}
 rvec_sub_rvec_rscalar(n, z, x, y);
 @endcode
 @see rsub_rr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `rsub_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsub_rr() に従う。
 @code{.c}
 rvec_sub_rvec_rscalar(n, z, x, y);
 @endcode
 @see rsub_rr()
 @endif
 */
void rvec_sub_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ rsub_rr(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `rsub_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsub_rd().
 @code{.c}
 rvec_sub_rvec_dscalar(n, z, x, y);
 @endcode
 @see rsub_rd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `rsub_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsub_rd() に従う。
 @code{.c}
 rvec_sub_rvec_dscalar(n, z, x, y);
 @endcode
 @see rsub_rd()
 @endif
 */
void rvec_sub_rvec_dscalar(int n, rmulti **z, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ rsub_rd(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `rsub_dr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsub_dr().
 @code{.c}
 rvec_sub_dvec_rscalar(n, z, x, y);
 @endcode
 @see rsub_dr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `rsub_dr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsub_dr() に従う。
 @code{.c}
 rvec_sub_dvec_rscalar(n, z, x, y);
 @endcode
 @see rsub_dr()
 @endif
 */
void rvec_sub_dvec_rscalar(int n, rmulti **z, double *x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ rsub_dr(z[i],x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `rsub_rr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsub_rr().
 @code{.c}
 rvec_sub_rscalar_rvec(n, z, x, y);
 @endcode
 @see rsub_rr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `rsub_rr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsub_rr() に従う。
 @code{.c}
 rvec_sub_rscalar_rvec(n, z, x, y);
 @endcode
 @see rsub_rr()
 @endif
 */
void rvec_sub_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rsub_rr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `rsub_rd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsub_rd().
 @code{.c}
 rvec_sub_rscalar_dvec(n, z, x, y);
 @endcode
 @see rsub_rd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `rsub_rd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsub_rd() に従う。
 @code{.c}
 rvec_sub_rscalar_dvec(n, z, x, y);
 @endcode
 @see rsub_rd()
 @endif
 */
void rvec_sub_rscalar_dvec(int n, rmulti **z, rmulti *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ rsub_rd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `rsub_dr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsub_dr().
 @code{.c}
 rvec_sub_dscalar_rvec(n, z, x, y);
 @endcode
 @see rsub_dr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `rsub_dr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsub_dr() に従う。
 @code{.c}
 rvec_sub_dscalar_rvec(n, z, x, y);
 @endcode
 @see rsub_dr()
 @endif
 */
void rvec_sub_dscalar_rvec(int n, rmulti **z, double x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rsub_dr(z[i],x,y[i]); }
}

//////////////////////////////////////////////////////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `rmul_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmul_rr().
 @code{.c}
 rvec_mul_rvec_rvec(n, z, x, y);
 @endcode
 @see rmul_rr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `rmul_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmul_rr() に従う。
 @code{.c}
 rvec_mul_rvec_rvec(n, z, x, y);
 @endcode
 @see rmul_rr()
 @endif
 */
void rvec_mul_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rmul_rr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `rmul_rd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmul_rd().
 @code{.c}
 rvec_mul_rvec_dvec(n, z, x, y);
 @endcode
 @see rmul_rd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `rmul_rd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmul_rd() に従う。
 @code{.c}
 rvec_mul_rvec_dvec(n, z, x, y);
 @endcode
 @see rmul_rd()
 @endif
 */
void rvec_mul_rvec_dvec(int n, rmulti **z, rmulti **x, double *y)
{
  int i;
  for(i=0; i<n; i++){ rmul_rd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `rmul_dr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmul_dr().
 @code{.c}
 rvec_mul_dvec_rvec(n, z, x, y);
 @endcode
 @see rmul_dr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `rmul_dr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmul_dr() に従う。
 @code{.c}
 rvec_mul_dvec_rvec(n, z, x, y);
 @endcode
 @see rmul_dr()
 @endif
 */
void rvec_mul_dvec_rvec(int n, rmulti **z, double *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rmul_dr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `rmul_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmul_rr().
 @code{.c}
 rvec_mul_rvec_rscalar(n, z, x, y);
 @endcode
 @see rmul_rr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `rmul_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmul_rr() に従う。
 @code{.c}
 rvec_mul_rvec_rscalar(n, z, x, y);
 @endcode
 @see rmul_rr()
 @endif
 */
void rvec_mul_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ rmul_rr(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `rmul_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmul_rd().
 @code{.c}
 rvec_mul_rvec_dscalar(n, z, x, y);
 @endcode
 @see rmul_rd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `rmul_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmul_rd() に従う。
 @code{.c}
 rvec_mul_rvec_dscalar(n, z, x, y);
 @endcode
 @see rmul_rd()
 @endif
 */
void rvec_mul_rvec_dscalar(int n, rmulti **z, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ rmul_rd(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `rmul_dr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmul_dr().
 @code{.c}
 rvec_mul_dvec_rscalar(n, z, x, y);
 @endcode
 @see rmul_dr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `rmul_dr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmul_dr() に従う。
 @code{.c}
 rvec_mul_dvec_rscalar(n, z, x, y);
 @endcode
 @see rmul_dr()
 @endif
 */
void rvec_mul_dvec_rscalar(int n, rmulti **z, double *x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ rmul_dr(z[i],x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `rmul_rr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmul_rr().
 @code{.c}
 rvec_mul_rscalar_rvec(n, z, x, y);
 @endcode
 @see rmul_rr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `rmul_rr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmul_rr() に従う。
 @code{.c}
 rvec_mul_rscalar_rvec(n, z, x, y);
 @endcode
 @see rmul_rr()
 @endif
 */
void rvec_mul_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rmul_rr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `rmul_rd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmul_rd().
 @code{.c}
 rvec_mul_rscalar_dvec(n, z, x, y);
 @endcode
 @see rmul_rd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `rmul_rd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmul_rd() に従う。
 @code{.c}
 rvec_mul_rscalar_dvec(n, z, x, y);
 @endcode
 @see rmul_rd()
 @endif
 */
void rvec_mul_rscalar_dvec(int n, rmulti **z, rmulti *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ rmul_rd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `rmul_dr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmul_dr().
 @code{.c}
 rvec_mul_dscalar_rvec(n, z, x, y);
 @endcode
 @see rmul_dr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `rmul_dr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmul_dr() に従う。
 @code{.c}
 rvec_mul_dscalar_rvec(n, z, x, y);
 @endcode
 @see rmul_dr()
 @endif
 */
void rvec_mul_dscalar_rvec(int n, rmulti **z, double x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rmul_dr(z[i],x,y[i]); }
}


//////////////////////////////////////////////////////////

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `rdiv_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rdiv_rr().
 @code{.c}
 rvec_div_rvec_rvec(n, z, x, y);
 @endcode
 @see rdiv_rr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `rdiv_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rdiv_rr() に従う。
 @code{.c}
 rvec_div_rvec_rvec(n, z, x, y);
 @endcode
 @see rdiv_rr()
 @endif
 */
void rvec_div_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rdiv_rr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `rdiv_rd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rdiv_rd().
 @code{.c}
 rvec_div_rvec_dvec(n, z, x, y);
 @endcode
 @see rdiv_rd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `rdiv_rd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rdiv_rd() に従う。
 @code{.c}
 rvec_div_rvec_dvec(n, z, x, y);
 @endcode
 @see rdiv_rd()
 @endif
 */
void rvec_div_rvec_dvec(int n, rmulti **z, rmulti **x, double *y)
{
  int i;
  for(i=0; i<n; i++){ rdiv_rd(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `rdiv_dr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rdiv_dr().
 @code{.c}
 rvec_div_dvec_rvec(n, z, x, y);
 @endcode
 @see rdiv_dr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `rdiv_dr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rdiv_dr() に従う。
 @code{.c}
 rvec_div_dvec_rvec(n, z, x, y);
 @endcode
 @see rdiv_dr()
 @endif
 */
void rvec_div_dvec_rvec(int n, rmulti **z, double *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rdiv_dr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `rdiv_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rdiv_rr().
 @code{.c}
 rvec_div_rvec_rscalar(n, z, x, y);
 @endcode
 @see rdiv_rr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `rdiv_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rdiv_rr() に従う。
 @code{.c}
 rvec_div_rvec_rscalar(n, z, x, y);
 @endcode
 @see rdiv_rr()
 @endif
 */
void rvec_div_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ rdiv_rr(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `rdiv_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rdiv_rd().
 @code{.c}
 rvec_div_rvec_dscalar(n, z, x, y);
 @endcode
 @see rdiv_rd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `rdiv_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rdiv_rd() に従う。
 @code{.c}
 rvec_div_rvec_dscalar(n, z, x, y);
 @endcode
 @see rdiv_rd()
 @endif
 */
void rvec_div_rvec_dscalar(int n, rmulti **z, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ rdiv_rd(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `rdiv_dr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rdiv_dr().
 @code{.c}
 rvec_div_dvec_rscalar(n, z, x, y);
 @endcode
 @see rdiv_dr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `rdiv_dr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rdiv_dr() に従う。
 @code{.c}
 rvec_div_dvec_rscalar(n, z, x, y);
 @endcode
 @see rdiv_dr()
 @endif
 */
void rvec_div_dvec_rscalar(int n, rmulti **z, double *x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ rdiv_dr(z[i],x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `rdiv_rr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rdiv_rr().
 @code{.c}
 rvec_div_rscalar_rvec(n, z, x, y);
 @endcode
 @see rdiv_rr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `rdiv_rr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rdiv_rr() に従う。
 @code{.c}
 rvec_div_rscalar_rvec(n, z, x, y);
 @endcode
 @see rdiv_rr()
 @endif
 */
void rvec_div_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rdiv_rr(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `rdiv_rd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rdiv_rd().
 @code{.c}
 rvec_div_rscalar_dvec(n, z, x, y);
 @endcode
 @see rdiv_rd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `rdiv_rd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rdiv_rd() に従う。
 @code{.c}
 rvec_div_rscalar_dvec(n, z, x, y);
 @endcode
 @see rdiv_rd()
 @endif
 */
void rvec_div_rscalar_dvec(int n, rmulti **z, rmulti *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ rdiv_rd(z[i],x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `rdiv_dr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rdiv_dr().
 @code{.c}
 rvec_div_dscalar_rvec(n, z, x, y);
 @endcode
 @see rdiv_dr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `rdiv_dr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rdiv_dr() に従う。
 @code{.c}
 rvec_div_dscalar_rvec(n, z, x, y);
 @endcode
 @see rdiv_dr()
 @endif
 */
void rvec_div_dscalar_rvec(int n, rmulti **z, double x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rdiv_dr(z[i],x,y[i]); }
}


//////////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `radd_mul_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow radd_mul_rr().
 @code{.c}
 rvec_add_mul_rvec_rvec(n, z, x, y);
 @endcode
 @see radd_mul_rr()
 @else
 @brief `0 <= i < n` の各添字で `radd_mul_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは radd_mul_rr() に従う。
 @code{.c}
 rvec_add_mul_rvec_rvec(n, z, x, y);
 @endcode
 @see radd_mul_rr()
 @endif
 */
void rvec_add_mul_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ radd_mul_rr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `radd_mul_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow radd_mul_rr().
 @code{.c}
 rvec_add_mul_rvec_rscalar(n, z, x, y);
 @endcode
 @see radd_mul_rr()
 @else
 @brief `0 <= i < n` の各添字で `radd_mul_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは radd_mul_rr() に従う。
 @code{.c}
 rvec_add_mul_rvec_rscalar(n, z, x, y);
 @endcode
 @see radd_mul_rr()
 @endif
 */
void rvec_add_mul_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ radd_mul_rr(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `radd_mul_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow radd_mul_rd().
 @code{.c}
 rvec_add_mul_rvec_dscalar(n, z, x, y);
 @endcode
 @see radd_mul_rd()
 @else
 @brief `0 <= i < n` の各添字で `radd_mul_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは radd_mul_rd() に従う。
 @code{.c}
 rvec_add_mul_rvec_dscalar(n, z, x, y);
 @endcode
 @see radd_mul_rd()
 @endif
 */
void rvec_add_mul_rvec_dscalar(int n, rmulti **z, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ radd_mul_rd(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rsub_mul_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsub_mul_rr().
 @code{.c}
 rvec_sub_mul_rvec_rvec(n, z, x, y);
 @endcode
 @see rsub_mul_rr()
 @else
 @brief `0 <= i < n` の各添字で `rsub_mul_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsub_mul_rr() に従う。
 @code{.c}
 rvec_sub_mul_rvec_rvec(n, z, x, y);
 @endcode
 @see rsub_mul_rr()
 @endif
 */
void rvec_sub_mul_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ rsub_mul_rr(z[i],x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rsub_mul_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsub_mul_rr().
 @code{.c}
 rvec_sub_mul_rvec_rscalar(n, z, x, y);
 @endcode
 @see rsub_mul_rr()
 @else
 @brief `0 <= i < n` の各添字で `rsub_mul_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsub_mul_rr() に従う。
 @code{.c}
 rvec_sub_mul_rvec_rscalar(n, z, x, y);
 @endcode
 @see rsub_mul_rr()
 @endif
 */
void rvec_sub_mul_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){ rsub_mul_rr(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rsub_mul_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] z Initial value and updated result.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rsub_mul_rd().
 @code{.c}
 rvec_sub_mul_rvec_dscalar(n, z, x, y);
 @endcode
 @see rsub_mul_rd()
 @else
 @brief `0 <= i < n` の各添字で `rsub_mul_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] z 初期値と更新結果。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rsub_mul_rd() に従う。
 @code{.c}
 rvec_sub_mul_rvec_dscalar(n, z, x, y);
 @endcode
 @see rsub_mul_rd()
 @endif
 */
void rvec_sub_mul_rvec_dscalar(int n, rmulti **z, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ rsub_mul_rd(z[i],x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rabs_sub_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rabs_sub_rr().
 @code{.c}
 rvec_abs_sub_rvec_rvec(n, z, x, y);
 @endcode
 @see rabs_sub_rr()
 @else
 @brief `0 <= i < n` の各添字で `rabs_sub_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rabs_sub_rr() に従う。
 @code{.c}
 rvec_abs_sub_rvec_rvec(n, z, x, y);
 @endcode
 @see rabs_sub_rr()
 @endif
 */
void rvec_abs_sub_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){
    rabs_sub_rr(z[i],x[i],y[i]);
  }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rabs_sub_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rabs_sub_rr().
 @code{.c}
 rvec_abs_sub_rvec_rscalar(n, z, x, y);
 @endcode
 @see rabs_sub_rr()
 @else
 @brief `0 <= i < n` の各添字で `rabs_sub_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rabs_sub_rr() に従う。
 @code{.c}
 rvec_abs_sub_rvec_rscalar(n, z, x, y);
 @endcode
 @see rabs_sub_rr()
 @endif
 */
void rvec_abs_sub_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y)
{
  int i;
  for(i=0; i<n; i++){
    rabs_sub_rr(z[i],x[i],y);
  }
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
 rvec_mul_rmat_rvec(m, n, y, A, LDA, x);
 @endcode
 @see rset_zero(), radd_mul_rr(), rvec_copy_rvec()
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
 rvec_mul_rmat_rvec(m, n, y, A, LDA, x);
 @endcode
 @see rset_zero(), radd_mul_rr(), rvec_copy_rvec()
 @endif
 */
void rvec_mul_rmat_rvec(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x)
{
  int i,j;
  rmulti **z=NULL;
  RVAp(z,y,m);
  for(i=0; i<m; i++){
    rset_zero(z[i]); // z=0
    for(j=0; j<n; j++){
      radd_mul_rr(z[i],MAT(A,i,j,LDA),x[j]); // z+=A*x
    }
  }
  rvec_copy_rvec(m,y,z); // y=z
  RVF(z,m);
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
 rvec_add_lintr(m, n, y, A, LDA, x);
 @endcode
 @see rset_r(), radd_mul_rr(), rvec_copy_rvec()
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
 rvec_add_lintr(m, n, y, A, LDA, x);
 @endcode
 @see rset_r(), radd_mul_rr(), rvec_copy_rvec()
 @endif
 */
void rvec_add_lintr(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x)
{
  int i,j;
  rmulti **z=NULL;
  RVAp(z,y,m);
  for(i=0; i<m; i++){
    rset_r(z[i],y[i]); // z=y
    for(j=0; j<n; j++){
      radd_mul_rr(z[i],MAT(A,i,j,LDA),x[j]); // z+=A*x
    }
  }
  rvec_copy_rvec(m,y,z); // y=z
  RVF(z,m);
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
 rvec_sub_lintr(m, n, y, A, LDA, x);
 @endcode
 @see rset_r(), rsub_mul_rr(), rvec_copy_rvec()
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
 rvec_sub_lintr(m, n, y, A, LDA, x);
 @endcode
 @see rset_r(), rsub_mul_rr(), rvec_copy_rvec()
 @endif
 */
void rvec_sub_lintr(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x)
{
  int i,j;
  rmulti **z=NULL;
  RVAp(z,y,m);
  for(i=0; i<m; i++){
    rset_r(z[i],y[i]); // z=y
    for(j=0; j<n; j++){
      rsub_mul_rr(z[i],MAT(A,i,j,LDA),x[j]); // z-=A*x
    }
  }
  rvec_copy_rvec(m,y,z); // y=z
  RVF(z,m);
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
 rvec_lintr_t(m, n, y, A, LDA, x);
 @endcode
 @see rset_zero(), radd_mul_rr(), rvec_copy_rvec()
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
 rvec_lintr_t(m, n, y, A, LDA, x);
 @endcode
 @see rset_zero(), radd_mul_rr(), rvec_copy_rvec()
 @endif
 */
void rvec_lintr_t(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x)
{
  int i,j;
  rmulti **z=NULL;
  RVAp(z,y,n);
  for(j=0; j<n; j++){
    rset_zero(z[j]); // z=0
    for(i=0; i<m; i++){
      radd_mul_rr(z[j],MAT(A,i,j,LDA),x[i]); // z=A'*x
    }
  }
  rvec_copy_rvec(n,y,z); // y=z
  RVF(z,n);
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
 rvec_add_lintr_t(m, n, y, A, LDA, x);
 @endcode
 @see rset_r(), radd_mul_rr(), rvec_copy_rvec()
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
 rvec_add_lintr_t(m, n, y, A, LDA, x);
 @endcode
 @see rset_r(), radd_mul_rr(), rvec_copy_rvec()
 @endif
 */
void rvec_add_lintr_t(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x)
{
  int i,j;
  rmulti **z=NULL;
  RVAp(z,y,n);
  for(j=0; j<n; j++){
    rset_r(z[j],y[j]); // z=y
    for(i=0; i<m; i++){
      radd_mul_rr(z[j],MAT(A,i,j,LDA),x[i]); // z+=A'*x
    }
  }
  rvec_copy_rvec(n,y,z); // y=z
  RVF(z,n);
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
 rvec_sub_lintr_t(m, n, y, A, LDA, x);
 @endcode
 @see rset_r(), rsub_mul_rr(), rvec_copy_rvec()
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
 rvec_sub_lintr_t(m, n, y, A, LDA, x);
 @endcode
 @see rset_r(), rsub_mul_rr(), rvec_copy_rvec()
 @endif
 */
void rvec_sub_lintr_t(int m, int n, rmulti **y, rmulti **A, int LDA, rmulti **x)
{
  int i,j;
  rmulti **z=NULL;
  RVAp(z,y,n);
  for(j=0; j<n; j++){
    rset_r(z[j],y[j]); // z=y
    for(i=0; i<m; i++){
      rsub_mul_rr(z[j],MAT(A,i,j,LDA),x[i]); // z-=A'*x
    }
  }
  rvec_copy_rvec(n,y,z); // y=z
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
 rsum_rvec(value, n, x);
 @endcode
 @see rset_zero(), radd_rr()
 @else
 @brief 要素の総和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rsum_rvec(value, n, x);
 @endcode
 @see rset_zero(), radd_rr()
 @endif
 */
void rsum_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  rset_zero(value);
  for(i=0; i<n; i++){ radd_rr(value,value,x[i]); }
}

/**
 @if en
 @brief Sum of magnitudes.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rsum_abs_rvec(value, n, x);
 @endcode
 @see rset_zero(), radd_abs_r()
 @else
 @brief 絶対値の総和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rsum_abs_rvec(value, n, x);
 @endcode
 @see rset_zero(), radd_abs_r()
 @endif
 */
void rsum_abs_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  rset_zero(value); // value=0
  for(i=0; i<n; i++){ radd_abs_r(value,x[i]); } // value+=abs(x[i])
}

/**
 @if en
 @brief Sum of squared magnitudes.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rsum_pow2_abs_rvec(value, n, x);
 @endcode
 @see rset_zero(), radd_mul_rr()
 @else
 @brief 絶対値の二乗和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rsum_pow2_abs_rvec(value, n, x);
 @endcode
 @see rset_zero(), radd_mul_rr()
 @endif
 */
void rsum_pow2_abs_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  rset_zero(value);
  for(i=0; i<n; i++){ radd_mul_rr(value,x[i],x[i]); }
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
 rinnprod_rvec_rvec(value, n, x, y);
 @endcode
 @see rset_zero(), radd_mul_rr()
 @else
 @brief 内積。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rinnprod_rvec_rvec(value, n, x, y);
 @endcode
 @see rset_zero(), radd_mul_rr()
 @endif
 */
void rinnprod_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y)
{
  int i;
  rset_zero(value);
  for(i=0; i<n; i++){ radd_mul_rr(value,x[i],y[i]); }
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
 rsum_abs_sub_rvec_rvec(value, n, x, y);
 @endcode
 @see rset_zero(), rsub_rr(), radd_abs_r()
 @else
 @brief 差の絶対値の総和。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rsum_abs_sub_rvec_rvec(value, n, x, y);
 @endcode
 @see rset_zero(), rsub_rr(), radd_abs_r()
 @endif
 */
void rsum_abs_sub_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y)
{
  int i;
  rmulti *a=NULL;
  RAp(a,value);
  rset_zero(value); // value=0
  for(i=0; i<n; i++){
    rsub_rr(a,x[i],y[i]); // a=x[i]-y[i]
    radd_abs_r(value,a); // value+=abs(x[i]-y[i])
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
 rmax_rvec(value, n, x);
 @endcode
 @see rset_r(), gt_rr()
 @else
 @brief 最大要素。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmax_rvec(value, n, x);
 @endcode
 @see rset_r(), gt_rr()
 @endif
 */
void rmax_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  rset_r(value,x[0]);      // value=x[0]
  for(i=1; i<n; i++){
    if(gt_rr(x[i],value)){ // x[i]>value
      rset_r(value,x[i]);  // value=x[i]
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
 rmax_abs_rvec(value, n, x);
 @endcode
 @see rabs_r(), gt_rr(), rset_r()
 @else
 @brief 絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmax_abs_rvec(value, n, x);
 @endcode
 @see rabs_r(), gt_rr(), rset_r()
 @endif
 */
void rmax_abs_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  rmulti *a=NULL;
  RAp(a,value);
  rabs_r(value,x[0]);   // value=abs(x[0])
  for(i=1; i<n; i++){
    rabs_r(a,x[i]);     // a=abs(x[i])
    if(gt_rr(a,value)){    // a>value
      rset_r(value,a); // value=a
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
 @param[out] I Index of the extremum.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmax_abs_rvec_index(value, n, x, I);
 @endcode
 @see rabs_r(), gt_rr(), rset_r()
 @else
 @brief 絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 極値の添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmax_abs_rvec_index(value, n, x, I);
 @endcode
 @see rabs_r(), gt_rr(), rset_r()
 @endif
 */
void rmax_abs_rvec_index(rmulti *value, int n, rmulti **x, int *I)
{
  int i;
  rmulti *a=NULL;
  RAp(a,value);
  rabs_r(value,x[0]);       // value=abs(x[0])
  if(I!=NULL){ (*I)=0; }     // I=i
  for(i=1; i<n; i++){
    rabs_r(a,x[i]);         // value=abs(x[i])
    if(gt_rr(a,value)){        // a>value
      rset_r(value,a);        // value=a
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
 rmax_abs_sub_rvec_rvec(value, n, x, y);
 @endcode
 @see rsub_rr(), rabs_r(), gt_rr(), rset_r()
 @else
 @brief 差の絶対値の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmax_abs_sub_rvec_rvec(value, n, x, y);
 @endcode
 @see rsub_rr(), rabs_r(), gt_rr(), rset_r()
 @endif
 */
void rmax_abs_sub_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y)
{
  int i;
  rmulti *a=NULL;
  RAp(a,value);
  rsub_rr(a,x[0],y[0]);   // a=x[0]-y[0]
  rabs_r(value,a);       // value=abs(x[0]-y[0])
  for(i=1; i<n; i++){
    rsub_rr(a,x[i],y[i]); // a=x[i]-y[i]
    rabs_r(a,a);         // a=abs(x[i]-y[i])
    if(gt_rr(a,value)){
      rset_r(value,a);  // value=a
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
 rmin_rvec(value, n, x);
 @endcode
 @see rset_r(), lt_rr()
 @else
 @brief 最小要素。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmin_rvec(value, n, x);
 @endcode
 @see rset_r(), lt_rr()
 @endif
 */
void rmin_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  rset_r(value,x[0]);      // value=x[0]
  for(i=1; i<n; i++){
    if(lt_rr(x[i],value)){ // x[i]<value
      rset_r(value,x[i]);  // value=x[i]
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
 rmin_abs_rvec(value, n, x);
 @endcode
 @see rabs_r(), lt_rr(), rset_r()
 @else
 @brief 絶対値の最小値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmin_abs_rvec(value, n, x);
 @endcode
 @see rabs_r(), lt_rr(), rset_r()
 @endif
 */
void rmin_abs_rvec(rmulti *value, int n, rmulti **x)
{
  int i;
  rmulti *a=NULL;
  RAp(a,value);
  rabs_r(value,x[0]);       // value=abs(x[0])
  for(i=1; i<n; i++){
    rabs_r(a,x[i]);         // value=abs(x[i])
    if(lt_rr(a,value)){     // a<value
      rset_r(value,a);     // value=a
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
 @param[out] I Index of the extremum.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmin_abs_rvec_index(value, n, x, I);
 @endcode
 @see rabs_r(), lt_rr(), rset_r()
 @else
 @brief 絶対値の最小値。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 極値の添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmin_abs_rvec_index(value, n, x, I);
 @endcode
 @see rabs_r(), lt_rr(), rset_r()
 @endif
 */
void rmin_abs_rvec_index(rmulti *value, int n, rmulti **x, int *I)
{
  int i;
  rmulti *a=NULL;
  RAp(a,value);
  rabs_r(value,x[0]);       // value=abs(x[0])
  if(I!=NULL){ (*I)=0; }     // I=i
  for(i=1; i<n; i++){
    rabs_r(a,x[i]);         // value=abs(x[i])
    if(lt_rr(a,value)){        // a<value
      rset_r(value,a);     // value=a
      if(I!=NULL){ (*I)=i; } // I=i
    }
  }
  RF(a);
}

/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `rpow_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rpow_rr().
 @code{.c}
 rvec_pow_rvec_rvec(n, z, x, y);
 @endcode
 @see rpow_rr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `rpow_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rpow_rr() に従う。
 @code{.c}
 rvec_pow_rvec_rvec(n, z, x, y);
 @endcode
 @see rpow_rr()
 @endif
 */
void rvec_pow_rvec_rvec(int n, rmulti **z, rmulti **x, rmulti **y){ int i; for(i=0; i<n; i++){ rpow_rr(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `rpow_rd(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rpow_rd().
 @code{.c}
 rvec_pow_rvec_dvec(n, z, x, y);
 @endcode
 @see rpow_rd()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `rpow_rd(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rpow_rd() に従う。
 @code{.c}
 rvec_pow_rvec_dvec(n, z, x, y);
 @endcode
 @see rpow_rd()
 @endif
 */
void rvec_pow_rvec_dvec(int n, rmulti **z, rmulti **x, double  *y){ int i; for(i=0; i<n; i++){ rpow_rd(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `rpow_dr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rpow_dr().
 @code{.c}
 rvec_pow_dvec_rvec(n, z, x, y);
 @endcode
 @see rpow_dr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `rpow_dr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rpow_dr() に従う。
 @code{.c}
 rvec_pow_dvec_rvec(n, z, x, y);
 @endcode
 @see rpow_dr()
 @endif
 */
void rvec_pow_dvec_rvec(int n, rmulti **z, double  *x, rmulti **y){ int i; for(i=0; i<n; i++){ rpow_dr(z[i],x[i],y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `rpow_ri(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rpow_ri().
 @code{.c}
 rvec_pow_rvec_iscalar(n, z, x, y);
 @endcode
 @see rpow_ri()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `rpow_ri(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rpow_ri() に従う。
 @code{.c}
 rvec_pow_rvec_iscalar(n, z, x, y);
 @endcode
 @see rpow_ri()
 @endif
 */
void rvec_pow_rvec_iscalar(int n, rmulti **z, rmulti **x, int     y){ int i; for(i=0; i<n; i++){ rpow_ri(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `rpow_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rpow_rr().
 @code{.c}
 rvec_pow_rvec_rscalar(n, z, x, y);
 @endcode
 @see rpow_rr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `rpow_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rpow_rr() に従う。
 @code{.c}
 rvec_pow_rvec_rscalar(n, z, x, y);
 @endcode
 @see rpow_rr()
 @endif
 */
void rvec_pow_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti *y){ int i; for(i=0; i<n; i++){ rpow_rr(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `rpow_rd(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rpow_rd().
 @code{.c}
 rvec_pow_rvec_dscalar(n, z, x, y);
 @endcode
 @see rpow_rd()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `rpow_rd(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rpow_rd() に従う。
 @code{.c}
 rvec_pow_rvec_dscalar(n, z, x, y);
 @endcode
 @see rpow_rd()
 @endif
 */
void rvec_pow_rvec_dscalar(int n, rmulti **z, rmulti **x, double  y){ int i; for(i=0; i<n; i++){ rpow_rd(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `rpow_dr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rpow_dr().
 @code{.c}
 rvec_pow_dvec_rscalar(n, z, x, y);
 @endcode
 @see rpow_dr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `rpow_dr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rpow_dr() に従う。
 @code{.c}
 rvec_pow_dvec_rscalar(n, z, x, y);
 @endcode
 @see rpow_dr()
 @endif
 */
void rvec_pow_dvec_rscalar(int n, rmulti **z, double  *x, rmulti *y){ int i; for(i=0; i<n; i++){ rpow_dr(z[i],x[i],y); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `rpow_rr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rpow_rr().
 @code{.c}
 rvec_pow_rscalar_rvec(n, z, x, y);
 @endcode
 @see rpow_rr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `rpow_rr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rpow_rr() に従う。
 @code{.c}
 rvec_pow_rscalar_rvec(n, z, x, y);
 @endcode
 @see rpow_rr()
 @endif
 */
void rvec_pow_rscalar_rvec(int n, rmulti **z, rmulti *x, rmulti **y){ int i; for(i=0; i<n; i++){ rpow_rr(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `rpow_rd(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rpow_rd().
 @code{.c}
 rvec_pow_rscalar_dvec(n, z, x, y);
 @endcode
 @see rpow_rd()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `rpow_rd(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rpow_rd() に従う。
 @code{.c}
 rvec_pow_rscalar_dvec(n, z, x, y);
 @endcode
 @see rpow_rd()
 @endif
 */
void rvec_pow_rscalar_dvec(int n, rmulti **z, rmulti *x, double  *y){ int i; for(i=0; i<n; i++){ rpow_rd(z[i],x,y[i]); } }
/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `rpow_dr(z[i],x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rpow_dr().
 @code{.c}
 rvec_pow_dscalar_rvec(n, z, x, y);
 @endcode
 @see rpow_dr()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `rpow_dr(z[i],x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rpow_dr() に従う。
 @code{.c}
 rvec_pow_dscalar_rvec(n, z, x, y);
 @endcode
 @see rpow_dr()
 @endif
 */
void rvec_pow_dscalar_rvec(int n, rmulti **z, double  x, rmulti **y){ int i; for(i=0; i<n; i++){ rpow_dr(z[i],x,y[i]); } }

/**
 @if en
 @brief Elementwise log2 of the magnitude.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rvec_log2_abs_rvec(n, y, x);
 @endcode
 @see rabs_r(), rlog2_r()
 @else
 @brief 要素別に絶対値の底 2 の対数を計算。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_log2_abs_rvec(n, y, x);
 @endcode
 @see rabs_r(), rlog2_r()
 @endif
 */
void rvec_log2_abs_rvec(int n, rmulti **y, rmulti **x)
{
  int i;
  rmulti *a=NULL;
  RAP(a,y,n);
  for(i=0; i<n; i++){
    rabs_r(a,x[i]);
    rlog2_r(y[i],a);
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
 rvec_normalize_rvec(n, y, x);
 @endcode
 @see rnorm2_rvec(), rinv_r(), rvec_mul_rvec_rscalar()
 @else
 @brief ノルムの逆数を掛けて正規化。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 rvec_normalize_rvec(n, y, x);
 @endcode
 @see rnorm2_rvec(), rinv_r(), rvec_mul_rvec_rscalar()
 @endif
 */
void rvec_normalize_rvec(int n, rmulti **y, rmulti **x)
{
  rmulti *a=NULL;
  RAP(a,y,n);
  rnorm2_rvec(a,n,x);   // a=sqrt(x'*x)
  rinv_r(a,a);           // a=1/sqrt(x'*x)
  rvec_mul_rvec_rscalar(n,y,x,a); // y=x/sqrt(x'*x)
  RF(a);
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
 rvec_normalize_sgn_rvec(n, y, x);
 @endcode
 @see rmax_abs_rvec_index(), rnorm2_rvec(), rinv_r(), ris_negative(), rneg_r()
 @else
 @brief 方向と符号を正規化。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 rvec_normalize_sgn_rvec(n, y, x);
 @endcode
 @see rmax_abs_rvec_index(), rnorm2_rvec(), rinv_r(), ris_negative(), rneg_r()
 @endif
 */
void rvec_normalize_sgn_rvec(int n, rmulti **y, rmulti **x)
{
  int k=-1;
  rmulti *a=NULL;
  RAP(a,y,n);
  rmax_abs_rvec_index(a,n,x,&k);        // a=abs(x[k])
  rnorm2_rvec(a,n,x);                   // a=sqrt(x'*x)
  rinv_r(a,a);                           // a=1/a
  if(ris_negative(x[k])){ rneg_r(a,a); } // a=-a
  rvec_mul_rvec_rscalar(n,y,x,a);                 // y=x/sqrt(x'*x)
  RF(a);
}

/**
 @if en
 @brief Remove the projection onto a unit vector.
 @param[in] n Positive element count.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rvec_orthogonalize(n, y, x);
 @endcode
 @see rinnprod_rvec_rvec(), rvec_sub_mul_rvec_rscalar()
 @else
 @brief 単位ベクトル方向の射影を除去。
 @param[in] n 正の要素数。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rvec_orthogonalize(n, y, x);
 @endcode
 @see rinnprod_rvec_rvec(), rvec_sub_mul_rvec_rscalar()
 @endif
 */
void rvec_orthogonalize(int n, rmulti **y, rmulti **x)
{
  rmulti *a=NULL;
  RAP(a,y,n);
  rinnprod_rvec_rvec(a,n,x,y);    // a=x'*y
  rvec_sub_mul_rvec_rscalar(n,y,x,a);  // y-=x*a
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
 rnorm2_rvec(value, n, x);
 @endcode
 @see rsum_pow2_abs_rvec(), rsqrt_r()
 @else
 @brief ユークリッドノルム。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rnorm2_rvec(value, n, x);
 @endcode
 @see rsum_pow2_abs_rvec(), rsqrt_r()
 @endif
 */
void rnorm2_rvec(rmulti *value, int n, rmulti **x)
{
  rsum_pow2_abs_rvec(value,n,x); // value=sum(x.^2)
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
 raverage_rvec(value, n, x);
 @endcode
 @see rsum_rvec(), rdiv_rd()
 @else
 @brief 算術平均（総和を n で除算）。
 @param[out] value 結果 value の格納先。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 raverage_rvec(value, n, x);
 @endcode
 @see rsum_rvec(), rdiv_rd()
 @endif
 */
void raverage_rvec(rmulti *value, int n, rmulti **x)
{
  rsum_rvec(value,n,x);
  rdiv_rd(value,value,n);
}

/**
 @if en
 @brief Maximum ratio of magnitudes.
 @param[out] value Result storage for value.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmax_div_abs_rvec_rvec(value, n, x, y);
 @endcode
 @see rdiv_rr(), rabs_r(), gt_rr(), rset_r()
 @else
 @brief 絶対値の比の最大値。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmax_div_abs_rvec_rvec(value, n, x, y);
 @endcode
 @see rdiv_rr(), rabs_r(), gt_rr(), rset_r()
 @endif
 */
void rmax_div_abs_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y)
{
  int i=0;
  rmulti *a=NULL;
  RAp(a,value);
  rdiv_rr(a,x[i],y[i]);   // value=x[0]/y[0]
  rabs_r(value,a);       // value=abs(x[0]/y[0])
  for(i=1; i<n; i++){
    rdiv_rr(a,x[i],y[i]); // a=x[i]/y[i]
    rabs_r(a,a);         // a=abs(x[i]/y[i])
    if(gt_rr(a,value)){
      rset_r(value,a);     // value=a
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
 rdcos_rvec_rvec(value, n, x, y);
 @endcode
 @see rnorm2_rvec(), rmul_rr(), rinnprod_rvec_rvec(), rdiv_rr()
 @else
 @brief 方向余弦。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 rdcos_rvec_rvec(value, n, x, y);
 @endcode
 @see rnorm2_rvec(), rmul_rr(), rinnprod_rvec_rvec(), rdiv_rr()
 @endif
 */
void rdcos_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y)
{
  rmulti *a=NULL,*b=NULL;
  RAp(a,value); RAp(b,value);
  rnorm2_rvec(a,n,x); // a=sqrt(x'*x)
  rnorm2_rvec(b,n,y); // b=sqrt(y'*y)
  rmul_rr(a,a,b);       // a=sqrt(x'*x)*sqrt(y'*y)
  rinnprod_rvec_rvec(b,n,x,y); // b=x'*y
  rdiv_rr(value,b,a);   // valu=(x'*y)/sqrt(x'*x)/sqrt(y'*y)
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
 rdcos_abs_rvec_rvec(value, n, x, y);
 @endcode
 @see rdcos_rvec_rvec(), rabs_r()
 @else
 @brief 方向余弦の絶対値。
 @param[out] value 結果 value の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 rdcos_abs_rvec_rvec(value, n, x, y);
 @endcode
 @see rdcos_rvec_rvec(), rabs_r()
 @endif
 */
void rdcos_abs_rvec_rvec(rmulti *value, int n, rmulti **x, rmulti **y)
{
  rdcos_rvec_rvec(value,n,x,y);
  rabs_r(value,value);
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
 rangle_rvec_rvec(theta, n, x, y);
 @endcode
 @see rdcos_abs_rvec_rvec(), gt_rd(), rset_d(), racos_r()
 @else
 @brief 角度をラジアンで計算。
 @param[out] theta 結果 theta の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 rangle_rvec_rvec(theta, n, x, y);
 @endcode
 @see rdcos_abs_rvec_rvec(), gt_rd(), rset_d(), racos_r()
 @endif
 */
void rangle_rvec_rvec(rmulti *theta, int n, rmulti **x, rmulti **y)
{
  rmulti *a=NULL;
  RAp(a,theta);
  rdcos_abs_rvec_rvec(a,n,x,y); // a=abs(x'*y)/sqrt(x'*x)/sqrt(y'*y)
  if(gt_rd(a,1)){ rset_d(a,1); }
  racos_r(theta,a);         // theta=acos(dcos)
  RF(a);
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
 rdeg_angle_rvec_rvec(theta, n, x, y);
 @endcode
 @see rangle_rvec_rvec(), rmul_rd()
 @else
 @brief 角度を度単位で計算。
 @param[out] theta 結果 theta の格納先。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 rdeg_angle_rvec_rvec(theta, n, x, y);
 @endcode
 @see rangle_rvec_rvec(), rmul_rd()
 @endif
 */
void rdeg_angle_rvec_rvec(rmulti *theta, int n, rmulti **x, rmulti **y)
{
  rangle_rvec_rvec(theta,n,x,y);
  rmul_rd(theta,theta,(180.0/M_PI));
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `rmax2_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmax2_rr().
 @code{.c}
 rvec_max2_rvec_rvec(n, z, x, y);
 @endcode
 @see rmax2_rr()
 @else
 @brief `0 <= i < n` の各添字で `rmax2_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmax2_rr() に従う。
 @code{.c}
 rvec_max2_rvec_rvec(n, z, x, y);
 @endcode
 @see rmax2_rr()
 @endif
 */
void rvec_max2_rvec_rvec   (int n, rmulti **z, rmulti **x, rmulti **y){ int i; for(i=0; i<n; i++){ rmax2_rr(z[i],x[i],y[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `rmax2_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmax2_rr().
 @code{.c}
 rvec_max2_rvec_rscalar(n, z, x, y);
 @endcode
 @see rmax2_rr()
 @else
 @brief `0 <= i < n` の各添字で `rmax2_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmax2_rr() に従う。
 @code{.c}
 rvec_max2_rvec_rscalar(n, z, x, y);
 @endcode
 @see rmax2_rr()
 @endif
 */
void rvec_max2_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti  *y){ int i; for(i=0; i<n; i++){ rmax2_rr(z[i],x[i],y); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `rmin2_rr(z[i],x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmin2_rr().
 @code{.c}
 rvec_min2_rvec_rvec(n, z, x, y);
 @endcode
 @see rmin2_rr()
 @else
 @brief `0 <= i < n` の各添字で `rmin2_rr(z[i],x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmin2_rr() に従う。
 @code{.c}
 rvec_min2_rvec_rvec(n, z, x, y);
 @endcode
 @see rmin2_rr()
 @endif
 */
void rvec_min2_rvec_rvec   (int n, rmulti **z, rmulti **x, rmulti **y){ int i; for(i=0; i<n; i++){ rmin2_rr(z[i],x[i],y[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `rmin2_rr(z[i],x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rmin2_rr().
 @code{.c}
 rvec_min2_rvec_rscalar(n, z, x, y);
 @endcode
 @see rmin2_rr()
 @else
 @brief `0 <= i < n` の各添字で `rmin2_rr(z[i],x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rmin2_rr() に従う。
 @code{.c}
 rvec_min2_rvec_rscalar(n, z, x, y);
 @endcode
 @see rmin2_rr()
 @endif
 */
void rvec_min2_rvec_rscalar(int n, rmulti **z, rmulti **x, rmulti  *y){ int i; for(i=0; i<n; i++){ rmin2_rr(z[i],x[i],y); }}

/** @} */


////////////////////////////////////////////////////////////////////////

/** @name rmulti型の値の比較に関する関数 */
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
 int result = rvec_cmp(n, x, m, y);
 @endcode
 @see cmp_rr()
 @else
 @brief 格納順に要素を比較。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] m 寸法 m。
 @param[in] y 入力 y。
 @return 格納順に要素を比較（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `value`, `-1`, `+1`, `0`。
 @code{.c}
 int result = rvec_cmp(n, x, m, y);
 @endcode
 @see cmp_rr()
 @endif
 */
int rvec_cmp(int n, rmulti **x, int m, rmulti **y)
{
  int i,value;
  for(i=0; i<MIN2(n,m); i++){
    value=cmp_rr(x[i],y[i]);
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
 int result = rvec_eq(n, x, y);
 @endcode
 @see eq_rr()
 @else
 @brief 全要素対で `==` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `==` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = rvec_eq(n, x, y);
 @endcode
 @see eq_rr()
 @endif
 */
int rvec_eq(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!eq_rr(x[i],y[i])){ return 0; } }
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
 int result = rvec_gt(n, x, y);
 @endcode
 @see gt_rr()
 @else
 @brief 全要素対で `>` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `>` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = rvec_gt(n, x, y);
 @endcode
 @see gt_rr()
 @endif
 */
int rvec_gt(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!gt_rr(x[i],y[i])){ return 0; } }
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
 int result = rvec_ge(n, x, y);
 @endcode
 @see ge_rr()
 @else
 @brief 全要素対で `>=` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `>=` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = rvec_ge(n, x, y);
 @endcode
 @see ge_rr()
 @endif
 */
int rvec_ge(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!ge_rr(x[i],y[i])){ return 0; } }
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
 int result = rvec_lt(n, x, y);
 @endcode
 @see lt_rr()
 @else
 @brief 全要素対で `<` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `<` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = rvec_lt(n, x, y);
 @endcode
 @see lt_rr()
 @endif
 */
int rvec_lt(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!lt_rr(x[i],y[i])){ return 0; } }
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
 int result = rvec_le(n, x, y);
 @endcode
 @see le_rr()
 @else
 @brief 全要素対で `<=` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `<=` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = rvec_le(n, x, y);
 @endcode
 @see le_rr()
 @endif
 */
int rvec_le(int n, rmulti **x, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ if(!le_rr(x[i],y[i])){ return 0; } }
  return 1;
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
 int result = rvec_eq_d(n, x, y);
 @endcode
 @see eq_rd()
 @else
 @brief 全要素対で `==` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `==` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = rvec_eq_d(n, x, y);
 @endcode
 @see eq_rd()
 @endif
 */
int rvec_eq_d(int n, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ if(!eq_rd(x[i],y)){ return 0; } }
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
 int result = rvec_gt_d2(n, x, y);
 @endcode
 @see gt_rd()
 @else
 @brief 全要素対で `>` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `>` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = rvec_gt_d2(n, x, y);
 @endcode
 @see gt_rd()
 @endif
 */
int rvec_gt_d2(int n, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ if(!gt_rd(x[i],y)){ return 0; } }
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
 int result = rvec_ge_d2(n, x, y);
 @endcode
 @see ge_rd()
 @else
 @brief 全要素対で `>=` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `>=` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = rvec_ge_d2(n, x, y);
 @endcode
 @see ge_rd()
 @endif
 */
int rvec_ge_d2(int n, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ if(!ge_rd(x[i],y)){ return 0; } }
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
 int result = rvec_lt_d2(n, x, y);
 @endcode
 @see lt_rd()
 @else
 @brief 全要素対で `<` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `<` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = rvec_lt_d2(n, x, y);
 @endcode
 @see lt_rd()
 @endif
 */
int rvec_lt_d2(int n, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ if(!lt_rd(x[i],y)){ return 0; } }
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
 int result = rvec_le_d2(n, x, y);
 @endcode
 @see le_rd()
 @else
 @brief 全要素対で `<=` を判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 全要素対で `<=` を判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = rvec_le_d2(n, x, y);
 @endcode
 @see le_rd()
 @endif
 */
int rvec_le_d2(int n, rmulti **x, double y)
{
  int i;
  for(i=0; i<n; i++){ if(!le_rd(x[i],y)){ return 0; } }
  return 1;
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=ris_nan(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ris_nan().
 @code{.c}
 isnan_rvec(n, y, x);
 @endcode
 @see ris_nan()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=ris_nan(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ris_nan() に従う。
 @code{.c}
 isnan_rvec(n, y, x);
 @endcode
 @see ris_nan()
 @endif
 */
void isnan_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=ris_nan(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=ris_inf(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ris_inf().
 @code{.c}
 isinf_rvec(n, y, x);
 @endcode
 @see ris_inf()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=ris_inf(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ris_inf() に従う。
 @code{.c}
 isinf_rvec(n, y, x);
 @endcode
 @see ris_inf()
 @endif
 */
void isinf_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=ris_inf(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=ris_finite(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ris_finite().
 @code{.c}
 isfinite_rvec(n, y, x);
 @endcode
 @see ris_finite()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=ris_finite(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ris_finite() に従う。
 @code{.c}
 isfinite_rvec(n, y, x);
 @endcode
 @see ris_finite()
 @endif
 */
void isfinite_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=ris_finite(x[i]); }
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
 isnumber_rvec(n, y, x);
 @endcode
 @see isfinite_rvec()
 @else
 @brief 要素ごとの数値判定を格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 isnumber_rvec(n, y, x);
 @endcode
 @see isfinite_rvec()
 @endif
 */
void isnumber_rvec(int n, int *y, rmulti **x)
{
  isfinite_rvec(n, y, x);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=ris_zero(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ris_zero().
 @code{.c}
 iszero_rvec(n, y, x);
 @endcode
 @see ris_zero()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=ris_zero(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ris_zero() に従う。
 @code{.c}
 iszero_rvec(n, y, x);
 @endcode
 @see ris_zero()
 @endif
 */
void iszero_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=ris_zero(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=ris_positive(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ris_positive().
 @code{.c}
 ispositive_rvec(n, y, x);
 @endcode
 @see ris_positive()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=ris_positive(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ris_positive() に従う。
 @code{.c}
 ispositive_rvec(n, y, x);
 @endcode
 @see ris_positive()
 @endif
 */
void ispositive_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=ris_positive(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=ris_negative(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ris_negative().
 @code{.c}
 isnegative_rvec(n, y, x);
 @endcode
 @see ris_negative()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=ris_negative(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ris_negative() に従う。
 @code{.c}
 isnegative_rvec(n, y, x);
 @endcode
 @see ris_negative()
 @endif
 */
void isnegative_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=ris_negative(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=ris_integer(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ris_integer().
 @code{.c}
 isinteger_rvec(n, y, x);
 @endcode
 @see ris_integer()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=ris_integer(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ris_integer() に従う。
 @code{.c}
 isinteger_rvec(n, y, x);
 @endcode
 @see ris_integer()
 @endif
 */
void isinteger_rvec(int n, int *y, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=ris_integer(x[i]); }
  return;
}

/** @} */

////////////////////////////////////////////////////////////////////////

/** @name 比較関数 */
/** @{ */

/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_rr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_rvec_rvec(n, z, x, y);
 @endcode
 @see eq_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_rr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_rr() に従う。判定値の丸めなし。
 @code{.c}
 eq_rvec_rvec(n, z, x, y);
 @endcode
 @see eq_rr()
 @endif
 */
void eq_rvec_rvec(int n, int *z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=eq_rr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_rd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_rvec_dvec(n, z, x, y);
 @endcode
 @see eq_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_rd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_rd() に従う。判定値の丸めなし。
 @code{.c}
 eq_rvec_dvec(n, z, x, y);
 @endcode
 @see eq_rd()
 @endif
 */
void eq_rvec_dvec(int n, int *z, rmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=eq_rd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_dr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_dvec_rvec(n, z, x, y);
 @endcode
 @see eq_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_dr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_dr() に従う。判定値の丸めなし。
 @code{.c}
 eq_dvec_rvec(n, z, x, y);
 @endcode
 @see eq_dr()
 @endif
 */
void eq_dvec_rvec(int n, int *z, double   *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=eq_dr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_rz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_rvec_zvec(n, z, x, y);
 @endcode
 @see eq_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_rz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_rz() に従う。判定値の丸めなし。
 @code{.c}
 eq_rvec_zvec(n, z, x, y);
 @endcode
 @see eq_rz()
 @endif
 */
void eq_rvec_zvec(int n, int *z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=eq_rz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_zr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_zvec_rvec(n, z, x, y);
 @endcode
 @see eq_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_zr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_zr() に従う。判定値の丸めなし。
 @code{.c}
 eq_zvec_rvec(n, z, x, y);
 @endcode
 @see eq_zr()
 @endif
 */
void eq_zvec_rvec(int n, int *z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=eq_zr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_rr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_rvec_rvec(n, z, x, y);
 @endcode
 @see ne_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_rr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_rr() に従う。判定値の丸めなし。
 @code{.c}
 ne_rvec_rvec(n, z, x, y);
 @endcode
 @see ne_rr()
 @endif
 */
void ne_rvec_rvec(int n, int *z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ne_rr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_rd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_rvec_dvec(n, z, x, y);
 @endcode
 @see ne_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_rd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_rd() に従う。判定値の丸めなし。
 @code{.c}
 ne_rvec_dvec(n, z, x, y);
 @endcode
 @see ne_rd()
 @endif
 */
void ne_rvec_dvec(int n, int *z, rmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=ne_rd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_dr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_dvec_rvec(n, z, x, y);
 @endcode
 @see ne_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_dr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_dr() に従う。判定値の丸めなし。
 @code{.c}
 ne_dvec_rvec(n, z, x, y);
 @endcode
 @see ne_dr()
 @endif
 */
void ne_dvec_rvec(int n, int *z, double   *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ne_dr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_rz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_rvec_zvec(n, z, x, y);
 @endcode
 @see ne_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_rz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_rz() に従う。判定値の丸めなし。
 @code{.c}
 ne_rvec_zvec(n, z, x, y);
 @endcode
 @see ne_rz()
 @endif
 */
void ne_rvec_zvec(int n, int *z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=ne_rz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_zr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_zvec_rvec(n, z, x, y);
 @endcode
 @see ne_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_zr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_zr() に従う。判定値の丸めなし。
 @code{.c}
 ne_zvec_rvec(n, z, x, y);
 @endcode
 @see ne_zr()
 @endif
 */
void ne_zvec_rvec(int n, int *z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ne_zr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_rr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_rvec_rvec(n, z, x, y);
 @endcode
 @see gt_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_rr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_rr() に従う。判定値の丸めなし。
 @code{.c}
 gt_rvec_rvec(n, z, x, y);
 @endcode
 @see gt_rr()
 @endif
 */
void gt_rvec_rvec(int n, int *z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=gt_rr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_rd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_rvec_dvec(n, z, x, y);
 @endcode
 @see gt_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_rd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_rd() に従う。判定値の丸めなし。
 @code{.c}
 gt_rvec_dvec(n, z, x, y);
 @endcode
 @see gt_rd()
 @endif
 */
void gt_rvec_dvec(int n, int *z, rmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=gt_rd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_dr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_dvec_rvec(n, z, x, y);
 @endcode
 @see gt_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_dr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_dr() に従う。判定値の丸めなし。
 @code{.c}
 gt_dvec_rvec(n, z, x, y);
 @endcode
 @see gt_dr()
 @endif
 */
void gt_dvec_rvec(int n, int *z, double   *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=gt_dr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_rz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_rvec_zvec(n, z, x, y);
 @endcode
 @see gt_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_rz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_rz() に従う。判定値の丸めなし。
 @code{.c}
 gt_rvec_zvec(n, z, x, y);
 @endcode
 @see gt_rz()
 @endif
 */
void gt_rvec_zvec(int n, int *z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=gt_rz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_zr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_zvec_rvec(n, z, x, y);
 @endcode
 @see gt_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_zr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_zr() に従う。判定値の丸めなし。
 @code{.c}
 gt_zvec_rvec(n, z, x, y);
 @endcode
 @see gt_zr()
 @endif
 */
void gt_zvec_rvec(int n, int *z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=gt_zr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_rr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_rvec_rvec(n, z, x, y);
 @endcode
 @see ge_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_rr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_rr() に従う。判定値の丸めなし。
 @code{.c}
 ge_rvec_rvec(n, z, x, y);
 @endcode
 @see ge_rr()
 @endif
 */
void ge_rvec_rvec(int n, int *z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ge_rr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_rd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_rvec_dvec(n, z, x, y);
 @endcode
 @see ge_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_rd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_rd() に従う。判定値の丸めなし。
 @code{.c}
 ge_rvec_dvec(n, z, x, y);
 @endcode
 @see ge_rd()
 @endif
 */
void ge_rvec_dvec(int n, int *z, rmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=ge_rd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_dr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_dvec_rvec(n, z, x, y);
 @endcode
 @see ge_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_dr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_dr() に従う。判定値の丸めなし。
 @code{.c}
 ge_dvec_rvec(n, z, x, y);
 @endcode
 @see ge_dr()
 @endif
 */
void ge_dvec_rvec(int n, int *z, double   *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ge_dr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_rz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_rvec_zvec(n, z, x, y);
 @endcode
 @see ge_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_rz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_rz() に従う。判定値の丸めなし。
 @code{.c}
 ge_rvec_zvec(n, z, x, y);
 @endcode
 @see ge_rz()
 @endif
 */
void ge_rvec_zvec(int n, int *z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=ge_rz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_zr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_zvec_rvec(n, z, x, y);
 @endcode
 @see ge_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_zr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_zr() に従う。判定値の丸めなし。
 @code{.c}
 ge_zvec_rvec(n, z, x, y);
 @endcode
 @see ge_zr()
 @endif
 */
void ge_zvec_rvec(int n, int *z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=ge_zr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_rr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_rvec_rvec(n, z, x, y);
 @endcode
 @see lt_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_rr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_rr() に従う。判定値の丸めなし。
 @code{.c}
 lt_rvec_rvec(n, z, x, y);
 @endcode
 @see lt_rr()
 @endif
 */
void lt_rvec_rvec(int n, int *z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=lt_rr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_rd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_rvec_dvec(n, z, x, y);
 @endcode
 @see lt_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_rd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_rd() に従う。判定値の丸めなし。
 @code{.c}
 lt_rvec_dvec(n, z, x, y);
 @endcode
 @see lt_rd()
 @endif
 */
void lt_rvec_dvec(int n, int *z, rmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=lt_rd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_dr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_dvec_rvec(n, z, x, y);
 @endcode
 @see lt_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_dr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_dr() に従う。判定値の丸めなし。
 @code{.c}
 lt_dvec_rvec(n, z, x, y);
 @endcode
 @see lt_dr()
 @endif
 */
void lt_dvec_rvec(int n, int *z, double   *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=lt_dr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_rz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_rvec_zvec(n, z, x, y);
 @endcode
 @see lt_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_rz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_rz() に従う。判定値の丸めなし。
 @code{.c}
 lt_rvec_zvec(n, z, x, y);
 @endcode
 @see lt_rz()
 @endif
 */
void lt_rvec_zvec(int n, int *z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=lt_rz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_zr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_zvec_rvec(n, z, x, y);
 @endcode
 @see lt_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_zr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_zr() に従う。判定値の丸めなし。
 @code{.c}
 lt_zvec_rvec(n, z, x, y);
 @endcode
 @see lt_zr()
 @endif
 */
void lt_zvec_rvec(int n, int *z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=lt_zr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_rr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_rvec_rvec(n, z, x, y);
 @endcode
 @see le_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_rr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_rr() に従う。判定値の丸めなし。
 @code{.c}
 le_rvec_rvec(n, z, x, y);
 @endcode
 @see le_rr()
 @endif
 */
void le_rvec_rvec(int n, int *z, rmulti  **x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=le_rr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_rd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_rvec_dvec(n, z, x, y);
 @endcode
 @see le_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_rd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_rd() に従う。判定値の丸めなし。
 @code{.c}
 le_rvec_dvec(n, z, x, y);
 @endcode
 @see le_rd()
 @endif
 */
void le_rvec_dvec(int n, int *z, rmulti  **x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=le_rd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_dr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_dvec_rvec(n, z, x, y);
 @endcode
 @see le_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_dr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_dr() に従う。判定値の丸めなし。
 @code{.c}
 le_dvec_rvec(n, z, x, y);
 @endcode
 @see le_dr()
 @endif
 */
void le_dvec_rvec(int n, int *z, double   *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=le_dr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_rz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_rvec_zvec(n, z, x, y);
 @endcode
 @see le_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_rz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_rz() に従う。判定値の丸めなし。
 @code{.c}
 le_rvec_zvec(n, z, x, y);
 @endcode
 @see le_rz()
 @endif
 */
void le_rvec_zvec(int n, int *z, rmulti  **x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=le_rz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_zr(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_zvec_rvec(n, z, x, y);
 @endcode
 @see le_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_zr(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_zr() に従う。判定値の丸めなし。
 @code{.c}
 le_zvec_rvec(n, z, x, y);
 @endcode
 @see le_zr()
 @endif
 */
void le_zvec_rvec(int n, int *z, dcomplex *x, rmulti  **y){ int i; for(i=0; i<n; i++){ z[i]=le_zr(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_rr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_rvec_rscalar(n, z, x, y);
 @endcode
 @see eq_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_rr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_rr() に従う。判定値の丸めなし。
 @code{.c}
 eq_rvec_rscalar(n, z, x, y);
 @endcode
 @see eq_rr()
 @endif
 */
void eq_rvec_rscalar(int n, int *z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=eq_rr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_rd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_rvec_dscalar(n, z, x, y);
 @endcode
 @see eq_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_rd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_rd() に従う。判定値の丸めなし。
 @code{.c}
 eq_rvec_dscalar(n, z, x, y);
 @endcode
 @see eq_rd()
 @endif
 */
void eq_rvec_dscalar(int n, int *z, rmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=eq_rd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_dr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_dvec_rscalar(n, z, x, y);
 @endcode
 @see eq_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_dr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_dr() に従う。判定値の丸めなし。
 @code{.c}
 eq_dvec_rscalar(n, z, x, y);
 @endcode
 @see eq_dr()
 @endif
 */
void eq_dvec_rscalar(int n, int *z, double   *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=eq_dr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_rz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_rvec_zscalar(n, z, x, y);
 @endcode
 @see eq_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_rz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_rz() に従う。判定値の丸めなし。
 @code{.c}
 eq_rvec_zscalar(n, z, x, y);
 @endcode
 @see eq_rz()
 @endif
 */
void eq_rvec_zscalar(int n, int *z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=eq_rz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_zr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_zvec_rscalar(n, z, x, y);
 @endcode
 @see eq_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_zr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_zr() に従う。判定値の丸めなし。
 @code{.c}
 eq_zvec_rscalar(n, z, x, y);
 @endcode
 @see eq_zr()
 @endif
 */
void eq_zvec_rscalar(int n, int *z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=eq_zr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_rr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_rvec_rscalar(n, z, x, y);
 @endcode
 @see ne_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_rr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_rr() に従う。判定値の丸めなし。
 @code{.c}
 ne_rvec_rscalar(n, z, x, y);
 @endcode
 @see ne_rr()
 @endif
 */
void ne_rvec_rscalar(int n, int *z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ne_rr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_rd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_rvec_dscalar(n, z, x, y);
 @endcode
 @see ne_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_rd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_rd() に従う。判定値の丸めなし。
 @code{.c}
 ne_rvec_dscalar(n, z, x, y);
 @endcode
 @see ne_rd()
 @endif
 */
void ne_rvec_dscalar(int n, int *z, rmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=ne_rd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_dr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_dvec_rscalar(n, z, x, y);
 @endcode
 @see ne_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_dr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_dr() に従う。判定値の丸めなし。
 @code{.c}
 ne_dvec_rscalar(n, z, x, y);
 @endcode
 @see ne_dr()
 @endif
 */
void ne_dvec_rscalar(int n, int *z, double   *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ne_dr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_rz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_rvec_zscalar(n, z, x, y);
 @endcode
 @see ne_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_rz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_rz() に従う。判定値の丸めなし。
 @code{.c}
 ne_rvec_zscalar(n, z, x, y);
 @endcode
 @see ne_rz()
 @endif
 */
void ne_rvec_zscalar(int n, int *z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=ne_rz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_zr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_zvec_rscalar(n, z, x, y);
 @endcode
 @see ne_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_zr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_zr() に従う。判定値の丸めなし。
 @code{.c}
 ne_zvec_rscalar(n, z, x, y);
 @endcode
 @see ne_zr()
 @endif
 */
void ne_zvec_rscalar(int n, int *z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ne_zr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_rr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_rvec_rscalar(n, z, x, y);
 @endcode
 @see gt_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_rr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_rr() に従う。判定値の丸めなし。
 @code{.c}
 gt_rvec_rscalar(n, z, x, y);
 @endcode
 @see gt_rr()
 @endif
 */
void gt_rvec_rscalar(int n, int *z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=gt_rr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_rd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_rvec_dscalar(n, z, x, y);
 @endcode
 @see gt_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_rd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_rd() に従う。判定値の丸めなし。
 @code{.c}
 gt_rvec_dscalar(n, z, x, y);
 @endcode
 @see gt_rd()
 @endif
 */
void gt_rvec_dscalar(int n, int *z, rmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=gt_rd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_dr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_dvec_rscalar(n, z, x, y);
 @endcode
 @see gt_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_dr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_dr() に従う。判定値の丸めなし。
 @code{.c}
 gt_dvec_rscalar(n, z, x, y);
 @endcode
 @see gt_dr()
 @endif
 */
void gt_dvec_rscalar(int n, int *z, double   *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=gt_dr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_rz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_rvec_zscalar(n, z, x, y);
 @endcode
 @see gt_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_rz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_rz() に従う。判定値の丸めなし。
 @code{.c}
 gt_rvec_zscalar(n, z, x, y);
 @endcode
 @see gt_rz()
 @endif
 */
void gt_rvec_zscalar(int n, int *z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=gt_rz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_zr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_zvec_rscalar(n, z, x, y);
 @endcode
 @see gt_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_zr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_zr() に従う。判定値の丸めなし。
 @code{.c}
 gt_zvec_rscalar(n, z, x, y);
 @endcode
 @see gt_zr()
 @endif
 */
void gt_zvec_rscalar(int n, int *z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=gt_zr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_rr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_rvec_rscalar(n, z, x, y);
 @endcode
 @see ge_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_rr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_rr() に従う。判定値の丸めなし。
 @code{.c}
 ge_rvec_rscalar(n, z, x, y);
 @endcode
 @see ge_rr()
 @endif
 */
void ge_rvec_rscalar(int n, int *z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ge_rr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_rd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_rvec_dscalar(n, z, x, y);
 @endcode
 @see ge_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_rd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_rd() に従う。判定値の丸めなし。
 @code{.c}
 ge_rvec_dscalar(n, z, x, y);
 @endcode
 @see ge_rd()
 @endif
 */
void ge_rvec_dscalar(int n, int *z, rmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=ge_rd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_dr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_dvec_rscalar(n, z, x, y);
 @endcode
 @see ge_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_dr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_dr() に従う。判定値の丸めなし。
 @code{.c}
 ge_dvec_rscalar(n, z, x, y);
 @endcode
 @see ge_dr()
 @endif
 */
void ge_dvec_rscalar(int n, int *z, double   *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ge_dr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_rz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_rvec_zscalar(n, z, x, y);
 @endcode
 @see ge_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_rz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_rz() に従う。判定値の丸めなし。
 @code{.c}
 ge_rvec_zscalar(n, z, x, y);
 @endcode
 @see ge_rz()
 @endif
 */
void ge_rvec_zscalar(int n, int *z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=ge_rz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_zr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_zvec_rscalar(n, z, x, y);
 @endcode
 @see ge_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_zr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_zr() に従う。判定値の丸めなし。
 @code{.c}
 ge_zvec_rscalar(n, z, x, y);
 @endcode
 @see ge_zr()
 @endif
 */
void ge_zvec_rscalar(int n, int *z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=ge_zr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_rr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_rvec_rscalar(n, z, x, y);
 @endcode
 @see lt_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_rr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_rr() に従う。判定値の丸めなし。
 @code{.c}
 lt_rvec_rscalar(n, z, x, y);
 @endcode
 @see lt_rr()
 @endif
 */
void lt_rvec_rscalar(int n, int *z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=lt_rr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_rd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_rvec_dscalar(n, z, x, y);
 @endcode
 @see lt_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_rd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_rd() に従う。判定値の丸めなし。
 @code{.c}
 lt_rvec_dscalar(n, z, x, y);
 @endcode
 @see lt_rd()
 @endif
 */
void lt_rvec_dscalar(int n, int *z, rmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=lt_rd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_dr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_dvec_rscalar(n, z, x, y);
 @endcode
 @see lt_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_dr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_dr() に従う。判定値の丸めなし。
 @code{.c}
 lt_dvec_rscalar(n, z, x, y);
 @endcode
 @see lt_dr()
 @endif
 */
void lt_dvec_rscalar(int n, int *z, double   *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=lt_dr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_rz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_rvec_zscalar(n, z, x, y);
 @endcode
 @see lt_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_rz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_rz() に従う。判定値の丸めなし。
 @code{.c}
 lt_rvec_zscalar(n, z, x, y);
 @endcode
 @see lt_rz()
 @endif
 */
void lt_rvec_zscalar(int n, int *z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=lt_rz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_zr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_zvec_rscalar(n, z, x, y);
 @endcode
 @see lt_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_zr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_zr() に従う。判定値の丸めなし。
 @code{.c}
 lt_zvec_rscalar(n, z, x, y);
 @endcode
 @see lt_zr()
 @endif
 */
void lt_zvec_rscalar(int n, int *z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=lt_zr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_rr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_rr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_rvec_rscalar(n, z, x, y);
 @endcode
 @see le_rr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_rr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_rr() に従う。判定値の丸めなし。
 @code{.c}
 le_rvec_rscalar(n, z, x, y);
 @endcode
 @see le_rr()
 @endif
 */
void le_rvec_rscalar(int n, int *z, rmulti  **x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=le_rr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_rd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_rd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_rvec_dscalar(n, z, x, y);
 @endcode
 @see le_rd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_rd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_rd() に従う。判定値の丸めなし。
 @code{.c}
 le_rvec_dscalar(n, z, x, y);
 @endcode
 @see le_rd()
 @endif
 */
void le_rvec_dscalar(int n, int *z, rmulti  **x, double   y){ int i; for(i=0; i<n; i++){ z[i]=le_rd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_dr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_dr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_dvec_rscalar(n, z, x, y);
 @endcode
 @see le_dr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_dr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_dr() に従う。判定値の丸めなし。
 @code{.c}
 le_dvec_rscalar(n, z, x, y);
 @endcode
 @see le_dr()
 @endif
 */
void le_dvec_rscalar(int n, int *z, double   *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=le_dr(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_rz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_rz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_rvec_zscalar(n, z, x, y);
 @endcode
 @see le_rz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_rz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_rz() に従う。判定値の丸めなし。
 @code{.c}
 le_rvec_zscalar(n, z, x, y);
 @endcode
 @see le_rz()
 @endif
 */
void le_rvec_zscalar(int n, int *z, rmulti  **x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=le_rz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_zr(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_zr() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_zvec_rscalar(n, z, x, y);
 @endcode
 @see le_zr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_zr(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_zr() に従う。判定値の丸めなし。
 @code{.c}
 le_zvec_rscalar(n, z, x, y);
 @endcode
 @see le_zr()
 @endif
 */
void le_zvec_rscalar(int n, int *z, dcomplex *x, rmulti  *y){ int i; for(i=0; i<n; i++){ z[i]=le_zr(x[i],y); }}



/** @} */

////////////////////////////////////////////////////////////////////////

/** @name */
/** @{ */

/** @} */

////////////////////////////////////////////////////////////////////////


//EOF
