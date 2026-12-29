/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_dcomplex.h"
#include"is_ivec.h"
#include"is_dvec.h"
#include"is_strings.h"
#include"is_svec.h"
#include"is_rmulti.h"
#include"mt19937ar.h"

#include "libis_storage.h"

/**
 @file  dvec.c
 @brief 倍精度型doubleのベクトルに関する関数の定義
 */


#define FILE_NAME_LENGTH_MAX 100000

/////////////////////////////////////////////////////////////

/** @name allocation */
/** @{ */

/**
 @if en
 @brief Allocate element storage.
 @param[in] n Number of elements.
 @return Owned storage. Check for NULL and release with libis_dvec_free().
 @details Entries are uninitialized. Empty storage may be NULL. Invalid dimensions, a count above INT_MAX or allocation failure for nonempty storage invoke LIBIS_FAIL.
 @code{.c}
 double * result = libis_dvec_allocate(n);
 @endcode
 @see dvec.c
 @else
 @brief 要素領域を確保。
 @param[in] n 要素数。
 @return 呼出側所有。NULL を確認し、libis_dvec_free() で解放する。
 @details 要素は未初期化。 要素数 0 の場合は NULL のことがある。不正な寸法、INT_MAX を超える要素数、要素数が正のときの確保失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 double * result = libis_dvec_allocate(n);
 @endcode
 @see dvec.c
 @endif
 */
double *libis_dvec_allocate(int n)
{
  return (double*)libis_checked_storage(1,n,sizeof(double));
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Number of elements.
 @param[in] x Input x.
 @return Owned storage. Check for NULL and release with libis_dvec_free().
 @details Copy n values to independent storage. Empty storage may be NULL. Invalid dimensions, a count above INT_MAX or allocation failure for nonempty storage invoke LIBIS_FAIL.
 @code{.c}
 double * result = libis_dvec_clone(n, x);
 @endcode
 @see libis_dvec_allocate(), libis_dvec_set_dvec()
 @else
 @brief 独立した複製を確保。
 @param[in] n 要素数。
 @param[in] x 入力 x。
 @return 呼出側所有。NULL を確認し、libis_dvec_free() で解放する。
 @details n 個の値を独立した領域に複製する。 要素数 0 の場合は NULL のことがある。不正な寸法、INT_MAX を超える要素数、要素数が正のときの確保失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 double * result = libis_dvec_clone(n, x);
 @endcode
 @see libis_dvec_allocate(), libis_dvec_set_dvec()
 @endif
 */
double *libis_dvec_clone(int n, double *x)
{
  double *y=NULL;
  y=libis_dvec_allocate(n);
  libis_dvec_set_dvec(n,y,x);
  return y;
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Number of elements.
 @param[in] x Input x.
 @return Owned storage. Check for NULL and release with libis_dvec_free().
 @details Copy n values to independent storage. Empty storage may be NULL. Invalid dimensions, a count above INT_MAX or allocation failure for nonempty storage invoke LIBIS_FAIL.
 @code{.c}
 double * result = libis_dvec_allocate_clone(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 独立した複製を確保。
 @param[in] n 要素数。
 @param[in] x 入力 x。
 @return 呼出側所有。NULL を確認し、libis_dvec_free() で解放する。
 @details n 個の値を独立した領域に複製する。 要素数 0 の場合は NULL のことがある。不正な寸法、INT_MAX を超える要素数、要素数が正のときの確保失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 double * result = libis_dvec_allocate_clone(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double *libis_dvec_allocate_clone(int n, double *x)
{
  return libis_dvec_clone(n,x);
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Number of elements.
 @param[in] y Input y.
 @return Owned storage. Check for NULL and release with libis_dvec_free().
 @details Copy n values to independent storage. Empty storage may be NULL. Invalid dimensions, a count above INT_MAX or allocation failure for nonempty storage invoke LIBIS_FAIL.
 @code{.c}
 double * result = libis_dvec_allocate_clone_dvec(n, y);
 @endcode
 @see dvec.c
 @else
 @brief 独立した複製を確保。
 @param[in] n 要素数。
 @param[in] y 入力 y。
 @return 呼出側所有。NULL を確認し、libis_dvec_free() で解放する。
 @details n 個の値を独立した領域に複製する。 要素数 0 の場合は NULL のことがある。不正な寸法、INT_MAX を超える要素数、要素数が正のときの確保失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 double * result = libis_dvec_allocate_clone_dvec(n, y);
 @endcode
 @see dvec.c
 @endif
 */
double *libis_dvec_allocate_clone_dvec(int n, double *y)
{
  return libis_dvec_clone(n,y);
}

/**
 @if en
 @brief Release the allocation.
 @param[in] x Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation or NULL. Assign the return value to the caller’s pointer to clear it.
 @code{.c}
 double * result = libis_dvec_free(x);
 @endcode
 @see dvec.c
 @else
 @brief 確保した領域を解放。
 @param[in] x 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保した領域または NULL を渡す。呼出側のポインタを NULL にするには戻り値を代入する。
 @code{.c}
 double * result = libis_dvec_free(x);
 @endcode
 @see dvec.c
 @endif
 */
double *libis_dvec_free(double *x)
{
  if(x==NULL) return NULL;
  free(x);
  return x=NULL;
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name setting */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `x[i]=NAN`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_set_nan(n, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `x[i]=NAN` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_set_nan(n, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_set_nan(int n, double *x)
{
  int i;
  for(i=0; i<n; i++){ x[i]=NAN; }
}

/**
 @if en
 @brief Set signed infinities.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] sgn Positive for +∞, negative for −∞, zero for NaN.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_set_inf(n, x, sgn);
 @endcode
 @see dvec.c
 @else
 @brief 符号付き無限大を設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] sgn 正なら +∞、負なら −∞、0 なら NaN。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_set_inf(n, x, sgn);
 @endcode
 @see dvec.c
 @endif
 */
void libis_dvec_set_inf(int n, double *x, int sgn)
{
  int i;
  for(i=0; i<n; i++){ x[i]=(sgn>0 ? INFINITY : sgn<0 ? -INFINITY : NAN); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `x[i]=0`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_set_zeros(n, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `x[i]=0` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_set_zeros(n, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_set_zeros(int n, double *x)
{
  int i;
  for(i=0; i<n; i++){ x[i]=0; }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `x[i]=1`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_set_ones(n, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `x[i]=1` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_set_ones(n, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_set_ones(int n, double *x)
{
  int i;
  for(i=0; i<n; i++){ x[i]=1; }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `x[i]=a`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_set_all_d(n, x, a);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `x[i]=a` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_set_all_d(n, x, a);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_set_all_d(int n, double *x, double a)
{
  int i;
  for(i=0; i<n; i++){ x[i]=a; }
}

/**
 @if en
 @brief Set coordinate vector e_k.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] k Zero-based position, 0 ≤ k < n.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_set_unit(n, x, k);
 @endcode
 @see libis_dvec_set_zeros()
 @else
 @brief 第 k 基本ベクトルを設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] k 1 を置く位置。0 ≤ k < n。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_set_unit(n, x, k);
 @endcode
 @see libis_dvec_set_zeros()
 @endif
 */
void libis_dvec_set_unit(int n, double *x, int k)
{
  libis_dvec_set_zeros(n,x);
  x[k]=1;
}

/**
 @if en
 @brief Fill with successive grid indices.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_set_grid(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 連続した格子番号を格納。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_set_grid(n, x);
 @endcode
 @see dvec.c
 @endif
 */
void libis_dvec_set_grid(int n, double *x)
{
  int i;
  for(i=0; i<n; i++) x[i]=i;
}

/**
 @if en
 @brief Generate each entry as a u + b with u in [0, 1].
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] a Input a.
 @param[in] b Input b.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_set_rand(n, x, a, b);
 @endcode
 @see libis_genrand_int32()
 @else
 @brief 区間 [0, 1] の乱数 u から各要素を a u + b で生成。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_set_rand(n, x, a, b);
 @endcode
 @see libis_genrand_int32()
 @endif
 */
void libis_dvec_set_rand(int n, double *x, double a, double b){
  int i;
  for(i=0; i<n; i++){
    x[i]=libis_genrand_int32();
    x[i]/=0xffffffff;
    x[i]=x[i]*a+b;
  }
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name double型のベクトルの値の設定 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=x[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_set_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_set_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_set_dvec(int n, double *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=x[i]; }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=x[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_set_ivec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_set_ivec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_set_ivec(int n, double *y, int *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=x[i]; }
}

/**
 @if en
 @brief Truncate each element toward zero. Clamp to int range and map NaN to zero.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_get_ivec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 各要素をゼロ方向に丸める。int の範囲を超えれば端値、NaN は零。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_get_ivec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_get_ivec(int n, int *y, double *x)
{
  int i;
  for(i=0;i<n;i++){ y[i]=libis_int_from_double(x[i]); }
}

/**
 @if en
 @brief Truncate x[i] toward zero, clamping to int limits and mapping NaN to zero.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_ivec_set_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief x[i] を零方向に丸め、int の範囲に制限する。NaN は零とする。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_ivec_set_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_ivec_set_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0;i<n;i++){ y[i]=libis_int_from_double(x[i]); }
}

/**
 @if en
 @brief Parse the input strings.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Parse each entry at the default multiprecision before conversion to double components. Keep input and output separate. No return value.
 @code{.c}
 libis_dvec_set_svec(n, y, x);
 @endcode
 @see libis_rallocate(), libis_rset_s(), libis_rget_d(), libis_rmfree()
 @else
 @brief 入力文字列を数値に変換。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 各文字列を既定の多倍長精度で解釈してから各成分を double に変換する。入出力は別領域。戻り値なし。
 @code{.c}
 libis_dvec_set_svec(n, y, x);
 @endcode
 @see libis_rallocate(), libis_rset_s(), libis_rget_d(), libis_rmfree()
 @endif
 */
void libis_dvec_set_svec(int n, double *y, char **x)
{
  int i;
  rmulti *a=NULL;
  a=libis_rallocate();
  for(i=0; i<n; i++){
    libis_rset_s(a,x[i]);
    y[i]=libis_rget_d(a);
  }
  a=libis_rmfree(a);
}

/**
 @if en
 @brief Format entries as strings.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @param[in] format Use f, e or g. Other codes select g.
 @param[in] digits Negative counts select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 libis_dvec_get_svec(n, y, x, format, digits);
 @endcode
 @see libis_char_renew_sprintf()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @param[in] format f、e、g のいずれか。その他は g。
 @param[in] digits 負の場合は 6。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 libis_dvec_get_svec(n, y, x, format, digits);
 @endcode
 @see libis_char_renew_sprintf()
 @endif
 */
void libis_dvec_get_svec(int n, char **y, double *x, char format, int digits)
{
  if(n<=0) return;
  if(format!='e' && format!='f' && format!='g') format='g';
  if(digits<0) digits=6;
  char f[1024];
  int i;
  LIBIS_FORMAT(f,"%%-.%d%c",digits,format);
  for(i=0; i<n; i++){ y[i]=libis_char_renew_sprintf(y[i],NULL,f,x[i]); }
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name double型ベクトルの要素の並び替え */
/** @{ */

/**
 @if en
 @brief Exchange corresponding entries.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in,out] y Initial data and updated result.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_swap(n, x, y);
 @endcode
 @see dvec.c
 @else
 @brief 対応する各要素を交換。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in,out] y 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_swap(n, x, y);
 @endcode
 @see dvec.c
 @endif
 */
void libis_dvec_swap(int n, double *x, double *y)
{
  int i;
  double value;
  for(i=0; i<n; i++){
    value=x[i];
    x[i]=y[i];
    y[i]=value;
  }
}

/**
 @if en
 @brief Reverse the element order in place.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_reverse(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 要素順を反転。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_reverse(n, x);
 @endcode
 @see dvec.c
 @endif
 */
void libis_dvec_reverse(int n, double *x)
{
  int i;
  double a;
  for(i=0; i<n/2; i++){
    a=x[i];
    x[i]=x[n-i-1];
    x[n-i-1]=a;
  }
}

/**
 @if en
 @brief Exchange entries at two indices.
 @param[in,out] x Initial data and updated result.
 @param[in] i Zero-based index.
 @param[in] j Second zero-based index.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_swap_at(x, i, j);
 @endcode
 @see dvec.c
 @else
 @brief 指定した二つの要素を交換。
 @param[in,out] x 初期値と更新後の値。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_swap_at(x, i, j);
 @endcode
 @see dvec.c
 @endif
 */
void libis_dvec_swap_at(double *x, int i, int j)
{
  double foo;
  foo=x[i];
  x[i]=x[j];
  x[j]=foo;
}

/**
 @if en
 @brief Replace x[i] with the original x[I[i]] for all i.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_swap_index(n, x, I);
 @endcode
 @see libis_dvec_allocate(), libis_dvec_copy_dvec_index(), libis_dvec_copy_dvec(), libis_dvec_free()
 @else
 @brief 各 x[i] を更新前の x[I[i]] に置き換える。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_swap_index(n, x, I);
 @endcode
 @see libis_dvec_allocate(), libis_dvec_copy_dvec_index(), libis_dvec_copy_dvec(), libis_dvec_free()
 @endif
 */
void libis_dvec_swap_index(int n, double *x, int *I)
{
  double *y=NULL;
  y=libis_dvec_allocate(n);
  libis_dvec_copy_dvec_index(n,y,x,I);
  libis_dvec_copy_dvec(n,x,y);
  y=libis_dvec_free(y);
}

/**
 @if en
 @brief Partition and sort the range left through right.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in,out] I Initialized indices permuted with x, or NULL.
 @param[in] left Left limit.
 @param[in] right Right limit.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_quick_sort(n, x, I, left, right);
 @endcode
 @see libis_dvec_swap_at(), libis_ivec_swap_at()
 @else
 @brief left から right の範囲を分割して整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in,out] I x と同時に並べ替える初期化済みの添字列。省略時は NULL。
 @param[in] left 左端。
 @param[in] right 右端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_quick_sort(n, x, I, left, right);
 @endcode
 @see libis_dvec_swap_at(), libis_ivec_swap_at()
 @endif
 */
void libis_dvec_quick_sort(int n, double *x, int *I, int left, int right)
{
  int i,last;
  /* Recurse only on the shorter partition to bound stack use. */
  while(left<right){
    int pivot=left+(right-left)/2;
    libis_dvec_swap_at(x,left,pivot);
    if(I!=NULL) libis_ivec_swap_at(I,left,pivot);
    last=left;
    for(i=left+1; i<=right; i++){
      if(x[i]<x[left]){
        ++last;
        libis_dvec_swap_at(x,last,i);
        if(I!=NULL) libis_ivec_swap_at(I,last,i);
      }
    }
    libis_dvec_swap_at(x,left,last);
    if(I!=NULL) libis_ivec_swap_at(I,left,last);
    if(last-left<right-last){
      libis_dvec_quick_sort(n,x,I,left,last-1);
      left=last+1;
    }else{
      libis_dvec_quick_sort(n,x,I,last+1,right);
      right=last-1;
    }
  }
}

/**
 @if en
 @brief Sort entries in place.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_sort(n, x, I);
 @endcode
 @see libis_ivec_set_grid(), libis_dvec_quick_sort()
 @else
 @brief 要素をその場で整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_sort(n, x, I);
 @endcode
 @see libis_ivec_set_grid(), libis_dvec_quick_sort()
 @endif
 */
void libis_dvec_sort(int n, double *x, int *I)
{
  if(I!=NULL){ libis_ivec_set_grid(n,I); }
  libis_dvec_quick_sort(n,x,I,0,n-1);
}

/**
 @if en
 @brief Return the sorting permutation in I.
 @param[out] I Result storage for I.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_sort_index(I, n, X);
 @endcode
 @see libis_dvec_allocate(), libis_dvec_copy_dvec(), libis_dvec_sort(), libis_dvec_free()
 @else
 @brief 整列順の添字を I に格納。
 @param[out] I 結果 I の格納先。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_sort_index(I, n, X);
 @endcode
 @see libis_dvec_allocate(), libis_dvec_copy_dvec(), libis_dvec_sort(), libis_dvec_free()
 @endif
 */
void libis_dvec_sort_index(int *I, int n, double *X)
{
  double *Y=NULL;
  Y=libis_dvec_allocate(n);
  libis_dvec_copy_dvec(n,Y,X);
  libis_dvec_sort(n,Y,I);
  Y=libis_dvec_free(Y);
}

/** @} */

/////////////////////////////////////////////////////

/** @name double型のベクトルのメンバ変数に関する関数 */
/** @{ */

/**
 @if en
 @brief Test finiteness of all entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return 1 if all entries are finite (including n = 0), otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 int result = libis_dvec_is_finite(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 全要素が有限かを判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return すべて有限なら 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_dvec_is_finite(n, x);
 @endcode
 @see dvec.c
 @endif
 */
int libis_dvec_is_finite(int n, double *x)
{
  int i;
  for(i=0; i<n; i++){ if(!isfinite(x[i])){ return 0; } }
  return 1;
}

/**
 @if en
 @brief Detect a nonfinite entry.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return 1 if any entry satisfies the condition, otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 int result = libis_dvec_has_nonfinite(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 非有限値を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 条件を満たす要素が一つでもあれば 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_dvec_has_nonfinite(n, x);
 @endcode
 @see dvec.c
 @endif
 */
int libis_dvec_has_nonfinite(int n, double *x)
{
  int i;
  for(i=0; i<n; i++){ if(!isfinite(x[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Detect NaN.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return 1 if any entry satisfies the condition, otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 int result = libis_dvec_has_nan(n, x);
 @endcode
 @see dvec.c
 @else
 @brief NaN を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 条件を満たす要素が一つでもあれば 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_dvec_has_nan(n, x);
 @endcode
 @see dvec.c
 @endif
 */
int libis_dvec_has_nan(int n, double *x)
{
  int i;
  for(i=0; i<n; i++){ if(isnan(x[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Detect infinity.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return 1 if any entry satisfies the condition, otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 int result = libis_dvec_has_inf(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 無限大を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 条件を満たす要素が一つでもあれば 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_dvec_has_inf(n, x);
 @endcode
 @see dvec.c
 @endif
 */
int libis_dvec_has_inf(int n, double *x)
{
  int i;
  for(i=0; i<n; i++){ if(isinf(x[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Detect a finite negative entry.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return 1 if any entry satisfies the condition, otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 int result = libis_dvec_has_negative(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 有限の負の要素を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 条件を満たす要素が一つでもあれば 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_dvec_has_negative(n, x);
 @endcode
 @see dvec.c
 @endif
 */
int libis_dvec_has_negative(int n, double *x)
{
  int i;
  for(i=0; i<n; i++){ if(isfinite(x[i]) && x[i]<0){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Find a NaN in x paired with a finite y.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return 1 if any entry satisfies the condition, otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 int result = libis_dvec_has_nan_finite(n, x, y);
 @endcode
 @see libis_dis_nan(), libis_dis_finite()
 @else
 @brief x が NaN で y が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 条件を満たす要素が一つでもあれば 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_dvec_has_nan_finite(n, x, y);
 @endcode
 @see libis_dis_nan(), libis_dis_finite()
 @endif
 */
int libis_dvec_has_nan_finite(int n, double *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ if(libis_dis_nan(x[i]) && libis_dis_finite(y[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Find a NaN in x paired with finite y and z.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @param[in] z Input z.
 @return 1 if any entry satisfies the condition, otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 int result = libis_dvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see libis_dis_nan(), libis_dis_finite()
 @else
 @brief x が NaN で y と z が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @param[in] z 入力 z。
 @return 条件を満たす要素が一つでもあれば 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_dvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see libis_dis_nan(), libis_dis_finite()
 @endif
 */
int libis_dvec_has_nan_finite_finite(int n, double *x, double *y, double *z)
{
  int i;
  for(i=0; i<n; i++){ if(libis_dis_nan(x[i]) && libis_dis_finite(y[i]) && libis_dis_finite(z[i])){ return 1; } }
  return 0;
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name double型ベクトルの関数 y=f(x) */
/** @{ */

/**
 @if en
 @brief Store the binary exponent from frexp for each finite input. Store zero for zeros and nonfinite inputs.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_get_exp(n, y, x);
 @endcode
 @see C standard library frexp and isfinite.
 @else
 @brief 各有限値について frexp の二進指数を格納する。ゼロと非有限値には 0 を格納する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_get_exp(n, y, x);
 @endcode
 @see C 標準ライブラリの frexp と isfinite。
 @endif
 */
void libis_dvec_get_exp(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ if(isfinite(x[i])){ frexp(x[i],&y[i]); }else{ y[i]=0; } }
}

/**
 @if en
 @brief Map elements to their signs.
 @param[in] n Dimension n.
 @param[out] y Store 1 for positive, −1 for negative and 0 otherwise.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_get_sgn(n, y, x);
 @endcode
 @see dvec.c
 @else
 @brief 各要素の符号を取得。
 @param[in] n 寸法 n。
 @param[out] y 正なら1、負なら−1、それ以外は0。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_get_sgn(n, y, x);
 @endcode
 @see dvec.c
 @endif
 */
void libis_dvec_get_sgn(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){
    if(x[i]>0){ y[i]=1; }
    else if(x[i]<0){ y[i]=-1; }
    else { y[i]=0; }
  }
}

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `y[i]=x[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_copy_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief コピー。`0 <= i < n` の各添字で `y[i]=x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_copy_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_copy_dvec(int n, double *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=x[i]; }
}

// Y[i]=X[I[i]], 0<=i<n
/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `Y[i]=X[I[i]]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] Y Writable result storage.
 @param[in] X Input array indexed in the expression.
 @param[in] I Valid zero-based indices.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_copy_dvec_index(n, Y, X, I);
 @endcode
 @see ISO C, §6.5
 @else
 @brief コピー。`0 <= i < n` の各添字で `Y[i]=X[I[i]]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] Y 書き込み可能な結果格納先。
 @param[in] X 式中の添字で参照する入力配列。
 @param[in] I 範囲内の添字列（0 始まり）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_copy_dvec_index(n, Y, X, I);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_copy_dvec_index(int n, double *Y, double *X, int *I)
{
  int i;
  for(i=0; i<n; i++){ Y[i]=X[I[i]]; }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=floor(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_intfloor_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=floor(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_intfloor_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_intfloor_dvec(int n, double *y, double *x){ int i; for(i=0; i<n; i++){ y[i]=floor(x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=ceil(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_intceil_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=ceil(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_intceil_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_intceil_dvec (int n, double *y, double *x){ int i; for(i=0; i<n; i++){ y[i]=ceil(x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=round(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_intround_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=round(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_intround_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_intround_dvec(int n, double *y, double *x){ int i; for(i=0; i<n; i++){ y[i]=round(x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=trunc(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_inttrunc_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=trunc(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_inttrunc_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_inttrunc_dvec(int n, double *y, double *x){ int i; for(i=0; i<n; i++){ y[i]=trunc(x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_dtrunc10_d(x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_dtrunc10_d().
 @code{.c}
 libis_dvec_trunc10_dvec(n, y, x, digits);
 @endcode
 @see libis_dtrunc10_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_dtrunc10_d(x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_dtrunc10_d() に従う。
 @code{.c}
 libis_dvec_trunc10_dvec(n, y, x, digits);
 @endcode
 @see libis_dtrunc10_d()
 @endif
 */
void libis_dvec_trunc10_dvec(int n, double *y, double *x, int digits){ int i; for(i=0; i<n; i++){ y[i]=libis_dtrunc10_d(x[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_dtrunc2_d(x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_dtrunc2_d().
 @code{.c}
 libis_dvec_trunc2_dvec(n, y, x, digits);
 @endcode
 @see libis_dtrunc2_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_dtrunc2_d(x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_dtrunc2_d() に従う。
 @code{.c}
 libis_dvec_trunc2_dvec(n, y, x, digits);
 @endcode
 @see libis_dtrunc2_d()
 @endif
 */
void libis_dvec_trunc2_dvec( int n, double *y, double *x, int digits){ int i; for(i=0; i<n; i++){ y[i]=libis_dtrunc2_d(x[i],digits); }}

/**
 @if en
 @brief Negation. For `0 <= i < n`, evaluate `y[i]=-x[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_neg_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 符号反転。`0 <= i < n` の各添字で `y[i]=-x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_neg_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_neg_dvec(int n, double *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=-x[i]; }
}

/**
 @if en
 @brief Absolute value. For `0 <= i < n`, evaluate `y[i]=fabs(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_abs_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 絶対値。`0 <= i < n` の各添字で `y[i]=fabs(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_abs_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_abs_dvec(int n, double *y, double *x){
  int i;
  for(i=0; i<n; i++){ y[i]=fabs(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=x[i]*x[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_pow2_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=x[i]*x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_pow2_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_pow2_dvec(int n, double *y, double *x){
  int i;
  for(i=0; i<n; i++){ y[i]=x[i]*x[i]; }
}

/**
 @if en
 @brief Elementwise log2 of the magnitude.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_log2_abs_dvec(n, y, x);
 @endcode
 @see dvec.c
 @else
 @brief 要素別に絶対値の底 2 の対数を計算。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_log2_abs_dvec(n, y, x);
 @endcode
 @see dvec.c
 @endif
 */
void libis_dvec_log2_abs_dvec(int n, double *y, double *x)
{
  int i;
  for(i=0; i<n; i++) y[i]=log2(fabs(x[i]));
}

/**
 @if en
 @brief Scale by the reciprocal of the norm.
 @param[in] n Positive element count.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 libis_dvec_normalize_dvec(n, y, x);
 @endcode
 @see libis_dnorm2_dvec(), libis_dvec_mul_dvec_dscalar()
 @else
 @brief ノルムの逆数を掛けて正規化。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_dvec_normalize_dvec(n, y, x);
 @endcode
 @see libis_dnorm2_dvec(), libis_dvec_mul_dvec_dscalar()
 @endif
 */
void libis_dvec_normalize_dvec(int n, double *y, double *x)
{
  double norm=0;
  norm=libis_dnorm2_dvec(n,x);
  libis_dvec_mul_dvec_dscalar(n,y,x,(1.0/norm));
}

/**
 @if en
 @brief Normalize to unit length and adjust the first largest-magnitude entry to be positive real.
 @param[in] n Positive element count.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 libis_dvec_normalize_sgn_dvec(n, y, x);
 @endcode
 @see libis_dnorm2_dvec(), libis_dmax_abs_dvec_index(), libis_dvec_mul_dvec_dscalar()
 @else
 @brief 単位ノルムに正規化し、絶対値最大の最初の要素が正の実数になるように調整。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_dvec_normalize_sgn_dvec(n, y, x);
 @endcode
 @see libis_dnorm2_dvec(), libis_dmax_abs_dvec_index(), libis_dvec_mul_dvec_dscalar()
 @endif
 */
void libis_dvec_normalize_sgn_dvec(int n, double *y, double *x)
{
  int k;
  double a=0;
  a=libis_dnorm2_dvec(n,x);
  a=1.0/a;
  libis_dmax_abs_dvec_index(n,x,&k);
  if(x[k]<0) a=-a;
  libis_dvec_mul_dvec_dscalar(n,y,x,a);
}

/**
 @if en
 @brief Remove the projection onto a unit vector.
 @param[in] n Positive element count.
 @param[in,out] y Initial data and updated result.
 @param[in] x Unit vector defining the direction to remove.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_orthogonalize(n, y, x);
 @endcode
 @see libis_dinnprod_dvec_dvec(), libis_dvec_sub_mul_dscalar_dvec()
 @else
 @brief 単位ベクトル方向の射影を除去。
 @param[in] n 正の要素数。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 取り除く方向の単位ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_orthogonalize(n, y, x);
 @endcode
 @see libis_dinnprod_dvec_dvec(), libis_dvec_sub_mul_dscalar_dvec()
 @endif
 */
void libis_dvec_orthogonalize(int n, double *y, double *x)
{
  double dot;
  dot=libis_dinnprod_dvec_dvec(n,x,y);
  libis_dvec_sub_mul_dscalar_dvec(n,y,dot,x);
}

/**
 @if en
 @brief One-norm.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return One-norm (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dnorm1_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 1 ノルム。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 1 ノルム（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dnorm1_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dnorm1_dvec(int n, double *x)
{
  int i;
  double value=0;
  for(i=0; i<n; i++){
    value+=fabs(x[i]);
  }
  return value;
}

/**
 @if en
 @brief Euclidean norm.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Euclidean norm (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dnorm2_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief ユークリッドノルム。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return ユークリッドノルム（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dnorm2_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dnorm2_dvec(int n, double *x)
{
  int i;
  double value=0;
  for(i=0;i<n;i++){
    value=hypot(value,x[i]);
  }
  return value;
}

/**
 @if en
 @brief Maximum norm.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Largest magnitude, ignoring NaN magnitudes. Return 0 if none remain.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dnorm_max_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 最大ノルム。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return NaN の絶対値を除いた最大の絶対値。残る値がなければ 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dnorm_max_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dnorm_max_dvec(int n, double *x)
{
  int i;
  double value=0;
  for(i=0; i<n; i++){
    if(fabs(x[i])>value) value=fabs(x[i]);
  }
  return value;
}

/**
 @if en
 @brief Sum the entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Sum the entries (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dsum_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 要素の総和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 要素の総和（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dsum_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dsum_dvec(int n, double *x)
{
  double value=0;
  int i;
  for(i=0; i<n; i++) value+=x[i];
  return value;
}

/**
 @if en
 @brief Arithmetic mean, sum divided by n.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Arithmetic mean, sum divided by n (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_daverage_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 算術平均（総和を n で除算）。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 算術平均（総和を n で除算）（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_daverage_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double libis_daverage_dvec(int n, double *x)
{
  return libis_dsum_dvec(n,x)/n;
}

/**
 @if en
 @brief Sum of squared magnitudes.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Sum of squared magnitudes (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dsum_pow2_abs_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 絶対値の二乗和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 絶対値の二乗和（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dsum_pow2_abs_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dsum_pow2_abs_dvec(int n, double *x)
{
  double value=0;
  int i;
  for(i=0; i<n; i++){
    value+=x[i]*x[i];
  }
  return value;
}

/**
 @if en
 @brief Maximum magnitude.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Maximum magnitude (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dmax_abs_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 絶対値の最大値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 絶対値の最大値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dmax_abs_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dmax_abs_dvec(int n, double *x)
{
  int i;
  double value=0;
  value=fabs(x[0]);
  for(i=1; i<n; i++){
    if(fabs(x[i])>value){
      value=fabs(x[i]);
    }
  }
  return value;
}

/**
 @if en
 @brief Minimum magnitude.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Minimum magnitude (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dmin_abs_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 絶対値の最小値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 絶対値の最小値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dmin_abs_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dmin_abs_dvec(int n, double *x)
{
  int i;
  double value;
  value=fabs(x[0]);
  for(i=1; i<n; i++){
    if(fabs(x[i])<value){
      value=fabs(x[i]);
    }
  }
  return value;
}

/**
 @if en
 @brief Maximum magnitude.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[out] I First extremum index (zero-based), or NULL to omit.
 @return Maximum magnitude (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dmax_abs_dvec_index(n, x, I);
 @endcode
 @see dvec.c
 @else
 @brief 絶対値の最大値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 最初の極値の添字（0 始まり）。不要なら NULL。
 @return 絶対値の最大値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dmax_abs_dvec_index(n, x, I);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dmax_abs_dvec_index(int n, double *x, int *I)
{
  int i;
  double value=0;
  value=fabs(x[0]);
  if(I!=NULL) (*I)=0;
  for(i=1; i<n; i++){
    if(fabs(x[i])>value){
      value=fabs(x[i]);
      if(I!=NULL) (*I)=i;
    }
  }
  return value;
}

/**
 @if en
 @brief Minimum magnitude.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[out] I First extremum index (zero-based), or NULL to omit.
 @return Minimum magnitude (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dmin_abs_dvec_index(n, x, I);
 @endcode
 @see dvec.c
 @else
 @brief 絶対値の最小値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 最初の極値の添字（0 始まり）。不要なら NULL。
 @return 絶対値の最小値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dmin_abs_dvec_index(n, x, I);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dmin_abs_dvec_index(int n, double *x, int *I)
{
  int i;
  double value;
  value=fabs(x[0]);
  if(I!=NULL) (*I)=0;
  for(i=1; i<n; i++){
    if(fabs(x[i])<value){
      value=fabs(x[i]);
      if(I!=NULL) (*I)=i;
    }
  }
  return value;
}

/**
 @if en
 @brief Maximum entry.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Maximum entry (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dmax_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 最大要素。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 最大要素（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dmax_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dmax_dvec(int n, double *x)
{
  int i;
  double value;
  value=x[0];
  for(i=1; i<n; i++){
      if(x[i]>value){ value=x[i]; }
  }
  return value;
}

/**
 @if en
 @brief Minimum entry.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Minimum entry (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dmin_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 最小要素。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 最小要素（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dmin_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dmin_dvec(int n, double *x)
{
  int i;
  double value=x[0];
  for(i=1; i<n; i++){
    if(x[i]<value){ value=x[i]; }
  }
  return value;
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `y[i]=sqrt(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_sqrt_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 平方根。`0 <= i < n` の各添字で `y[i]=sqrt(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_sqrt_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_sqrt_dvec(int n, double *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=sqrt(x[i]); }
}

/**
 @if en
 @brief Exponential. For `0 <= i < n`, evaluate `y[i]=exp(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_exp_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 指数関数。`0 <= i < n` の各添字で `y[i]=exp(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_exp_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_exp_dvec(int n, double *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=exp(x[i]); }
}

/**
 @if en
 @brief Natural logarithm. For `0 <= i < n`, evaluate `y[i]=log(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_log_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 自然対数。`0 <= i < n` の各添字で `y[i]=log(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_log_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_log_dvec(int n, double *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=log(x[i]); }
}

/**
 @if en
 @brief Base-10 logarithm. For `0 <= i < n`, evaluate `y[i]=log10(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_log10_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 常用対数。`0 <= i < n` の各添字で `y[i]=log10(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_log10_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_log10_dvec(int n, double *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=log10(x[i]); }
}

/**
 @if en
 @brief Base-2 logarithm. For `0 <= i < n`, evaluate `y[i]=log2(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_log2_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 底 2 の対数。`0 <= i < n` の各添字で `y[i]=log2(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_log2_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_log2_dvec(int n, double *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=log2(x[i]); }
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name double型ベクトルの関数 z=f(x,y) */
/** @{ */

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=x[i]+y[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_add_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=x[i]+y[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_add_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_add_dvec_dvec(int n, double *z, double *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x[i]+y[i]; }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=x[i]+y`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_add_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=x[i]+y` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_add_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_add_dvec_dscalar(int n, double *z, double *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x[i]+y; }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=x+y[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_add_dscalar_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=x+y[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_add_dscalar_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_add_dscalar_dvec(int n, double *z, double x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x+y[i]; }
}

////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=x[i]-y[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_sub_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=x[i]-y[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_sub_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_sub_dvec_dvec(int n, double *z, double *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x[i]-y[i]; }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=x[i]-y`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_sub_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=x[i]-y` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_sub_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_sub_dvec_dscalar(int n, double *z, double *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x[i]-y; }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=x-y[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_sub_dscalar_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=x-y[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_sub_dscalar_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_sub_dscalar_dvec(int n, double *z, double x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x-y[i]; }
}

////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=x[i]*y[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_mul_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=x[i]*y[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_mul_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_mul_dvec_dvec(int n, double *z, double *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x[i]*y[i]; }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=x[i]*y`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_mul_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=x[i]*y` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_mul_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_mul_dvec_dscalar(int n, double *z, double *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x[i]*y; }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=x*y[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_mul_dscalar_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=x*y[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_mul_dscalar_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_mul_dscalar_dvec(int n, double *z, double x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x*y[i]; }
}

////////

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=x[i]/y[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_div_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=x[i]/y[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_div_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_div_dvec_dvec(int n, double *z, double *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x[i]/y[i]; }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=x[i]/y`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_div_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=x[i]/y` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_div_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_div_dvec_dscalar(int n, double *z, double *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x[i]/y; }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=x/y[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_div_dscalar_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=x/y[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_div_dscalar_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_div_dscalar_dvec(int n, double *z, double x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x/y[i]; }
}

////////

/**
 @if en
 @brief Raise x to the integer power n.
 @param[in] x Input x.
 @param[in] n Integer exponent, including INT_MIN. For negative exponents use nonzero x.
 @return Raise x to the integer power n (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dpow_di(x, n);
 @endcode
 @see dvec.c
 @else
 @brief x の整数 n 乗。
 @param[in] x 入力 x。
 @param[in] n INT_MIN を含む整数指数。負の指数には非零の x を使う。
 @return x の整数 n 乗（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dpow_di(x, n);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dpow_di(double x, int n)
{
  unsigned int k=n<0 ? 0u-(unsigned int)n : (unsigned int)n;
  double y=1;
  if(n<0) x=1/x;
  while(k){
    if(k&1u) y*=x;
    k>>=1;
    if(k) x*=x;
  }
  return y;
}

/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `z[i]=libis_dpow_di(x[i],(int)y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_dpow_di().
 @code{.c}
 libis_dvec_pow_dvec_iscalar(n, z, x, y);
 @endcode
 @see libis_dpow_di()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `z[i]=libis_dpow_di(x[i],(int)y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_dpow_di() に従う。
 @code{.c}
 libis_dvec_pow_dvec_iscalar(n, z, x, y);
 @endcode
 @see libis_dpow_di()
 @endif
 */
void libis_dvec_pow_dvec_iscalar(int n, double *z, double *x, int y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_dpow_di(x[i],(int)y); }
}

/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `z[i]=pow(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_pow_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief べき乗。`0 <= i < n` の各添字で `z[i]=pow(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_pow_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_pow_dvec_dscalar(int n, double *z, double *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=pow(x[i],y); }
}

////////

/**
 @if en
 @brief Inner product.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Inner product (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dinnprod_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @else
 @brief 内積。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 内積（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dinnprod_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dinnprod_dvec_dvec(int n, double *x, double *y)
{
  int i;
  double value=0;
  for(i=0; i<n; i++){
    value+=x[i]*y[i];
  }
  return value;
}

/**
 @if en
 @brief Absolute direction cosine. A zero vector gives NaN.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Absolute direction cosine (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @warning A zero input vector yields NaN.
 @code{.c}
 double result = libis_ddcos_abs_dvec_dvec(n, x, y);
 @endcode
 @see libis_dnorm2_dvec(), libis_dinnprod_dvec_dvec()
 @else
 @brief 方向余弦の絶対値。零ベクトルを含む場合は NaN。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 方向余弦の絶対値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @warning 零ベクトルを含むと NaN を返す。
 @code{.c}
 double result = libis_ddcos_abs_dvec_dvec(n, x, y);
 @endcode
 @see libis_dnorm2_dvec(), libis_dinnprod_dvec_dvec()
 @endif
 */
double libis_ddcos_abs_dvec_dvec(int n, double *x, double *y){
  int i;
  double sx=0,sy=0,xx=0,yy=0,dot=0;
  for(i=0;i<n;i++){
    sx=fmax(sx,fabs(x[i]));
    sy=fmax(sy,fabs(y[i]));
  }
  if(sx==0 || sy==0) return NAN;
  for(i=0;i<n;i++){
    double a=x[i]/sx,b=y[i]/sy;
    xx+=a*a;
    yy+=b*b;
    dot+=a*b;
  }
  return fabs(dot)/sqrt(xx*yy);
}

/**
 @if en
 @brief Angle from the absolute normalized inner product, in radians from 0 to π/2.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Compute an angle in radians (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @warning A zero input vector yields NaN.
 @code{.c}
 double result = libis_dangle_dvec_dvec(n, x, y);
 @endcode
 @see libis_ddcos_abs_dvec_dvec()
 @else
 @brief 正規化内積の絶対値から求める角度。0 から π/2 ラジアン。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 角度をラジアンで計算（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @warning 零ベクトルを含むと NaN を返す。
 @code{.c}
 double result = libis_dangle_dvec_dvec(n, x, y);
 @endcode
 @see libis_ddcos_abs_dvec_dvec()
 @endif
 */
double libis_dangle_dvec_dvec(int n, double *x, double *y)
{
  double theta;
  theta=libis_ddcos_abs_dvec_dvec(n,x,y);
  if(theta>1) theta=1;
  theta=acos(theta);
  return theta;
}

/**
 @if en
 @brief Angle from the absolute normalized inner product, in degrees from 0 to 90.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Compute an angle in degrees (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @warning A zero input vector yields NaN.
 @code{.c}
 double result = libis_ddeg_angle_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @else
 @brief 正規化内積の絶対値から求める角度。0 から 90 度。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 角度を度単位で計算（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @warning 零ベクトルを含むと NaN を返す。
 @code{.c}
 double result = libis_ddeg_angle_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @endif
 */
double libis_ddeg_angle_dvec_dvec(int n, double *x, double *y)
{
  return libis_dangle_dvec_dvec(n,x,y)*(180.0/M_PI);
}

/**
 @if en
 @brief Sum of absolute differences.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Sum of absolute differences (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dsum_abs_sub_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @else
 @brief 差の絶対値の総和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 差の絶対値の総和（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dsum_abs_sub_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dsum_abs_sub_dvec_dvec(int n, double *x, double *y)
{
  int i;
  double value;
  value=0.0;
  for(i=0; i<n; i++) value+=fabs(x[i]-y[i]);
  return value;
}

/**
 @if en
 @brief Maximum absolute difference.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Maximum absolute difference (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dmax_abs_sub_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @else
 @brief 差の絶対値の最大値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 差の絶対値の最大値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dmax_abs_sub_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @endif
 */
double libis_dmax_abs_sub_dvec_dvec(int n, double *x, double *y)
{
  int i;
  double value,a;
  value=fabs(x[0]-y[0]);
  for(i=1; i<n; i++){
    a=fabs(x[i]-y[i]);
    if(a>value) value=a;
  }
  return value;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `z[i]=fabs(x[i]-y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_abs_sub_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `z[i]=fabs(x[i]-y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_abs_sub_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_abs_sub_dvec_dvec(int n, double *z, double *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=fabs(x[i]-y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `z[i]=fabs(x[i]-y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_abs_sub_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `z[i]=fabs(x[i]-y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_abs_sub_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_abs_sub_dvec_dscalar(int n, double *z, double *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=fabs(x[i]-y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `z[i]=MAX2(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_max2_dvec_dvec(n, z, x, y);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `z[i]=MAX2(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_max2_dvec_dvec(n, z, x, y);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_dvec_max2_dvec_dvec(int n, double *z, double *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=MAX2(x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `z[i]=MIN2(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_min2_dvec_dvec(n, z, x, y);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `z[i]=MIN2(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_min2_dvec_dvec(n, z, x, y);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_dvec_min2_dvec_dvec(int n, double *z, double *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=MIN2(x[i],y[i]); }
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name double型ベクトルの関数 y=y+f(x) */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]+=a*x[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] y Initial value and updated result.
 @param[in] a Shared across iterations.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_add_mul_dscalar_dvec(n, y, a, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]+=a*x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] a 全反復で共通の入力。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_add_mul_dscalar_dvec(n, y, a, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_add_mul_dscalar_dvec(int n, double *y, double a, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]+=a*x[i]; }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]-=a*x[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] y Initial value and updated result.
 @param[in] a Shared across iterations.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_sub_mul_dscalar_dvec(n, y, a, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]-=a*x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] a 全反復で共通の入力。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_sub_mul_dscalar_dvec(n, y, a, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_dvec_sub_mul_dscalar_dvec(int n, double *y, double a, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]-=a*x[i]; }
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name I/O */
/** @{ */

/**
 @if en
 @brief Read n whitespace-separated numbers. Index columns are not skipped.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_dvec_load(n, x, "%s", "vector.txt");
 @endcode
 @see dvec.c
 @else
 @brief 空白区切りの数値を n 個読む。添字列は読み飛ばさない。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_dvec_load(n, x, "%s", "vector.txt");
 @endcode
 @see dvec.c
 @endif
 */
void libis_dvec_load(int n, double *x, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  // file name
  va_start(argp,fmt);
  int len=vsnprintf(fname,sizeof(fname),fmt,argp);
  va_end(argp);
  if(len<0 || (size_t)len>=sizeof(fname)){ ERROR_EXIT("Invalid file name format: %s\n",fmt); }
  // open file
  if((fid=fopen(fname,"r"))==0){ ERROR_EXIT("Cannot open file: %s\n",fname); }
  // real
  for(i=0;i<n;i++){ if(fscanf(fid,"%lf",&x[i])!=1){ ERROR_EXIT("Error in libis_dvec_load(), fscanf(), fname=%s\n",fname); } }
  // close
  fclose(fid);
}

/**
 @if en
 @brief Write i + offset and x[i] on each line.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_dvec_save(n, x, offset, "%s", "vector.txt");
 @endcode
 @see dvec.c
 @else
 @brief 各行に i + offset と x[i] を書き出す。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_dvec_save(n, x, offset, "%s", "vector.txt");
 @endcode
 @see dvec.c
 @endif
 */
void libis_dvec_save(int n, double *x, int offset, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp); // file name
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); } // open
  for(i=0; i<n; i++){ if(fprintf(fid,"%lld\t%+.20e\n",(long long)i+offset,x[i])<0){ LIBIS_FAIL(); } } // write
  if(fclose(fid)!=0){ LIBIS_FAIL(); } // close
}

/**
 @if en
 @brief Write x[i] and y[i] on each line.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_dvec_save_pair(n, x, y, "%s", "vector.txt");
 @endcode
 @see dvec.c
 @else
 @brief 各行に x[i] と y[i] を書き出す。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_dvec_save_pair(n, x, y, "%s", "vector.txt");
 @endcode
 @see dvec.c
 @endif
 */
void libis_dvec_save_pair(int n, double *x, double *y, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp); // file name
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); } // open
  for(i=0; i<n; i++){ if(fprintf(fid,"%+.20e\t%+.20e\n",x[i],y[i])<0){ LIBIS_FAIL(); } } // write
  if(fclose(fid)!=0){ LIBIS_FAIL(); } // close
}

/**
 @if en
 @brief Write i + offset and log2(abs(x[i])) on each line.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_dvec_save_log2_abs(n, x, offset, "%s", "vector.txt");
 @endcode
 @see libis_dvec_allocate(), libis_dvec_log2_abs_dvec()
 @else
 @brief 各行に i + offset と log2(abs(x[i])) を書き出す。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_dvec_save_log2_abs(n, x, offset, "%s", "vector.txt");
 @endcode
 @see libis_dvec_allocate(), libis_dvec_log2_abs_dvec()
 @endif
 */
void libis_dvec_save_log2_abs(int n, double *x, int offset, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); } // open
  // write
  for(i=0; i<n; i++){
    if(fprintf(fid,"%lld\t%+.20e\n",(long long)i+offset,log2(fabs(x[i])))<0){ LIBIS_FAIL(); }
  } // write
  if(fclose(fid)!=0){ LIBIS_FAIL(); } // close
}

/**
 @if en
 @brief Save binary data.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_dvec_bin_save(n, x, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @else
 @brief バイナリ形式で保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_dvec_bin_save(n, x, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void libis_dvec_bin_save(int n, double *x, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  if(libis_binary_save(path,'d',0,n,1,x,n)) LIBIS_FAIL();
}

/**
 @if en
 @brief Allocate and load binary data.
 @param[out] n Dimension read from file.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return Owned storage. Check for NULL and release with libis_dvec_free().
 @details Format a path using a literal format such as "%s". Missing files and unrecognized or unsupported headers return NULL and zero the dimensions. Invalid sizes or data after an accepted header and close errors invoke LIBIS_FAIL.
 @code{.c}
 double * result = libis_dvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、libis_dvec_free() で解放する。
 @details 「%s」などの固定書式でパスを指定する。ファイルを開けない場合や形式が不明・未対応の場合は NULL を返し、寸法を 0 にする。形式認識後の寸法やデータの異常、またはクローズ失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 double * result = libis_dvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
double *libis_dvec_bin_load(int *n, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  int cols;
  void *out;
  if(libis_binary_load(path,'d',0,n,&cols,&out)==2) LIBIS_FAIL();
  return out;
}

/**
 @if en
 @brief Print formatted entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] name Optional display label (NULL to omit).
 @param[in] format Use f, e or g. Other codes select g.
 @param[in] digits Negative counts select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dvec_print(n, x, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_dvec_get_svec(), libis_svec_print(), libis_svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。省略時は NULL。
 @param[in] format f、e、g のいずれか。その他は g。
 @param[in] digits 負の場合は 6。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dvec_print(n, x, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_dvec_get_svec(), libis_svec_print(), libis_svec_free()
 @endif
 */
void libis_dvec_print(int n, double *x, char *name, char format, int digits)
{
  char **s=NULL;
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=libis_svec_allocate(n);
  libis_dvec_get_svec(n,s,x,format,digits);
  libis_svec_print(n,s,name);
  s=libis_svec_free(n,s);
}

/** @} */

/////////////////////////////////////////////////////////////


/** @name double型のベクトルの要素に関する問合せ関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_dis_nan(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_dis_nan().
 @code{.c}
 libis_isnan_dvec(n, y, x);
 @endcode
 @see libis_dis_nan()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_dis_nan(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_dis_nan() に従う。
 @code{.c}
 libis_isnan_dvec(n, y, x);
 @endcode
 @see libis_dis_nan()
 @endif
 */
void libis_isnan_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_dis_nan(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_dis_inf(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_dis_inf().
 @code{.c}
 libis_isinf_dvec(n, y, x);
 @endcode
 @see libis_dis_inf()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_dis_inf(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_dis_inf() に従う。
 @code{.c}
 libis_isinf_dvec(n, y, x);
 @endcode
 @see libis_dis_inf()
 @endif
 */
void libis_isinf_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_dis_inf(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_dis_finite(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_dis_finite().
 @code{.c}
 libis_isfinite_dvec(n, y, x);
 @endcode
 @see libis_dis_finite()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_dis_finite(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_dis_finite() に従う。
 @code{.c}
 libis_isfinite_dvec(n, y, x);
 @endcode
 @see libis_dis_finite()
 @endif
 */
void libis_isfinite_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_dis_finite(x[i]); }
  return;
}

/**
 @if en
 @brief Compute a number mask for individual entries.
 @param[in] n Dimension n.
 @param[out] y Mask of finite entries (1 for finite, 0 otherwise).
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_isnumber_dvec(n, y, x);
 @endcode
 @see libis_isfinite_dvec()
 @else
 @brief 要素ごとの数値判定を格納。
 @param[in] n 寸法 n。
 @param[out] y 有限値のマスク（有限なら 1、それ以外は 0）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_isnumber_dvec(n, y, x);
 @endcode
 @see libis_isfinite_dvec()
 @endif
 */
void libis_isnumber_dvec(int n, int *y, double *x)
{
  libis_isfinite_dvec(n,y,x);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_dis_zero(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_dis_zero().
 @code{.c}
 libis_iszero_dvec(n, y, x);
 @endcode
 @see libis_dis_zero()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_dis_zero(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_dis_zero() に従う。
 @code{.c}
 libis_iszero_dvec(n, y, x);
 @endcode
 @see libis_dis_zero()
 @endif
 */
void libis_iszero_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_dis_zero(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_dis_positive(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_dis_positive().
 @code{.c}
 libis_ispositive_dvec(n, y, x);
 @endcode
 @see libis_dis_positive()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_dis_positive(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_dis_positive() に従う。
 @code{.c}
 libis_ispositive_dvec(n, y, x);
 @endcode
 @see libis_dis_positive()
 @endif
 */
void libis_ispositive_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_dis_positive(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_dis_negative(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_dis_negative().
 @code{.c}
 libis_isnegative_dvec(n, y, x);
 @endcode
 @see libis_dis_negative()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_dis_negative(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_dis_negative() に従う。
 @code{.c}
 libis_isnegative_dvec(n, y, x);
 @endcode
 @see libis_dis_negative()
 @endif
 */
void libis_isnegative_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_dis_negative(x[i]); }
  return;
}

/** @} */


/////////////////////////////////////////////////////

/** @name 比較関数 z=cmp(x,y) */
/** @{ */

/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_dd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_dvec_dvec(n, z, x, y);
 @endcode
 @see libis_eq_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_dd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_dd() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_dvec_dvec(n, z, x, y);
 @endcode
 @see libis_eq_dd()
 @endif
 */
void libis_eq_dvec_dvec(int n, int *z, double *x, double *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_dd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_dd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_dvec_dvec(n, z, x, y);
 @endcode
 @see libis_ne_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_dd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_dd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_dvec_dvec(n, z, x, y);
 @endcode
 @see libis_ne_dd()
 @endif
 */
void libis_ne_dvec_dvec(int n, int *z, double *x, double *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_dd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_dd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_dvec_dvec(n, z, x, y);
 @endcode
 @see libis_gt_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_dd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_dd() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_dvec_dvec(n, z, x, y);
 @endcode
 @see libis_gt_dd()
 @endif
 */
void libis_gt_dvec_dvec(int n, int *z, double *x, double *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_dd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_dd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_dvec_dvec(n, z, x, y);
 @endcode
 @see libis_ge_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_dd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_dd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_dvec_dvec(n, z, x, y);
 @endcode
 @see libis_ge_dd()
 @endif
 */
void libis_ge_dvec_dvec(int n, int *z, double *x, double *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_dd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_dd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_dvec_dvec(n, z, x, y);
 @endcode
 @see libis_lt_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_dd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_dd() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_dvec_dvec(n, z, x, y);
 @endcode
 @see libis_lt_dd()
 @endif
 */
void libis_lt_dvec_dvec(int n, int *z, double *x, double *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_dd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_dd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_dvec_dvec(n, z, x, y);
 @endcode
 @see libis_le_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_dd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_dd() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_dvec_dvec(n, z, x, y);
 @endcode
 @see libis_le_dd()
 @endif
 */
void libis_le_dvec_dvec(int n, int *z, double *x, double *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_dd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_dd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_dvec_dscalar(n, z, x, y);
 @endcode
 @see libis_eq_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_dd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_dd() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_dvec_dscalar(n, z, x, y);
 @endcode
 @see libis_eq_dd()
 @endif
 */
void libis_eq_dvec_dscalar(int n, int *z, double *x, double y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_dd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_dd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_dvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ne_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_dd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_dd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_dvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ne_dd()
 @endif
 */
void libis_ne_dvec_dscalar(int n, int *z, double *x, double y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_dd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_dd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_dvec_dscalar(n, z, x, y);
 @endcode
 @see libis_gt_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_dd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_dd() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_dvec_dscalar(n, z, x, y);
 @endcode
 @see libis_gt_dd()
 @endif
 */
void libis_gt_dvec_dscalar(int n, int *z, double *x, double y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_dd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_dd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_dvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ge_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_dd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_dd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_dvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ge_dd()
 @endif
 */
void libis_ge_dvec_dscalar(int n, int *z, double *x, double y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_dd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_dd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_dvec_dscalar(n, z, x, y);
 @endcode
 @see libis_lt_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_dd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_dd() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_dvec_dscalar(n, z, x, y);
 @endcode
 @see libis_lt_dd()
 @endif
 */
void libis_lt_dvec_dscalar(int n, int *z, double *x, double y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_dd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_dd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_dvec_dscalar(n, z, x, y);
 @endcode
 @see libis_le_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_dd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_dd() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_dvec_dscalar(n, z, x, y);
 @endcode
 @see libis_le_dd()
 @endif
 */
void libis_le_dvec_dscalar(int n, int *z, double *x, double y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_dd(x[i],y); }}

/** @} */


/////////////////////////////////////////////////////

/** @name */
/** @{ */

/**
@brief
 */

/////////////////////////////////////////////////////////////

/** @} */
/** @name */
/** @{ */

/** @} */

/////////////////////////////////////////////////////////////

//EOF
