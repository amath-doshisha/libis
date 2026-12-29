/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>

#include"mt19937ar.h"
#include"is_macros.h"
#include"is_strings.h"
#include"is_dcomplex.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_svec.h"
#include"is_ivec.h"
#include"is_zvec.h"
#include"is_dvec.h"

#include "libis_storage.h"

/**
 @file  zvec.c
 @brief 倍精度複素数型dcomplexのベクトルに関する関数の定義
 */


/////////////////////////////////

#define FILE_NAME_LENGTH_MAX 100000

/////////////////////////////////

/** @name dcomplex型のベクトルの初期化 */
/** @{ */

/**
 @if en
 @brief Allocate element storage.
 @param[in] n Number of elements.
 @return Owned storage. Check for NULL and release with libis_zvec_free().
 @details Entries are uninitialized. Empty storage may be NULL. Invalid dimensions, a count above INT_MAX or allocation failure for nonempty storage invoke LIBIS_FAIL.
 @code{.c}
 dcomplex* result = libis_zvec_allocate(n);
 @endcode
 @see zvec.c
 @else
 @brief 要素領域を確保。
 @param[in] n 要素数。
 @return 呼出側所有。NULL を確認し、libis_zvec_free() で解放する。
 @details 要素は未初期化。 要素数 0 の場合は NULL のことがある。不正な寸法、INT_MAX を超える要素数、要素数が正のときの確保失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 dcomplex* result = libis_zvec_allocate(n);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex* libis_zvec_allocate(int n)
{
  return (dcomplex*)libis_checked_storage(1,n,sizeof(dcomplex));
}

/**
 @if en
 @brief Release the allocation.
 @param[in] x Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation or NULL. Assign the return value to the caller’s pointer to clear it.
 @code{.c}
 dcomplex* result = libis_zvec_free(x);
 @endcode
 @see zvec.c
 @else
 @brief 確保した領域を解放。
 @param[in] x 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保した領域または NULL を渡す。呼出側のポインタを NULL にするには戻り値を代入する。
 @code{.c}
 dcomplex* result = libis_zvec_free(x);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex* libis_zvec_free(dcomplex *x)
{
  if(x==NULL) return NULL;
  free(x);
  return x=NULL;
}

/** @} */

/////////////////////////////////////////////////////

/** @name dcomplex型ベクトルの値の初期化 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=x[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_set_zvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_set_zvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_zvec_set_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=x[i]; }
}

/**
 @if en
 @brief Combine real parts x_r and imaginary parts x_i into y.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x_r Input x_r.
 @param[in] x_i Input x_i.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_set_dvec_dvec(n, y, x_r, x_i);
 @endcode
 @see zvec.c
 @else
 @brief 実部 x_r と虚部 x_i を組み合わせて y に格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x_r 入力 x_r。
 @param[in] x_i 入力 x_i。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_set_dvec_dvec(n, y, x_r, x_i);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_set_dvec_dvec(int n, dcomplex *y, double *x_r, double *x_i)
{
  int i;
  for(i=0; i<n; i++){
    Z_R(y[i])=x_r[i];
    Z_I(y[i])=x_i[i];
  }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(x[i],NAN,NAN)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_set_nan(n, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(x[i],NAN,NAN)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_set_nan(n, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_set_nan(int n, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(x[i],NAN,NAN); }
}

/**
 @if en
 @brief Set signed infinities.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] rsgn Positive for +∞, negative for −∞, zero for NaN.
 @param[in] isgn Positive for +∞, negative for −∞, zero for NaN.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_set_inf(n, x, rsgn, isgn);
 @endcode
 @see zvec.c
 @else
 @brief 符号付き無限大を設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] rsgn 正なら +∞、負なら −∞、0 なら NaN。
 @param[in] isgn 正なら +∞、負なら −∞、0 なら NaN。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_set_inf(n, x, rsgn, isgn);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_set_inf(int n, dcomplex *x, int rsgn, int isgn)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(x[i],(rsgn>0 ? INFINITY : rsgn<0 ? -INFINITY : NAN),(isgn>0 ? INFINITY : isgn<0 ? -INFINITY : NAN)); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(x[i],0,0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_set_zeros(n, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(x[i],0,0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_set_zeros(n, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_set_zeros(int n, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(x[i],0,0); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(x[i],1,0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_set_ones(n, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(x[i],1,0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_set_ones(n, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_set_ones(int n, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(x[i],1,0); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `x[i]=a`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_set_all_z(n, x, a);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `x[i]=a` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_set_all_z(n, x, a);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_zvec_set_all_z(int n, dcomplex *x, dcomplex a)
{
  int i;
  for(i=0; i<n; i++){ x[i]=a; }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(x[i],a,0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_set_all_d(n, x, a);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(x[i],a,0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_set_all_d(n, x, a);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_set_all_d(int n, dcomplex *x, double a)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(x[i],a,0); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(x[i],real,imag)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @param[in] real Shared across iterations.
 @param[in] imag Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_set_all_dd(n, x, real, imag);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(x[i],real,imag)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] real 全反復で共通の入力。
 @param[in] imag 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_set_all_dd(n, x, real, imag);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_set_all_dd(int n, dcomplex *x, double real, double imag)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(x[i],real,imag); }
}

/**
 @if en
 @brief Set coordinate vector e_k.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] k Zero-based position, 0 ≤ k < n.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_set_unit(n, x, k);
 @endcode
 @see libis_zvec_set_zeros()
 @else
 @brief 第 k 基本ベクトルを設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] k 1 を置く位置。0 ≤ k < n。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_set_unit(n, x, k);
 @endcode
 @see libis_zvec_set_zeros()
 @endif
 */
void libis_zvec_set_unit(int n, dcomplex *x, int k)
{
  libis_zvec_set_zeros(n,x);
  Z_SET(x[k],1,0);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(x[i],i,0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_set_grid(n, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(x[i],i,0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_set_grid(n, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_set_grid(int n, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(x[i],i,0); }
}

/**
 @if en
 @brief Generate each real and imaginary component as a u + b with u in [0, 1].
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] a Input a.
 @param[in] b Input b.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_set_rand(n, x, a, b);
 @endcode
 @see libis_genrand_int32()
 @else
 @brief 実部と虚部をそれぞれ区間 [0, 1] の乱数 u から a u + b で生成。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_set_rand(n, x, a, b);
 @endcode
 @see libis_genrand_int32()
 @endif
 */
void libis_zvec_set_rand(int n, dcomplex *x, double a, double b){
  double xr,xi;
  int i;
  for(i=0; i<n; i++){
    xr=libis_genrand_int32();
    xi=libis_genrand_int32();
    xr/=0xffffffff;
    xi/=0xffffffff;
    xr=xr*a+b;
    xi=xi*a+b;
    Z_SET(x[i],xr,xi);
  }
}

/** @} */

/////////////////////////////////////////////////////

/** @name dcomplex型ベクトルの型変換 */
/** @{ */

/**
 @if en
 @brief Parse the input strings.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Parse each entry at the default multiprecision before conversion to double components. Keep input and output separate. No return value.
 @code{.c}
 libis_zvec_set_svec(n, y, x);
 @endcode
 @see libis_callocate(), libis_cset_s(), libis_cget_z(), libis_cmfree()
 @else
 @brief 入力文字列を数値に変換。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 各文字列を既定の多倍長精度で解釈してから各成分を double に変換する。入出力は別領域。戻り値なし。
 @code{.c}
 libis_zvec_set_svec(n, y, x);
 @endcode
 @see libis_callocate(), libis_cset_s(), libis_cget_z(), libis_cmfree()
 @endif
 */
void libis_zvec_set_svec(int n, dcomplex *y, char **x)
{
  int i;
  cmulti *a=NULL;
  a=libis_callocate();
  for(i=0; i<n; i++){
    libis_cset_s(a,x[i]);
    y[i]=libis_cget_z(a);
  }
  a=libis_cmfree(a);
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
 libis_zvec_get_svec(n, y, x, format, digits);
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
 libis_zvec_get_svec(n, y, x, format, digits);
 @endcode
 @see libis_char_renew_sprintf()
 @endif
 */
void libis_zvec_get_svec(int n, char **y, dcomplex *x, char format, int digits)
{
  if(n<=0) return;
  if(format!='e' && format!='f' && format!='g') format='g';
  if(digits<0) digits=6;
  char f[1024];
  int i;
  LIBIS_FORMAT(f,"%%-.%d%c%%+.%d%ci",digits,format,digits,format);
  for(i=0; i<n; i++){ y[i]=libis_char_renew_sprintf(y[i],NULL,f,Z_R(x[i]),Z_I(x[i])); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(y[i],x[i],0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_set_ivec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(y[i],x[i],0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_set_ivec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_set_ivec(int n, dcomplex *y, int *x)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(y[i],x[i],0); }
}

/**
 @if en
 @brief Truncate the real part toward zero. Clamp to int range and map NaN to zero.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_get_ivec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief 実部をゼロ方向に丸める。int の範囲を超えれば端値、NaN は零。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_get_ivec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_get_ivec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0;i<n;i++){ y[i]=libis_int_from_double(Z_R(x[i])); }
}

/**
 @if en
 @brief Truncate Z_R(x[i]) toward zero, clamping to int limits and mapping NaN to zero.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_ivec_set_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief Z_R(x[i]) を零方向に丸め、int の範囲に制限する。NaN は零とする。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_ivec_set_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_ivec_set_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0;i<n;i++){ y[i]=libis_int_from_double(Z_R(x[i])); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(y[i],x[i],0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_set_dvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(y[i],x[i],0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_set_dvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_set_dvec(int n, dcomplex *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(y[i],x[i],0); }
}

/**
 @if en
 @brief Keep only the real part. For `0 <= i < n`, evaluate `y[i]=Z_R(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_get_dvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief 実部だけを取り出す。`0 <= i < n` の各添字で `y[i]=Z_R(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_get_dvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_get_dvec(int n, double *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=Z_R(x[i]); }
}

/**
 @if en
 @brief Keep only the real part. For `0 <= i < n`, evaluate `y[i]=Z_R(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_set_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief 実部だけを取り出す。`0 <= i < n` の各添字で `y[i]=Z_R(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_set_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_dvec_set_zvec(int n, double *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=Z_R(x[i]); }
}

/** @} */

/////////////////////////////////////////////////////

/** @name dcomplex型ベクトルの要素の並び替え */
/** @{ */

/**
 @if en
 @brief Exchange corresponding entries.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in,out] y Initial data and updated result.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_swap(n, x, y);
 @endcode
 @see zvec.c
 @else
 @brief 対応する各要素を交換。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in,out] y 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_swap(n, x, y);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_swap(int n, dcomplex *x, dcomplex *y)
{
  int i;
  dcomplex value;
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
 libis_zvec_reverse(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 要素順を反転。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_reverse(n, x);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_reverse(int n, dcomplex *x)
{
  int i;
  dcomplex a;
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
 libis_zvec_swap_at(x, i, j);
 @endcode
 @see zvec.c
 @else
 @brief 指定した二つの要素を交換。
 @param[in,out] x 初期値と更新後の値。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_swap_at(x, i, j);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_swap_at(dcomplex *x, int i, int j)
{
  dcomplex a;
  a=x[i];
  x[i]=x[j];
  x[j]=a;
}

/**
 @if en
 @brief Replace x[i] with the original x[I[i]] for all i.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_swap_index(n, x, I);
 @endcode
 @see libis_zvec_allocate(), libis_zvec_copy_zvec_index(), libis_zvec_copy_zvec(), libis_zvec_free()
 @else
 @brief 各 x[i] を更新前の x[I[i]] に置き換える。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_swap_index(n, x, I);
 @endcode
 @see libis_zvec_allocate(), libis_zvec_copy_zvec_index(), libis_zvec_copy_zvec(), libis_zvec_free()
 @endif
 */
void libis_zvec_swap_index(int n, dcomplex *x, int *I)
{
  dcomplex *y=NULL;
  y=libis_zvec_allocate(n);
  libis_zvec_copy_zvec_index(n,y,x,I);
  libis_zvec_copy_zvec(n,x,y);
  y=libis_zvec_free(y);
}

/**
 @if en
 @brief Sort entries in place.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_sort(n, x, I);
 @endcode
 @see libis_ivec_set_grid(), libis_zvec_quick_sort()
 @else
 @brief 要素をその場で整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_sort(n, x, I);
 @endcode
 @see libis_ivec_set_grid(), libis_zvec_quick_sort()
 @endif
 */
void libis_zvec_sort(int n, dcomplex *x, int *I)
{
  if(I!=NULL){ libis_ivec_set_grid(n,I); }
  libis_zvec_quick_sort(n,x,I,0,n-1);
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
 libis_zvec_quick_sort(n, x, I, left, right);
 @endcode
 @see libis_zvec_swap_at(), libis_ivec_swap_at(), libis_lt_zz()
 @else
 @brief left から right の範囲を分割して整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in,out] I x と同時に並べ替える初期化済みの添字列。省略時は NULL。
 @param[in] left 左端。
 @param[in] right 右端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_quick_sort(n, x, I, left, right);
 @endcode
 @see libis_zvec_swap_at(), libis_ivec_swap_at(), libis_lt_zz()
 @endif
 */
void libis_zvec_quick_sort(int n, dcomplex *x, int *I, int left, int right)
{
  int i,last;
  /* Recurse only on the shorter partition to bound stack use. */
  while(left<right){
    int pivot=left+(right-left)/2;
    libis_zvec_swap_at(x,left,pivot);
    if(I!=NULL) libis_ivec_swap_at(I,left,pivot);
    last=left;
    for(i=left+1; i<=right; i++){
      if(libis_lt_zz(x[i],x[left])){
        ++last;
        libis_zvec_swap_at(x,last,i);
        if(I!=NULL) libis_ivec_swap_at(I,last,i);
      }
    }
    libis_zvec_swap_at(x,left,last);
    if(I!=NULL) libis_ivec_swap_at(I,left,last);
    if(last-left<right-last){
      libis_zvec_quick_sort(n,x,I,left,last-1);
      left=last+1;
    }else{
      libis_zvec_quick_sort(n,x,I,last+1,right);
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_sort_index(I, n, X);
 @endcode
 @see libis_zvec_allocate(), libis_zvec_copy_zvec(), libis_zvec_sort(), libis_zvec_free()
 @else
 @brief 整列順の添字を I に格納。
 @param[out] I 結果 I の格納先。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_sort_index(I, n, X);
 @endcode
 @see libis_zvec_allocate(), libis_zvec_copy_zvec(), libis_zvec_sort(), libis_zvec_free()
 @endif
 */
void libis_zvec_sort_index(int *I, int n, dcomplex *X)
{
  dcomplex *Y=NULL;
  Y=libis_zvec_allocate(n);
  libis_zvec_copy_zvec(n,Y,X);
  libis_zvec_sort(n,Y,I);
  Y=libis_zvec_free(Y);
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
 int result = libis_zvec_is_finite(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 全要素が有限かを判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return すべて有限なら 1（n = 0 を含む）、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_zvec_is_finite(n, x);
 @endcode
 @see zvec.c
 @endif
 */
int libis_zvec_is_finite(int n, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ if(!(isfinite(Z_R(x[i])) && isfinite(Z_I(x[i])))){ return 0; } }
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
 int result = libis_zvec_has_nonfinite(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 非有限値を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 条件を満たす要素が一つでもあれば 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_zvec_has_nonfinite(n, x);
 @endcode
 @see zvec.c
 @endif
 */
int libis_zvec_has_nonfinite(int n, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ if(!isfinite(Z_R(x[i])) || !isfinite(Z_I(x[i]))){ return 1; } }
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
 int result = libis_zvec_has_nan(n, x);
 @endcode
 @see zvec.c
 @else
 @brief NaN を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 条件を満たす要素が一つでもあれば 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_zvec_has_nan(n, x);
 @endcode
 @see zvec.c
 @endif
 */
int libis_zvec_has_nan(int n, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ if(isnan(Z_R(x[i])) || isnan(Z_I(x[i]))){ return 1; } }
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
 int result = libis_zvec_has_inf(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 無限大を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 条件を満たす要素が一つでもあれば 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_zvec_has_inf(n, x);
 @endcode
 @see zvec.c
 @endif
 */
int libis_zvec_has_inf(int n, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ if(isinf(Z_R(x[i])) || isinf(Z_I(x[i]))){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Detect a finite negative real entry with zero imaginary part.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return 1 if any entry satisfies the condition, otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 int result = libis_zvec_has_negative_real(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 虚部が 0 で実部が有限の負数となる要素を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 条件を満たす要素が一つでもあれば 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_zvec_has_negative_real(n, x);
 @endcode
 @see zvec.c
 @endif
 */
int libis_zvec_has_negative_real(int n, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ if(isfinite(Z_R(x[i])) && isfinite(Z_I(x[i])) && Z_I(x[i])==0 && Z_R(x[i])<0){ return 1; } }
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
 int result = libis_zvec_has_nan_finite(n, x, y);
 @endcode
 @see libis_zis_nan(), libis_zis_finite()
 @else
 @brief x が NaN で y が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 条件を満たす要素が一つでもあれば 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_zvec_has_nan_finite(n, x, y);
 @endcode
 @see libis_zis_nan(), libis_zis_finite()
 @endif
 */
int libis_zvec_has_nan_finite(int n, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ if(libis_zis_nan(x[i]) && libis_zis_finite(y[i])){ return 1; } }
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
 int result = libis_zvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see libis_zis_nan(), libis_zis_finite()
 @else
 @brief x が NaN で y と z が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @param[in] z 入力 z。
 @return 条件を満たす要素が一つでもあれば 1、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 int result = libis_zvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see libis_zis_nan(), libis_zis_finite()
 @endif
 */
int libis_zvec_has_nan_finite_finite(int n, dcomplex *x, dcomplex *y, dcomplex *z)
{
  int i;
  for(i=0; i<n; i++){ if(libis_zis_nan(x[i]) && libis_zis_finite(y[i]) && libis_zis_finite(z[i])){ return 1; } }
  return 0;
}

/** @} */

/////////////////////////////////////////////////////////////


/////////////////////////////////////////////////////

/** @name dcomplex型ベクトルの関数 y=f(x) */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_zget_exp(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zget_exp().
 @code{.c}
 libis_zvec_get_exp(n, y, x);
 @endcode
 @see libis_zget_exp()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_zget_exp(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zget_exp() に従う。
 @code{.c}
 libis_zvec_get_exp(n, y, x);
 @endcode
 @see libis_zget_exp()
 @endif
 */
void libis_zvec_get_exp(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zget_exp(x[i]); }
}

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `y[i]=x[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_copy_zvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief コピー。`0 <= i < n` の各添字で `y[i]=x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_copy_zvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void libis_zvec_copy_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=x[i]; }
}

/**
 @if en
 @brief Copy from the indexed source.
 @param[in] n Dimension n.
 @param[out] Y Result storage for Y.
 @param[in] X Input X.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_copy_zvec_index(n, Y, X, I);
 @endcode
 @see zvec.c
 @else
 @brief 添字で指定した入力から複製。
 @param[in] n 寸法 n。
 @param[out] Y 結果 Y の格納先。
 @param[in] X 入力 X。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_copy_zvec_index(n, Y, X, I);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_copy_zvec_index(int n, dcomplex *Y, dcomplex *X, int *I)
{
  int i;
  for(i=0; i<n; i++) Y[i]=X[I[i]];
}

/**
 @if en
 @brief Round toward negative infinity.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_intfloor_zvec(n, y, x);
 @endcode
 @see zvec.c
 @else
 @brief 負の無限大方向への整数化。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_intfloor_zvec(n, y, x);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_intfloor_zvec(int n, dcomplex *y, dcomplex *x){ int i; for(i=0; i<n; i++){ Z_R(y[i])=floor(Z_R(x[i])); Z_I(y[i])=floor(Z_I(x[i])); }}
/**
 @if en
 @brief Round toward positive infinity.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_intceil_zvec(n, y, x);
 @endcode
 @see zvec.c
 @else
 @brief 正の無限大方向への整数化。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_intceil_zvec(n, y, x);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_intceil_zvec (int n, dcomplex *y, dcomplex *x){ int i; for(i=0; i<n; i++){ Z_R(y[i])=ceil (Z_R(x[i])); Z_I(y[i])=ceil (Z_I(x[i])); }}
/**
 @if en
 @brief Round each component to the nearest integer, with ties away from zero.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_intround_zvec(n, y, x);
 @endcode
 @see zvec.c
 @else
 @brief 実部と虚部を最近接整数に丸める。中間値はゼロから遠い方を選ぶ。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_intround_zvec(n, y, x);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_intround_zvec(int n, dcomplex *y, dcomplex *x){ int i; for(i=0; i<n; i++){ Z_R(y[i])=round(Z_R(x[i])); Z_I(y[i])=round(Z_I(x[i])); }}
/**
 @if en
 @brief Truncate toward zero.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_inttrunc_zvec(n, y, x);
 @endcode
 @see zvec.c
 @else
 @brief ゼロ方向への整数化。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_inttrunc_zvec(n, y, x);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_inttrunc_zvec(int n, dcomplex *y, dcomplex *x){ int i; for(i=0; i<n; i++){ Z_R(y[i])=trunc(Z_R(x[i])); Z_I(y[i])=trunc(Z_I(x[i])); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_ztrunc10_z(x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ztrunc10_z().
 @code{.c}
 libis_zvec_trunc10_zvec(n, y, x, digits);
 @endcode
 @see libis_ztrunc10_z()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_ztrunc10_z(x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ztrunc10_z() に従う。
 @code{.c}
 libis_zvec_trunc10_zvec(n, y, x, digits);
 @endcode
 @see libis_ztrunc10_z()
 @endif
 */
void libis_zvec_trunc10_zvec(int n, dcomplex *y, dcomplex *x, int digits){ int i; for(i=0; i<n; i++){ y[i]=libis_ztrunc10_z(x[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_ztrunc2_z(x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ztrunc2_z().
 @code{.c}
 libis_zvec_trunc2_zvec(n, y, x, digits);
 @endcode
 @see libis_ztrunc2_z()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_ztrunc2_z(x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ztrunc2_z() に従う。
 @code{.c}
 libis_zvec_trunc2_zvec(n, y, x, digits);
 @endcode
 @see libis_ztrunc2_z()
 @endif
 */
void libis_zvec_trunc2_zvec( int n, dcomplex *y, dcomplex *x, int digits){ int i; for(i=0; i<n; i++){ y[i]=libis_ztrunc2_z(x[i],digits); }}

/**
 @if en
 @brief Negate.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_neg_zvec(n, y, x);
 @endcode
 @see zvec.c
 @else
 @brief 符号反転。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_neg_zvec(n, y, x);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_neg_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){
    Z_R(y[i])=-Z_R(x[i]);
    Z_I(y[i])=-Z_I(x[i]);
  }
}

/**
 @if en
 @brief Real part. For `0 <= i < n`, evaluate `y[i]=Z_R(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_real_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief 実部。`0 <= i < n` の各添字で `y[i]=Z_R(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_real_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_dvec_real_zvec(int n, double *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=Z_R(x[i]); }
}

/**
 @if en
 @brief Imaginary part. For `0 <= i < n`, evaluate `y[i]=Z_I(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_imag_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief 虚部。`0 <= i < n` の各添字で `y[i]=Z_I(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_imag_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_dvec_imag_zvec(int n, double *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=Z_I(x[i]); }
}

/**
 @if en
 @brief Complex conjugate.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_conj_zvec(n, y, x);
 @endcode
 @see zvec.c
 @else
 @brief 複素共役。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_conj_zvec(n, y, x);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_conj_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){
    Z_R(y[i])= Z_R(x[i]);
    Z_I(y[i])=-Z_I(x[i]);
  }
}

/**
 @if en
 @brief Absolute value. For `0 <= i < n`, evaluate `y[i]=Z_ABS(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_abs_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief 絶対値。`0 <= i < n` の各添字で `y[i]=Z_ABS(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_abs_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_dvec_abs_zvec(int n, double *y, dcomplex *x){
  int i;
  for(i=0; i<n; i++){ y[i]=Z_ABS(x[i]); }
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
 libis_zvec_normalize_zvec(n, y, x);
 @endcode
 @see libis_dnorm2_zvec(), libis_zvec_mul_zvec_dscalar()
 @else
 @brief ノルムの逆数を掛けて正規化。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_zvec_normalize_zvec(n, y, x);
 @endcode
 @see libis_dnorm2_zvec(), libis_zvec_mul_zvec_dscalar()
 @endif
 */
void libis_zvec_normalize_zvec(int n, dcomplex *y, dcomplex *x)
{
  double norm=0;
  norm=libis_dnorm2_zvec(n,x);
  libis_zvec_mul_zvec_dscalar(n,y,x,(1.0/norm));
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
 libis_zvec_normalize_sgn_zvec(n, y, x);
 @endcode
 @see libis_dnorm2_zvec(), libis_dmax_abs_zvec_index(), libis_znormalize_z(), libis_zvec_mul_zvec_zscalar()
 @else
 @brief 単位ノルムに正規化し、絶対値最大の最初の要素が正の実数になるように調整。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 libis_zvec_normalize_sgn_zvec(n, y, x);
 @endcode
 @see libis_dnorm2_zvec(), libis_dmax_abs_zvec_index(), libis_znormalize_z(), libis_zvec_mul_zvec_zscalar()
 @endif
 */
void libis_zvec_normalize_sgn_zvec(int n, dcomplex *y, dcomplex *x)
{
  int k;
  double norm=0;
  dcomplex a;
  norm=libis_dnorm2_zvec(n,x);
  libis_dmax_abs_zvec_index(n,x,&k);
  a=libis_znormalize_z(x[k]);
  Z_R(a)=Z_CONJ_R(a);
  Z_I(a)=Z_CONJ_I(a);
  Z_R(a)/=norm;
  Z_I(a)/=norm;
  libis_zvec_mul_zvec_zscalar(n,y,x,a);
}

/**
 @if en
 @brief One-norm.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return One-norm (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dnorm1_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 1 ノルム。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 1 ノルム（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dnorm1_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
double libis_dnorm1_zvec(int n, dcomplex *x)
{
  int i;
  double value=0;
  for(i=0; i<n; i++){
    value+=hypot(Z_R(x[i]),Z_I(x[i]));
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
 double result = libis_dnorm2_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief ユークリッドノルム。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return ユークリッドノルム（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dnorm2_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
double libis_dnorm2_zvec(int n, dcomplex *x)
{
  int i;
  double value=0;
  for(i=0;i<n;i++){
    value=hypot(value,Z_R(x[i]));
    value=hypot(value,Z_I(x[i]));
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
 double result = libis_dnorm_max_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 最大ノルム。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return NaN の絶対値を除いた最大の絶対値。残る値がなければ 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dnorm_max_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
double libis_dnorm_max_zvec(int n, dcomplex *x)
{
  int i;
  double value=0,foo;
  for(i=0; i<n; i++){
    foo=hypot(Z_R(x[i]),Z_I(x[i]));
    if(foo>value) value=foo;
  }
  return value;
}


/**
 @if en
 @brief Sum of squared magnitudes.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Sum of squared magnitudes (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dsum_pow2_abs_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 絶対値の二乗和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 絶対値の二乗和（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dsum_pow2_abs_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
double libis_dsum_pow2_abs_zvec(int n, dcomplex *x)
{
  double value=0;
  int i;
  for(i=0; i<n; i++){
    value+=Z_ABS2(x[i]);
  }
  return value;
}


/**
 @if en
 @brief Maximum magnitude.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Largest magnitude, ignoring NaN magnitudes. Return 0 if none remain.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 double result = libis_dmax_abs_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 絶対値の最大値。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return NaN の絶対値を除いた最大の絶対値。残る値がなければ 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dmax_abs_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
double libis_dmax_abs_zvec(int n, dcomplex *x)
{
  int i;
  double value=0,foo;
  for(i=0; i<n; i++){
    foo=hypot(Z_R(x[i]),Z_I(x[i]));
    if(foo>value){
      value=foo;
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
 double result = libis_dmin_abs_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 絶対値の最小値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 絶対値の最小値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dmin_abs_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
double libis_dmin_abs_zvec(int n, dcomplex *x)
{
  int i;
  double value,foo;
  value=hypot(Z_R(x[0]),Z_I(x[0]));
  for(i=1; i<n; i++){
    foo=hypot(Z_R(x[i]),Z_I(x[i]));
    if(foo<value){
      value=foo;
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
 double result = libis_dmax_abs_zvec_index(n, x, I);
 @endcode
 @see zvec.c
 @else
 @brief 絶対値の最大値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 最初の極値の添字（0 始まり）。不要なら NULL。
 @return 絶対値の最大値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dmax_abs_zvec_index(n, x, I);
 @endcode
 @see zvec.c
 @endif
 */
double libis_dmax_abs_zvec_index(int n, dcomplex *x, int *I)
{
  int i;
  double value=0,foo;
  value=hypot(Z_R(x[0]),Z_I(x[0]));
  if(I!=NULL) (*I)=0;
  for(i=1; i<n; i++){
    foo=hypot(Z_R(x[i]),Z_I(x[i]));
    if(foo>value){
      value=foo;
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
 double result = libis_dmin_abs_zvec_index(n, x, I);
 @endcode
 @see zvec.c
 @else
 @brief 絶対値の最小値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 最初の極値の添字（0 始まり）。不要なら NULL。
 @return 絶対値の最小値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dmin_abs_zvec_index(n, x, I);
 @endcode
 @see zvec.c
 @endif
 */
double libis_dmin_abs_zvec_index(int n, dcomplex *x, int *I)
{
  int i;
  double value,foo;
  value=hypot(Z_R(x[0]),Z_I(x[0]));
  if(I!=NULL) (*I)=0;
  for(i=1; i<n; i++){
    foo=hypot(Z_R(x[i]),Z_I(x[i]));
    if(foo<value){
      value=foo;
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
 @return Maximum entry (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 dcomplex result = libis_zmax_zvec(n, x);
 @endcode
 @see libis_gt_zz()
 @else
 @brief 最大要素。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 最大要素（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 dcomplex result = libis_zmax_zvec(n, x);
 @endcode
 @see libis_gt_zz()
 @endif
 */
dcomplex libis_zmax_zvec(int n, dcomplex *x)
{
  int i;
  dcomplex value;
  value=x[0];
  for(i=1; i<n; i++){
    if(libis_gt_zz(x[i],value)){ value=x[i]; }
  }
  return value;
}

/**
 @if en
 @brief Minimum entry.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Minimum entry (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 dcomplex result = libis_zmin_zvec(n, x);
 @endcode
 @see libis_lt_zz()
 @else
 @brief 最小要素。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 最小要素（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 dcomplex result = libis_zmin_zvec(n, x);
 @endcode
 @see libis_lt_zz()
 @endif
 */
dcomplex libis_zmin_zvec(int n, dcomplex *x)
{
  int i;
  dcomplex value=x[0];
  for(i=1; i<n; i++){
    if(libis_lt_zz(x[i],value)){ value=x[i]; }
  }
  return value;
}

/**
 @if en
 @brief Sum the entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Sum the entries (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 dcomplex result = libis_zsum_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 要素の総和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 要素の総和（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 dcomplex result = libis_zsum_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex libis_zsum_zvec(int n, dcomplex *x)
{
  dcomplex value;
  int i;
  Z_SET(value,0,0);
  for(i=0; i<n; i++){
    Z_ADD(value,x[i]);
  }
  return value;
}

/**
 @if en
 @brief Arithmetic mean, sum divided by n.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Arithmetic mean, sum divided by n (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 dcomplex result = libis_zvec_average(n, x);
 @endcode
 @see libis_zsum_zvec()
 @else
 @brief 算術平均（総和を n で除算）。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 算術平均（総和を n で除算）（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 dcomplex result = libis_zvec_average(n, x);
 @endcode
 @see libis_zsum_zvec()
 @endif
 */
dcomplex libis_zvec_average(int n, dcomplex *x)
{
  dcomplex value;
  value=libis_zsum_zvec(n,x);
  Z_R(value)/=n;
  Z_I(value)/=n;
  return value;
}

/**
 @if en
 @brief Arithmetic mean, sum divided by n.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Arithmetic mean, sum divided by n (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 dcomplex result = libis_zaverage_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 算術平均（総和を n で除算）。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 算術平均（総和を n で除算）（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 dcomplex result = libis_zaverage_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex libis_zaverage_zvec(int n, dcomplex *x)
{
  return libis_zvec_average(n,x);
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `y[i]=libis_zsqrt_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zsqrt_z().
 @code{.c}
 libis_zvec_sqrt_zvec(n, y, x);
 @endcode
 @see libis_zsqrt_z()
 @else
 @brief 平方根。`0 <= i < n` の各添字で `y[i]=libis_zsqrt_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zsqrt_z() に従う。
 @code{.c}
 libis_zvec_sqrt_zvec(n, y, x);
 @endcode
 @see libis_zsqrt_z()
 @endif
 */
void libis_zvec_sqrt_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zsqrt_z(x[i]); }
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `y[i]=libis_zsqrt_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zsqrt_d().
 @code{.c}
 libis_zvec_sqrt_dvec(n, y, x);
 @endcode
 @see libis_zsqrt_d()
 @else
 @brief 平方根。`0 <= i < n` の各添字で `y[i]=libis_zsqrt_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zsqrt_d() に従う。
 @code{.c}
 libis_zvec_sqrt_dvec(n, y, x);
 @endcode
 @see libis_zsqrt_d()
 @endif
 */
void libis_zvec_sqrt_dvec(int n, dcomplex *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zsqrt_d(x[i]); }
}

/**
 @if en
 @brief Exponential. For `0 <= i < n`, evaluate `y[i]=libis_zexp_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zexp_z().
 @code{.c}
 libis_zvec_exp_zvec(n, y, x);
 @endcode
 @see libis_zexp_z()
 @else
 @brief 指数関数。`0 <= i < n` の各添字で `y[i]=libis_zexp_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zexp_z() に従う。
 @code{.c}
 libis_zvec_exp_zvec(n, y, x);
 @endcode
 @see libis_zexp_z()
 @endif
 */
void libis_zvec_exp_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zexp_z(x[i]); }
}

/**
 @if en
 @brief Exponential. For `0 <= i < n`, evaluate `y[i]=libis_zexp_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zexp_d().
 @code{.c}
 libis_zvec_exp_dvec(n, y, x);
 @endcode
 @see libis_zexp_d()
 @else
 @brief 指数関数。`0 <= i < n` の各添字で `y[i]=libis_zexp_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zexp_d() に従う。
 @code{.c}
 libis_zvec_exp_dvec(n, y, x);
 @endcode
 @see libis_zexp_d()
 @endif
 */
void libis_zvec_exp_dvec(int n, dcomplex *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zexp_d(x[i]); }
}

/**
 @if en
 @brief Natural logarithm. For `0 <= i < n`, evaluate `y[i]=libis_zlog_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zlog_z().
 @code{.c}
 libis_zvec_log_zvec(n, y, x);
 @endcode
 @see libis_zlog_z()
 @else
 @brief 自然対数。`0 <= i < n` の各添字で `y[i]=libis_zlog_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zlog_z() に従う。
 @code{.c}
 libis_zvec_log_zvec(n, y, x);
 @endcode
 @see libis_zlog_z()
 @endif
 */
void libis_zvec_log_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zlog_z(x[i]); }
}

/**
 @if en
 @brief Natural logarithm. For `0 <= i < n`, evaluate `y[i]=libis_zlog_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zlog_d().
 @code{.c}
 libis_zvec_log_dvec(n, y, x);
 @endcode
 @see libis_zlog_d()
 @else
 @brief 自然対数。`0 <= i < n` の各添字で `y[i]=libis_zlog_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zlog_d() に従う。
 @code{.c}
 libis_zvec_log_dvec(n, y, x);
 @endcode
 @see libis_zlog_d()
 @endif
 */
void libis_zvec_log_dvec(int n, dcomplex *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zlog_d(x[i]); }
}

/**
 @if en
 @brief Base-10 logarithm. For `0 <= i < n`, evaluate `y[i]=libis_zlog10_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zlog10_z().
 @code{.c}
 libis_zvec_log10_zvec(n, y, x);
 @endcode
 @see libis_zlog10_z()
 @else
 @brief 常用対数。`0 <= i < n` の各添字で `y[i]=libis_zlog10_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zlog10_z() に従う。
 @code{.c}
 libis_zvec_log10_zvec(n, y, x);
 @endcode
 @see libis_zlog10_z()
 @endif
 */
void libis_zvec_log10_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zlog10_z(x[i]); }
}

/**
 @if en
 @brief Base-10 logarithm. For `0 <= i < n`, evaluate `y[i]=libis_zlog10_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zlog10_d().
 @code{.c}
 libis_zvec_log10_dvec(n, y, x);
 @endcode
 @see libis_zlog10_d()
 @else
 @brief 常用対数。`0 <= i < n` の各添字で `y[i]=libis_zlog10_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zlog10_d() に従う。
 @code{.c}
 libis_zvec_log10_dvec(n, y, x);
 @endcode
 @see libis_zlog10_d()
 @endif
 */
void libis_zvec_log10_dvec(int n, dcomplex *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zlog10_d(x[i]); }
}

/**
 @if en
 @brief Base-2 logarithm. For `0 <= i < n`, evaluate `y[i]=libis_zlog2_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zlog2_z().
 @code{.c}
 libis_zvec_log2_zvec(n, y, x);
 @endcode
 @see libis_zlog2_z()
 @else
 @brief 底 2 の対数。`0 <= i < n` の各添字で `y[i]=libis_zlog2_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zlog2_z() に従う。
 @code{.c}
 libis_zvec_log2_zvec(n, y, x);
 @endcode
 @see libis_zlog2_z()
 @endif
 */
void libis_zvec_log2_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zlog2_z(x[i]); }
}

/**
 @if en
 @brief Base-2 logarithm. For `0 <= i < n`, evaluate `y[i]=libis_zlog2_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zlog2_d().
 @code{.c}
 libis_zvec_log2_dvec(n, y, x);
 @endcode
 @see libis_zlog2_d()
 @else
 @brief 底 2 の対数。`0 <= i < n` の各添字で `y[i]=libis_zlog2_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zlog2_d() に従う。
 @code{.c}
 libis_zvec_log2_dvec(n, y, x);
 @endcode
 @see libis_zlog2_d()
 @endif
 */
void libis_zvec_log2_dvec(int n, dcomplex *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zlog2_d(x[i]); }
}

/** @} */

/////////////////////////////////////////////////////

/** @name dcomplex型ベクトルの関数 z=f(x,y) */
/** @{ */

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=libis_zadd_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zadd_zz().
 @code{.c}
 libis_zvec_add_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_zadd_zz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=libis_zadd_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zadd_zz() に従う。
 @code{.c}
 libis_zvec_add_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_zadd_zz()
 @endif
 */
void libis_zvec_add_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zadd_zz(x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=libis_zadd_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zadd_zd().
 @code{.c}
 libis_zvec_add_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_zadd_zd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=libis_zadd_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zadd_zd() に従う。
 @code{.c}
 libis_zvec_add_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_zadd_zd()
 @endif
 */
void libis_zvec_add_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zadd_zd(x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=libis_zadd_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zadd_dz().
 @code{.c}
 libis_zvec_add_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_zadd_dz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=libis_zadd_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zadd_dz() に従う。
 @code{.c}
 libis_zvec_add_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_zadd_dz()
 @endif
 */
void libis_zvec_add_dvec_zvec(int n, dcomplex *z, double *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zadd_dz(x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=libis_zadd_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zadd_zz().
 @code{.c}
 libis_zvec_add_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zadd_zz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=libis_zadd_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zadd_zz() に従う。
 @code{.c}
 libis_zvec_add_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zadd_zz()
 @endif
 */
void libis_zvec_add_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zadd_zz(x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=libis_zadd_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zadd_zd().
 @code{.c}
 libis_zvec_add_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_zadd_zd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=libis_zadd_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zadd_zd() に従う。
 @code{.c}
 libis_zvec_add_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_zadd_zd()
 @endif
 */
void libis_zvec_add_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zadd_zd(x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=libis_zadd_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zadd_dz().
 @code{.c}
 libis_zvec_add_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zadd_dz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=libis_zadd_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zadd_dz() に従う。
 @code{.c}
 libis_zvec_add_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zadd_dz()
 @endif
 */
void libis_zvec_add_dvec_zscalar(int n, dcomplex *z, double *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zadd_dz(x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=libis_zadd_zz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zadd_zz().
 @code{.c}
 libis_zvec_add_zscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zadd_zz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=libis_zadd_zz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zadd_zz() に従う。
 @code{.c}
 libis_zvec_add_zscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zadd_zz()
 @endif
 */
void libis_zvec_add_zscalar_zvec(int n, dcomplex *z, dcomplex x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zadd_zz(x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=libis_zadd_zd(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zadd_zd().
 @code{.c}
 libis_zvec_add_zscalar_dvec(n, z, x, y);
 @endcode
 @see libis_zadd_zd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=libis_zadd_zd(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zadd_zd() に従う。
 @code{.c}
 libis_zvec_add_zscalar_dvec(n, z, x, y);
 @endcode
 @see libis_zadd_zd()
 @endif
 */
void libis_zvec_add_zscalar_dvec(int n, dcomplex *z, dcomplex x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zadd_zd(x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=libis_zadd_dz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zadd_dz().
 @code{.c}
 libis_zvec_add_dscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zadd_dz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=libis_zadd_dz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zadd_dz() に従う。
 @code{.c}
 libis_zvec_add_dscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zadd_dz()
 @endif
 */
void libis_zvec_add_dscalar_zvec(int n, dcomplex *z, double x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zadd_dz(x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=libis_zsub_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zsub_zz().
 @code{.c}
 libis_zvec_sub_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_zsub_zz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=libis_zsub_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zsub_zz() に従う。
 @code{.c}
 libis_zvec_sub_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_zsub_zz()
 @endif
 */
void libis_zvec_sub_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zsub_zz(x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=libis_zsub_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zsub_zd().
 @code{.c}
 libis_zvec_sub_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_zsub_zd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=libis_zsub_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zsub_zd() に従う。
 @code{.c}
 libis_zvec_sub_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_zsub_zd()
 @endif
 */
void libis_zvec_sub_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zsub_zd(x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=libis_zsub_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zsub_dz().
 @code{.c}
 libis_zvec_sub_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_zsub_dz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=libis_zsub_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zsub_dz() に従う。
 @code{.c}
 libis_zvec_sub_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_zsub_dz()
 @endif
 */
void libis_zvec_sub_dvec_zvec(int n, dcomplex *z, double *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zsub_dz(x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=libis_zsub_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zsub_zz().
 @code{.c}
 libis_zvec_sub_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zsub_zz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=libis_zsub_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zsub_zz() に従う。
 @code{.c}
 libis_zvec_sub_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zsub_zz()
 @endif
 */
void libis_zvec_sub_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zsub_zz(x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=libis_zsub_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zsub_zd().
 @code{.c}
 libis_zvec_sub_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_zsub_zd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=libis_zsub_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zsub_zd() に従う。
 @code{.c}
 libis_zvec_sub_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_zsub_zd()
 @endif
 */
void libis_zvec_sub_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zsub_zd(x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=libis_zsub_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zsub_dz().
 @code{.c}
 libis_zvec_sub_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zsub_dz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=libis_zsub_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zsub_dz() に従う。
 @code{.c}
 libis_zvec_sub_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zsub_dz()
 @endif
 */
void libis_zvec_sub_dvec_zscalar(int n, dcomplex *z, double *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zsub_dz(x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=libis_zsub_zz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zsub_zz().
 @code{.c}
 libis_zvec_sub_zscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zsub_zz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=libis_zsub_zz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zsub_zz() に従う。
 @code{.c}
 libis_zvec_sub_zscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zsub_zz()
 @endif
 */
void libis_zvec_sub_zscalar_zvec(int n, dcomplex *z, dcomplex x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zsub_zz(x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=libis_zsub_zd(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zsub_zd().
 @code{.c}
 libis_zvec_sub_zscalar_dvec(n, z, x, y);
 @endcode
 @see libis_zsub_zd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=libis_zsub_zd(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zsub_zd() に従う。
 @code{.c}
 libis_zvec_sub_zscalar_dvec(n, z, x, y);
 @endcode
 @see libis_zsub_zd()
 @endif
 */
void libis_zvec_sub_zscalar_dvec(int n, dcomplex *z, dcomplex x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zsub_zd(x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=libis_zsub_dz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zsub_dz().
 @code{.c}
 libis_zvec_sub_dscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zsub_dz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=libis_zsub_dz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zsub_dz() に従う。
 @code{.c}
 libis_zvec_sub_dscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zsub_dz()
 @endif
 */
void libis_zvec_sub_dscalar_zvec(int n, dcomplex *z, double x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zsub_dz(x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=libis_zmul_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zmul_zz().
 @code{.c}
 libis_zvec_mul_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_zmul_zz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=libis_zmul_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zmul_zz() に従う。
 @code{.c}
 libis_zvec_mul_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_zmul_zz()
 @endif
 */
void libis_zvec_mul_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zmul_zz(x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=libis_zmul_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zmul_zd().
 @code{.c}
 libis_zvec_mul_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_zmul_zd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=libis_zmul_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zmul_zd() に従う。
 @code{.c}
 libis_zvec_mul_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_zmul_zd()
 @endif
 */
void libis_zvec_mul_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zmul_zd(x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=libis_zmul_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zmul_dz().
 @code{.c}
 libis_zvec_mul_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_zmul_dz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=libis_zmul_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zmul_dz() に従う。
 @code{.c}
 libis_zvec_mul_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_zmul_dz()
 @endif
 */
void libis_zvec_mul_dvec_zvec(int n, dcomplex *z, double *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zmul_dz(x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=libis_zmul_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zmul_zz().
 @code{.c}
 libis_zvec_mul_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zmul_zz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=libis_zmul_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zmul_zz() に従う。
 @code{.c}
 libis_zvec_mul_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zmul_zz()
 @endif
 */
void libis_zvec_mul_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zmul_zz(x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=libis_zmul_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zmul_zd().
 @code{.c}
 libis_zvec_mul_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_zmul_zd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=libis_zmul_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zmul_zd() に従う。
 @code{.c}
 libis_zvec_mul_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_zmul_zd()
 @endif
 */
void libis_zvec_mul_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zmul_zd(x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=libis_zmul_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zmul_dz().
 @code{.c}
 libis_zvec_mul_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zmul_dz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=libis_zmul_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zmul_dz() に従う。
 @code{.c}
 libis_zvec_mul_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zmul_dz()
 @endif
 */
void libis_zvec_mul_dvec_zscalar(int n, dcomplex *z, double *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zmul_dz(x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=libis_zmul_zz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zmul_zz().
 @code{.c}
 libis_zvec_mul_zscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zmul_zz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=libis_zmul_zz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zmul_zz() に従う。
 @code{.c}
 libis_zvec_mul_zscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zmul_zz()
 @endif
 */
void libis_zvec_mul_zscalar_zvec(int n, dcomplex *z, dcomplex x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zmul_zz(x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=libis_zmul_zd(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zmul_zd().
 @code{.c}
 libis_zvec_mul_zscalar_dvec(n, z, x, y);
 @endcode
 @see libis_zmul_zd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=libis_zmul_zd(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zmul_zd() に従う。
 @code{.c}
 libis_zvec_mul_zscalar_dvec(n, z, x, y);
 @endcode
 @see libis_zmul_zd()
 @endif
 */
void libis_zvec_mul_zscalar_dvec(int n, dcomplex *z, dcomplex x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zmul_zd(x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=libis_zmul_dz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zmul_dz().
 @code{.c}
 libis_zvec_mul_dscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zmul_dz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=libis_zmul_dz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zmul_dz() に従う。
 @code{.c}
 libis_zvec_mul_dscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zmul_dz()
 @endif
 */
void libis_zvec_mul_dscalar_zvec(int n, dcomplex *z, double x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zmul_dz(x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=libis_zdiv_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zdiv_zz().
 @code{.c}
 libis_zvec_div_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_zdiv_zz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=libis_zdiv_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zdiv_zz() に従う。
 @code{.c}
 libis_zvec_div_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_zdiv_zz()
 @endif
 */
void libis_zvec_div_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zdiv_zz(x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=libis_zdiv_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zdiv_zd().
 @code{.c}
 libis_zvec_div_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_zdiv_zd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=libis_zdiv_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zdiv_zd() に従う。
 @code{.c}
 libis_zvec_div_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_zdiv_zd()
 @endif
 */
void libis_zvec_div_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zdiv_zd(x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=libis_zdiv_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zdiv_dz().
 @code{.c}
 libis_zvec_div_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_zdiv_dz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=libis_zdiv_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zdiv_dz() に従う。
 @code{.c}
 libis_zvec_div_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_zdiv_dz()
 @endif
 */
void libis_zvec_div_dvec_zvec(int n, dcomplex *z, double *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zdiv_dz(x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=libis_zdiv_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zdiv_zz().
 @code{.c}
 libis_zvec_div_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zdiv_zz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=libis_zdiv_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zdiv_zz() に従う。
 @code{.c}
 libis_zvec_div_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zdiv_zz()
 @endif
 */
void libis_zvec_div_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zdiv_zz(x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=libis_zdiv_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zdiv_zd().
 @code{.c}
 libis_zvec_div_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_zdiv_zd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=libis_zdiv_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zdiv_zd() に従う。
 @code{.c}
 libis_zvec_div_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_zdiv_zd()
 @endif
 */
void libis_zvec_div_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zdiv_zd(x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=libis_zdiv_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zdiv_dz().
 @code{.c}
 libis_zvec_div_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zdiv_dz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=libis_zdiv_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zdiv_dz() に従う。
 @code{.c}
 libis_zvec_div_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_zdiv_dz()
 @endif
 */
void libis_zvec_div_dvec_zscalar(int n, dcomplex *z, double *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zdiv_dz(x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=libis_zdiv_zz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zdiv_zz().
 @code{.c}
 libis_zvec_div_zscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zdiv_zz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=libis_zdiv_zz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zdiv_zz() に従う。
 @code{.c}
 libis_zvec_div_zscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zdiv_zz()
 @endif
 */
void libis_zvec_div_zscalar_zvec(int n, dcomplex *z, dcomplex x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zdiv_zz(x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=libis_zdiv_zd(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zdiv_zd().
 @code{.c}
 libis_zvec_div_zscalar_dvec(n, z, x, y);
 @endcode
 @see libis_zdiv_zd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=libis_zdiv_zd(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zdiv_zd() に従う。
 @code{.c}
 libis_zvec_div_zscalar_dvec(n, z, x, y);
 @endcode
 @see libis_zdiv_zd()
 @endif
 */
void libis_zvec_div_zscalar_dvec(int n, dcomplex *z, dcomplex x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zdiv_zd(x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=libis_zdiv_dz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zdiv_dz().
 @code{.c}
 libis_zvec_div_dscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zdiv_dz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=libis_zdiv_dz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zdiv_dz() に従う。
 @code{.c}
 libis_zvec_div_dscalar_zvec(n, z, x, y);
 @endcode
 @see libis_zdiv_dz()
 @endif
 */
void libis_zvec_div_dscalar_zvec(int n, dcomplex *z, double x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zdiv_dz(x,y[i]); }
}

/**
 @if en
 @brief Hermitian inner product with x conjugated.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Inner product (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 dcomplex result = libis_zinnprod_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @else
 @brief x の共役を取るエルミート内積。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 内積（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 dcomplex result = libis_zinnprod_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex libis_zinnprod_zvec_zvec(int n, dcomplex *x, dcomplex *y)
{
  int i;
  dcomplex value;
  Z_SET(value,0,0);
  for(i=0; i<n; i++){
    Z_ADD_DOT(value,x[i],y[i]);
  }
  return value;
}

/**
 @if en
 @brief Raise x to the integer power n.
 @param[in] x Input x.
 @param[in] n Integer exponent, including INT_MIN. For negative exponents use nonzero x.
 @return Raise x to the integer power n (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double.
 @code{.c}
 dcomplex result = libis_zpow_zi(x, n);
 @endcode
 @see zvec.c
 @else
 @brief x の整数 n 乗。
 @param[in] x 入力 x。
 @param[in] n INT_MIN を含む整数指数。負の指数には非零の x を使う。
 @return x の整数 n 乗（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 dcomplex result = libis_zpow_zi(x, n);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex libis_zpow_zi(dcomplex x, int n)
{
  unsigned int k=n<0 ? 0u-(unsigned int)n : (unsigned int)n;
  dcomplex y,a;
  Z_SET(y,1,0);
  if(n<0){
    double scale=fmax(fabs(Z_R(x)),fabs(Z_I(x)));
    if(scale>0 && isfinite(scale)){
      Z_R(x)/=scale;
      Z_I(x)/=scale;
      Z_SET_INV(a,x);
      Z_SET(x,Z_R(a)/scale,Z_I(a)/scale);
    }else{ Z_SET_INV(a,x); x=a; }
  }
  while(k){
    if(k&1u){ Z_SET_TIMES(a,y,x); y=a; }
    k>>=1;
    if(k){ Z_SET_TIMES(a,x,x); x=a; }
  }
  return y;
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
 double result = libis_ddcos_abs_zvec_zvec(n, x, y);
 @endcode
 @see libis_dnorm2_zvec(), libis_zinnprod_zvec_zvec()
 @else
 @brief 方向余弦の絶対値。零ベクトルを含む場合は NaN。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 方向余弦の絶対値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @warning 零ベクトルを含むと NaN を返す。
 @code{.c}
 double result = libis_ddcos_abs_zvec_zvec(n, x, y);
 @endcode
 @see libis_dnorm2_zvec(), libis_zinnprod_zvec_zvec()
 @endif
 */
double libis_ddcos_abs_zvec_zvec(int n, dcomplex *x, dcomplex *y)
{
  int i;
  double sx=0,sy=0,xx=0,yy=0,re=0,im=0;
  for(i=0;i<n;i++){
    sx=fmax(sx,fmax(fabs(Z_R(x[i])),fabs(Z_I(x[i]))));
    sy=fmax(sy,fmax(fabs(Z_R(y[i])),fabs(Z_I(y[i]))));
  }
  if(sx==0 || sy==0) return NAN;
  for(i=0;i<n;i++){
    double a=Z_R(x[i])/sx,b=Z_I(x[i])/sx,c=Z_R(y[i])/sy,d=Z_I(y[i])/sy;
    xx+=a*a+b*b;
    yy+=c*c+d*d;
    re+=a*c+b*d;
    im+=a*d-b*c;
  }
  return hypot(re,im)/sqrt(xx*yy);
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
 double result = libis_dangle_zvec_zvec(n, x, y);
 @endcode
 @see libis_ddcos_abs_zvec_zvec()
 @else
 @brief 正規化内積の絶対値から求める角度。0 から π/2 ラジアン。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 角度をラジアンで計算（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @warning 零ベクトルを含むと NaN を返す。
 @code{.c}
 double result = libis_dangle_zvec_zvec(n, x, y);
 @endcode
 @see libis_ddcos_abs_zvec_zvec()
 @endif
 */
double libis_dangle_zvec_zvec(int n, dcomplex *x, dcomplex *y)
{
  double theta;
  theta=libis_ddcos_abs_zvec_zvec(n,x,y);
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
 double result = libis_ddeg_angle_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @else
 @brief 正規化内積の絶対値から求める角度。0 から 90 度。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 角度を度単位で計算（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @warning 零ベクトルを含むと NaN を返す。
 @code{.c}
 double result = libis_ddeg_angle_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @endif
 */
double libis_ddeg_angle_zvec_zvec(int n, dcomplex *x, dcomplex *y)
{
  return libis_dangle_zvec_zvec(n,x,y)*(180.0/M_PI);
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
 double result = libis_dsum_abs_sub_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @else
 @brief 差の絶対値の総和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 差の絶対値の総和（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dsum_abs_sub_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @endif
 */
double libis_dsum_abs_sub_zvec_zvec(int n, dcomplex *x, dcomplex *y)
{
  int i;
  double value;
  value=0.0;
  for(i=0; i<n; i++) value+=hypot(Z_R(x[i])-Z_R(y[i]),Z_I(x[i])-Z_I(y[i]));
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
 double result = libis_dmax_abs_sub_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @else
 @brief 差の絶対値の最大値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 差の絶対値の最大値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。
 @code{.c}
 double result = libis_dmax_abs_sub_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @endif
 */
double libis_dmax_abs_sub_zvec_zvec(int n, dcomplex *x, dcomplex *y)
{
  int i;
  double value,a;
  value=hypot(Z_R(x[0])-Z_R(y[0]),Z_I(x[0])-Z_I(y[0]));
  for(i=1; i<n; i++){
    a=hypot(Z_R(x[i])-Z_R(y[i]),Z_I(x[i])-Z_I(y[i]));
    if(a>value) value=a;
  }
  return value;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `z[i]=Z_DIST(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_abs_sub_zvec_zvec(n, z, x, y);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `z[i]=Z_DIST(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_abs_sub_zvec_zvec(n, z, x, y);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_dvec_abs_sub_zvec_zvec(int n, double *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=Z_DIST(x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `z[i]=Z_DIST(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_dvec_abs_sub_zvec_zscalar(n, z, x, y);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `z[i]=Z_DIST(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_dvec_abs_sub_zvec_zscalar(n, z, x, y);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_dvec_abs_sub_zvec_zscalar(int n, double *z, dcomplex *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=Z_DIST(x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `z[i]=libis_zmax2_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zmax2_zz().
 @code{.c}
 libis_zvec_max2_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_zmax2_zz()
 @else
 @brief `0 <= i < n` の各添字で `z[i]=libis_zmax2_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zmax2_zz() に従う。
 @code{.c}
 libis_zvec_max2_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_zmax2_zz()
 @endif
 */
void libis_zvec_max2_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zmax2_zz(x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `z[i]=libis_zmin2_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zmin2_zz().
 @code{.c}
 libis_zvec_min2_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_zmin2_zz()
 @else
 @brief `0 <= i < n` の各添字で `z[i]=libis_zmin2_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zmin2_zz() に従う。
 @code{.c}
 libis_zvec_min2_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_zmin2_zz()
 @endif
 */
void libis_zvec_min2_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=libis_zmin2_zz(x[i],y[i]); }
}

/** @} */

/////////////////////////////////////////////////////

/** @name dcomplex型ベクトルの関数 y=y+f(x) */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_ADD_TIMES(y[i],a,x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] y Initial value and updated result.
 @param[in] a Shared across iterations.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_add_mul_zscalar_zvec(n, y, a, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_ADD_TIMES(y[i],a,x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] a 全反復で共通の入力。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_add_mul_zscalar_zvec(n, y, a, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_add_mul_zscalar_zvec(int n, dcomplex *y, dcomplex a, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){
    Z_ADD_TIMES(y[i],a,x[i]);
  }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SUB_TIMES(y[i],a,x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[in,out] y Initial value and updated result.
 @param[in] a Shared across iterations.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_sub_mul_zscalar_zvec(n, y, a, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SUB_TIMES(y[i],a,x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] a 全反復で共通の入力。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_sub_mul_zscalar_zvec(n, y, a, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_sub_mul_zscalar_zvec(int n, dcomplex *y, dcomplex a, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){
    Z_SUB_TIMES(y[i],a,x[i]);
  }
}

/**
 @if en
 @brief Remove the projection onto a unit vector.
 @param[in] n Positive element count.
 @param[in,out] y Initial data and updated result.
 @param[in] x Unit vector defining the direction to remove.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_orthogonalize(n, y, x);
 @endcode
 @see libis_zinnprod_zvec_zvec(), libis_zvec_add_mul_zscalar_zvec()
 @else
 @brief 単位ベクトル方向の射影を除去。
 @param[in] n 正の要素数。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 取り除く方向の単位ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_orthogonalize(n, y, x);
 @endcode
 @see libis_zinnprod_zvec_zvec(), libis_zvec_add_mul_zscalar_zvec()
 @endif
 */
void libis_zvec_orthogonalize(int n, dcomplex *y, dcomplex *x)
{
  dcomplex dot;
  dot=libis_zinnprod_zvec_zvec(n,x,y);
  Z_R(dot)=-Z_R(dot);
  Z_I(dot)=-Z_I(dot);
  libis_zvec_add_mul_zscalar_zvec(n,y,dot,x);
}


/** @} */

/////////////////////////////////////////////////////

/** @name I/O */
/** @{ */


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
 libis_zvec_print(n, x, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_zvec_get_svec(), libis_svec_print(), libis_svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。省略時は NULL。
 @param[in] format f、e、g のいずれか。その他は g。
 @param[in] digits 負の場合は 6。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_print(n, x, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_zvec_get_svec(), libis_svec_print(), libis_svec_free()
 @endif
 */
void libis_zvec_print(int n, dcomplex *x, char *name, char format, int digits)
{
  char **s=NULL;
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=libis_svec_allocate(n);
  libis_zvec_get_svec(n,s,x,format,digits);
  libis_svec_print(n,s,name);
  s=libis_svec_free(n,s);
}

/**
 @if en
 @brief Write i + offset and the real and imaginary parts of x[i] on each line.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_zvec_save(n, x, offset, "%s", "vector.txt");
 @endcode
 @see zvec.c
 @else
 @brief 各行に i + offset と x[i] の実部、虚部を書き出す。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_zvec_save(n, x, offset, "%s", "vector.txt");
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_save(int n, dcomplex *x, int offset, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp);   // file name
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); } // open
  for(i=0; i<n; i++){ if(fprintf(fid,"%lld\t%+.20e\t%+.20e\n",(long long)i+offset,Z_R(x[i]),Z_I(x[i]))<0){ LIBIS_FAIL(); } } // write
  if(fclose(fid)!=0){ LIBIS_FAIL(); } // close
}

/**
 @if en
 @brief Write the real and imaginary parts of each entry on one line without an index.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_zvec_save_cplane(n, x, "%s", "vector.txt");
 @endcode
 @see zvec.c
 @else
 @brief 各要素の実部と虚部を添字なしで 1 行ずつ書き出す。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_zvec_save_cplane(n, x, "%s", "vector.txt");
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_save_cplane(int n, dcomplex *x, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp);   // file name
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); } // open
  for(i=0; i<n; i++){ if(fprintf(fid,"%+.20e\t%+.20e\n",Z_R(x[i]),Z_I(x[i]))<0){ LIBIS_FAIL(); } } // write
  if(fclose(fid)!=0){ LIBIS_FAIL(); } // close
}

/**
 @if en
 @brief Write the real part, imaginary part and label[i] + offset on each line.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] label Input label.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_zvec_save_cplane_label(n, x, offset, label, "%s", "vector.txt");
 @endcode
 @see zvec.c
 @else
 @brief 各行に実部、虚部、label[i] + offset を書き出す。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] label 入力 label。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_zvec_save_cplane_label(n, x, offset, label, "%s", "vector.txt");
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_save_cplane_label(int n, dcomplex *x, int offset, int *label, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp); // file name
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cannot open file: %s\n",fname); LIBIS_FAIL(); } // open
  for(i=0; i<n; i++){ if(fprintf(fid,"%+.20e\t%+.20e\t%lld\n",Z_R(x[i]),Z_I(x[i]),(long long)label[i]+offset)<0){ LIBIS_FAIL(); } } // write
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
 libis_zvec_bin_save(n, x, "%s", "data.bin");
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
 libis_zvec_bin_save(n, x, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void libis_zvec_bin_save(int n, dcomplex *x, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  if(libis_binary_save(path,'z',0,n,1,x,n)) LIBIS_FAIL();
}

/**
 @if en
 @brief Allocate and load binary data.
 @param[out] n Dimension read from file.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return Owned storage. Check for NULL and release with libis_zvec_free().
 @details Format a path using a literal format such as "%s". Missing files and unrecognized or unsupported headers return NULL and zero the dimensions. Invalid sizes or data after an accepted header and close errors invoke LIBIS_FAIL.
 @code{.c}
 dcomplex * result = libis_zvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、libis_zvec_free() で解放する。
 @details 「%s」などの固定書式でパスを指定する。ファイルを開けない場合や形式が不明・未対応の場合は NULL を返し、寸法を 0 にする。形式認識後の寸法やデータの異常、またはクローズ失敗では LIBIS_FAIL を呼ぶ。
 @code{.c}
 dcomplex * result = libis_zvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
dcomplex *libis_zvec_bin_load(int *n, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  int cols;
  void *out;
  if(libis_binary_load(path,'z',0,n,&cols,&out)==2) LIBIS_FAIL();
  return out;
}

/** @} */

/////////////////////////////////////////////////////

/** @name 作業中：cmat.cに移動する */
/** @{ */

// y=A*x
/**
 @if en
 @brief Matrix-vector operation `y = A x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y Output vector of length m.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input vector of length n.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_mul_zmat_zvec(m, n, y, A, LDA, x);
 @endcode
 @see zvec.c
 @else
 @brief 行列ベクトル演算 `y = A x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 長さ m の出力ベクトル。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ n の入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_mul_zmat_zvec(m, n, y, A, LDA, x);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_mul_zmat_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
{
  int i,j;
  for(i=0; i<m; i++){
    Z_SET(y[i],0,0);
    for(j=0; j<n; j++){
      Z_ADD_TIMES(y[i],MAT(A,i,j,LDA),x[j]);
    }
  }
}

// y=y+A*x
/**
 @if en
 @brief For `0 <= i < m, 0 <= j < n`, evaluate `Z_ADD_TIMES(y[i],MAT(A,i,j,LDA),x[j])`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] y Accumulator of length m. Apply y += A x.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input vector of length n.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_add_mul_zmat_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < m, 0 <= j < n` の各添字で `Z_ADD_TIMES(y[i],MAT(A,i,j,LDA),x[j])` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 長さ m の累積ベクトル。y += A x として更新する。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 長さ n の入力ベクトル。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_add_mul_zmat_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_add_mul_zmat_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      Z_ADD_TIMES(y[i],MAT(A,i,j,LDA),x[j]);
    }
  }
}

// y=y-A*x
/**
 @if en
 @brief Subtraction. For `0 <= i < m, 0 <= j < n`, evaluate `Z_SUB_TIMES(y[i],MAT(A,i,j,LDA),x[j])`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] y Accumulator of length m. Apply y -= A x.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input vector of length n.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_sub_mul_zmat_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief 減算。`0 <= i < m, 0 <= j < n` の各添字で `Z_SUB_TIMES(y[i],MAT(A,i,j,LDA),x[j])` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 長さ m の累積ベクトル。y -= A x として更新する。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 長さ n の入力ベクトル。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_sub_mul_zmat_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_sub_mul_zmat_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      Z_SUB_TIMES(y[i],MAT(A,i,j,LDA),x[j]);
    }
  }
}

// y=A^T*x
/**
 @if en
 @brief Matrix-vector operation `y = A^T x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y Output vector of length n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input vector of length m.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_mul_zmat_t_zvec(m, n, y, A, LDA, x);
 @endcode
 @see zvec.c
 @else
 @brief 行列ベクトル演算 `y = A^T x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 長さ n の出力ベクトル。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ m の入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_mul_zmat_t_zvec(m, n, y, A, LDA, x);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_mul_zmat_t_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
{
  int i,j;
  for(j=0; j<n; j++){
    Z_SET(y[j],0,0);
    for(i=0; i<m; i++){
      Z_ADD_TIMES(y[j],MAT(A,i,j,LDA),x[i]);
    }
  }
}

// y=y+A^T*x
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `Z_ADD_TIMES(y[j],MAT(A,i,j,LDA),x[i])`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] y Accumulator of length n. Apply y += Aᵀ x.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input vector of length m.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_add_mul_zmat_t_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `Z_ADD_TIMES(y[j],MAT(A,i,j,LDA),x[i])` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 長さ n の累積ベクトル。y += Aᵀ x として更新する。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 長さ m の入力ベクトル。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_add_mul_zmat_t_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_add_mul_zmat_t_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_ADD_TIMES(y[j],MAT(A,i,j,LDA),x[i]);
    }
  }
}

// y=y-A^T*x
/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `Z_SUB_TIMES(y[j],MAT(A,i,j,LDA),x[i])`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] y Accumulator of length n. Apply y -= Aᵀ x.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input vector of length m.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_sub_mul_zmat_t_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `Z_SUB_TIMES(y[j],MAT(A,i,j,LDA),x[i])` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 長さ n の累積ベクトル。y -= Aᵀ x として更新する。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 長さ m の入力ベクトル。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_sub_mul_zmat_t_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_sub_mul_zmat_t_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_SUB_TIMES(y[j],MAT(A,i,j,LDA),x[i]);
    }
  }
}

// y=A'*x
/**
 @if en
 @brief Matrix-vector operation `y = A^H x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y Output vector of length n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input vector of length m.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zvec_mul_zmat_ct_zvec(m, n, y, A, LDA, x);
 @endcode
 @see zvec.c
 @else
 @brief 行列ベクトル演算 `y = A^H x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 長さ n の出力ベクトル。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ m の入力ベクトル。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zvec_mul_zmat_ct_zvec(m, n, y, A, LDA, x);
 @endcode
 @see zvec.c
 @endif
 */
void libis_zvec_mul_zmat_ct_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
{
  int i,j;
  for(j=0; j<n; j++){
    Z_SET(y[j],0,0);
    for(i=0; i<m; i++){
      Z_ADD_DOT(y[j],MAT(A,i,j,LDA),x[i]);
    }
  }
}


// y=y+A'*x
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `Z_ADD_DOT(y[j],MAT(A,i,j,LDA),x[i])`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] y Accumulator of length n. Apply y += Aᴴ x.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input vector of length m.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_add_mul_zmat_ct_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `Z_ADD_DOT(y[j],MAT(A,i,j,LDA),x[i])` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 長さ n の累積ベクトル。y += Aᴴ x として更新する。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 長さ m の入力ベクトル。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_add_mul_zmat_ct_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_add_mul_zmat_ct_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_ADD_DOT(y[j],MAT(A,i,j,LDA),x[i]);
    }
  }
}

// y=y-A'*x
/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `Z_SUB_DOT(y[j],MAT(A,i,j,LDA),x[i])`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] y Accumulator of length n. Apply y -= Aᴴ x.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input vector of length m.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 libis_zvec_sub_mul_zmat_ct_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `Z_SUB_DOT(y[j],MAT(A,i,j,LDA),x[i])` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 長さ n の累積ベクトル。y -= Aᴴ x として更新する。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 長さ m の入力ベクトル。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 libis_zvec_sub_mul_zmat_ct_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void libis_zvec_sub_mul_zmat_ct_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      Z_SUB_DOT(y[j],MAT(A,i,j,LDA),x[i]);
    }
  }
}

/** @} */

////////////////////////////////////////

/////////////////////////////////////////////////////

/** @name dcomplex型のベクトルの要素の問合せに関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_zis_nan(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zis_nan().
 @code{.c}
 libis_isnan_zvec(n, y, x);
 @endcode
 @see libis_zis_nan()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_zis_nan(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zis_nan() に従う。
 @code{.c}
 libis_isnan_zvec(n, y, x);
 @endcode
 @see libis_zis_nan()
 @endif
 */
void libis_isnan_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zis_nan(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_zis_inf(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zis_inf().
 @code{.c}
 libis_isinf_zvec(n, y, x);
 @endcode
 @see libis_zis_inf()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_zis_inf(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zis_inf() に従う。
 @code{.c}
 libis_isinf_zvec(n, y, x);
 @endcode
 @see libis_zis_inf()
 @endif
 */
void libis_isinf_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zis_inf(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_zis_finite(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zis_finite().
 @code{.c}
 libis_isfinite_zvec(n, y, x);
 @endcode
 @see libis_zis_finite()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_zis_finite(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zis_finite() に従う。
 @code{.c}
 libis_isfinite_zvec(n, y, x);
 @endcode
 @see libis_zis_finite()
 @endif
 */
void libis_isfinite_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zis_finite(x[i]); }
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
 libis_isnumber_zvec(n, y, x);
 @endcode
 @see libis_isfinite_zvec()
 @else
 @brief 要素ごとの数値判定を格納。
 @param[in] n 寸法 n。
 @param[out] y 有限値のマスク（有限なら 1、それ以外は 0）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_isnumber_zvec(n, y, x);
 @endcode
 @see libis_isfinite_zvec()
 @endif
 */
void libis_isnumber_zvec(int n, int *y, dcomplex *x)
{
  libis_isfinite_zvec(n, y, x);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_zis_zero(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zis_zero().
 @code{.c}
 libis_iszero_zvec(n, y, x);
 @endcode
 @see libis_zis_zero()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_zis_zero(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zis_zero() に従う。
 @code{.c}
 libis_iszero_zvec(n, y, x);
 @endcode
 @see libis_zis_zero()
 @endif
 */
void libis_iszero_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zis_zero(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_zis_real(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zis_real().
 @code{.c}
 libis_isreal_zvec(n, y, x);
 @endcode
 @see libis_zis_real()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_zis_real(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zis_real() に従う。
 @code{.c}
 libis_isreal_zvec(n, y, x);
 @endcode
 @see libis_zis_real()
 @endif
 */
void libis_isreal_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zis_real(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_zis_pure_imaginary(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zis_pure_imaginary().
 @code{.c}
 libis_ispureimaginary_zvec(n, y, x);
 @endcode
 @see libis_zis_pure_imaginary()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_zis_pure_imaginary(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zis_pure_imaginary() に従う。
 @code{.c}
 libis_ispureimaginary_zvec(n, y, x);
 @endcode
 @see libis_zis_pure_imaginary()
 @endif
 */
void libis_ispureimaginary_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zis_pure_imaginary(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_zis_imaginary(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Integer flags, nonzero for true and zero for false.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_zis_imaginary().
 @code{.c}
 libis_isimaginary_zvec(n, y, x);
 @endcode
 @see libis_zis_imaginary()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_zis_imaginary(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 要素ごとの判定結果。真なら非零、偽なら 0。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_zis_imaginary() に従う。
 @code{.c}
 libis_isimaginary_zvec(n, y, x);
 @endcode
 @see libis_zis_imaginary()
 @endif
 */
void libis_isimaginary_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_zis_imaginary(x[i]); }
  return;
}

/** @} */


/////////////////////////////////////////////////////

/** @name 比較関数 z=cmp(x,y) */
/** @{ */

/////////////////////////////////////////////////////

/*
 * compare
 */

/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_eq_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_zz() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_eq_zz()
 @endif
 */
void libis_eq_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_zz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_eq_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_zd() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_eq_zd()
 @endif
 */
void libis_eq_zvec_dvec(int n, int *z, dcomplex *x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_zd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_eq_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_dz() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_eq_dz()
 @endif
 */
void libis_eq_dvec_zvec(int n, int *z, double   *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_dz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_ne_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_zz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_ne_zz()
 @endif
 */
void libis_ne_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_zz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_ne_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_zd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_ne_zd()
 @endif
 */
void libis_ne_zvec_dvec(int n, int *z, dcomplex *x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_zd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_ne_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_dz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_ne_dz()
 @endif
 */
void libis_ne_dvec_zvec(int n, int *z, double   *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_dz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_gt_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_zz() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_gt_zz()
 @endif
 */
void libis_gt_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_zz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_gt_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_zd() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_gt_zd()
 @endif
 */
void libis_gt_zvec_dvec(int n, int *z, dcomplex *x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_zd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_gt_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_dz() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_gt_dz()
 @endif
 */
void libis_gt_dvec_zvec(int n, int *z, double   *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_dz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_ge_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_zz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_ge_zz()
 @endif
 */
void libis_ge_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_zz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_ge_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_zd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_ge_zd()
 @endif
 */
void libis_ge_zvec_dvec(int n, int *z, dcomplex *x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_zd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_ge_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_dz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_ge_dz()
 @endif
 */
void libis_ge_dvec_zvec(int n, int *z, double   *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_dz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_lt_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_zz() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_lt_zz()
 @endif
 */
void libis_lt_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_zz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_lt_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_zd() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_lt_zd()
 @endif
 */
void libis_lt_zvec_dvec(int n, int *z, dcomplex *x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_zd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_lt_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_dz() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_lt_dz()
 @endif
 */
void libis_lt_dvec_zvec(int n, int *z, double   *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_dz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_le_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_zz() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_zvec_zvec(n, z, x, y);
 @endcode
 @see libis_le_zz()
 @endif
 */
void libis_le_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_zz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_le_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_zd() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_zvec_dvec(n, z, x, y);
 @endcode
 @see libis_le_zd()
 @endif
 */
void libis_le_zvec_dvec(int n, int *z, dcomplex *x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_zd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_le_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_dz() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_dvec_zvec(n, z, x, y);
 @endcode
 @see libis_le_dz()
 @endif
 */
void libis_le_dvec_zvec(int n, int *z, double   *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_dz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_eq_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_zz() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_eq_zz()
 @endif
 */
void libis_eq_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_zz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_eq_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_zd() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_eq_zd()
 @endif
 */
void libis_eq_zvec_dscalar(int n, int *z, dcomplex *x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_zd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_eq_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_eq_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_dz() に従う。判定値の丸めなし。
 @code{.c}
 libis_eq_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_eq_dz()
 @endif
 */
void libis_eq_dvec_zscalar(int n, int *z, double   *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_dz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ne_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_zz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ne_zz()
 @endif
 */
void libis_ne_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_zz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ne_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_zd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ne_zd()
 @endif
 */
void libis_ne_zvec_dscalar(int n, int *z, dcomplex *x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_zd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ne_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ne_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_dz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ne_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ne_dz()
 @endif
 */
void libis_ne_dvec_zscalar(int n, int *z, double   *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_dz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_gt_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_zz() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_gt_zz()
 @endif
 */
void libis_gt_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_zz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_gt_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_zd() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_gt_zd()
 @endif
 */
void libis_gt_zvec_dscalar(int n, int *z, dcomplex *x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_zd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_gt_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_gt_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_dz() に従う。判定値の丸めなし。
 @code{.c}
 libis_gt_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_gt_dz()
 @endif
 */
void libis_gt_dvec_zscalar(int n, int *z, double   *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_dz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ge_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_zz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ge_zz()
 @endif
 */
void libis_ge_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_zz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ge_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_zd() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_ge_zd()
 @endif
 */
void libis_ge_zvec_dscalar(int n, int *z, dcomplex *x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_zd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_ge_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ge_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_dz() に従う。判定値の丸めなし。
 @code{.c}
 libis_ge_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_ge_dz()
 @endif
 */
void libis_ge_dvec_zscalar(int n, int *z, double   *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_dz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_lt_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_zz() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_lt_zz()
 @endif
 */
void libis_lt_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_zz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_lt_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_zd() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_lt_zd()
 @endif
 */
void libis_lt_zvec_dscalar(int n, int *z, dcomplex *x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_zd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_lt_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_lt_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_dz() に従う。判定値の丸めなし。
 @code{.c}
 libis_lt_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_lt_dz()
 @endif
 */
void libis_lt_dvec_zscalar(int n, int *z, double   *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_dz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_le_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_zz() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_zvec_zscalar(n, z, x, y);
 @endcode
 @see libis_le_zz()
 @endif
 */
void libis_le_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_zz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_le_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_zd() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_zvec_dscalar(n, z, x, y);
 @endcode
 @see libis_le_zd()
 @endif
 */
void libis_le_zvec_dscalar(int n, int *z, dcomplex *x, double   y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_zd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 libis_le_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_le_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_dz() に従う。判定値の丸めなし。
 @code{.c}
 libis_le_dvec_zscalar(n, z, x, y);
 @endcode
 @see libis_le_dz()
 @endif
 */
void libis_le_dvec_zscalar(int n, int *z, double   *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=libis_le_dz(x[i],y); }}

/** @} */


/////////////////////////////////////////////////////

/** @name */
/** @{ */

/**
@brief
 */


/** @} */

/////////////////////////////////////////////////////


//EOF
