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
 @param[in] n Dimension n.
 @return Owned storage. Check for NULL and release with zvec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Return expressions include `(dcomplex*)libis_checked_storage(1,n,sizeof(dcomplex))`.
 @code{.c}
 dcomplex* result = zvec_allocate(n);
 @endcode
 @see zvec.c
 @else
 @brief 要素領域を確保。
 @param[in] n 寸法 n。
 @return 呼出側所有。NULL を確認し、zvec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 戻り式の例は `(dcomplex*)libis_checked_storage(1,n,sizeof(dcomplex))`。
 @code{.c}
 dcomplex* result = zvec_allocate(n);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex* zvec_allocate(int n)
{
  return (dcomplex*)libis_checked_storage(1,n,sizeof(dcomplex));
}

/**
 @if en
 @brief Release the allocation.
 @param[in] x Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation and its original dimensions where required. No rounding. Return expressions include `NULL`, `x=NULL`.
 @code{.c}
 dcomplex* result = zvec_free(x);
 @endcode
 @see zvec.c
 @else
 @brief 確保した領域を解放。
 @param[in] x 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保時のポインタと、必要に応じて確保時の寸法を渡す。丸めなし。 戻り式の例は `NULL`, `x=NULL`。
 @code{.c}
 dcomplex* result = zvec_free(x);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex* zvec_free(dcomplex *x)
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
 zvec_set_zvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_set_zvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void zvec_set_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=x[i]; }
}

/**
 @if en
 @brief Convert and assign entries.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x_r Input x_r.
 @param[in] x_i Input x_i.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_set_dvec_dvec(n, y, x_r, x_i);
 @endcode
 @see zvec.c
 @else
 @brief 各要素を変換して格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x_r 入力 x_r。
 @param[in] x_i 入力 x_i。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_set_dvec_dvec(n, y, x_r, x_i);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_set_dvec_dvec(int n, dcomplex *y, double *x_r, double *x_i)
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
 zvec_set_nan(n, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(x[i],NAN,NAN)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_set_nan(n, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_set_nan(int n, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(x[i],NAN,NAN); }
}

/**
 @if en
 @brief Set signed infinities.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] rsgn Input rsgn.
 @param[in] isgn Input isgn.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_set_inf(n, x, rsgn, isgn);
 @endcode
 @see zvec.c
 @else
 @brief 符号付き無限大を設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] rsgn 入力 rsgn。
 @param[in] isgn 入力 isgn。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_set_inf(n, x, rsgn, isgn);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_set_inf(int n, dcomplex *x, int rsgn, int isgn)
{
  double zero=0;
  int i;
  for(i=0; i<n; i++){ Z_SET(x[i],rsgn/zero,isgn/zero); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(x[i],0,0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_set_zeros(n, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(x[i],0,0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_set_zeros(n, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_set_zeros(int n, dcomplex *x)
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
 zvec_set_ones(n, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(x[i],1,0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_set_ones(n, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_set_ones(int n, dcomplex *x)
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
 zvec_set_all_z(n, x, a);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `x[i]=a` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_set_all_z(n, x, a);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void zvec_set_all_z(int n, dcomplex *x, dcomplex a)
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
 zvec_set_all_d(n, x, a);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(x[i],a,0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_set_all_d(n, x, a);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_set_all_d(int n, dcomplex *x, double a)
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
 zvec_set_all_dd(n, x, real, imag);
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
 zvec_set_all_dd(n, x, real, imag);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_set_all_dd(int n, dcomplex *x, double real, double imag)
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
 zvec_set_unit(n, x, k);
 @endcode
 @see zvec_set_zeros()
 @else
 @brief 第 k 基本ベクトルを設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] k 1 を置く位置。0 ≤ k < n。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_set_unit(n, x, k);
 @endcode
 @see zvec_set_zeros()
 @endif
 */
void zvec_set_unit(int n, dcomplex *x, int k)
{
  zvec_set_zeros(n,x);
  Z_SET(x[k],1,0);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(x[i],i,0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_set_grid(n, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(x[i],i,0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_set_grid(n, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_set_grid(int n, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(x[i],i,0); }
}

/**
 @if en
 @brief Generate pseudorandom entries with scale a and offset b.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] a Input a.
 @param[in] b Input b.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_set_rand(n, x, a, b);
 @endcode
 @see genrand_int32()
 @else
 @brief 倍率 a、オフセット b で疑似乱数を設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] a 入力 a。
 @param[in] b 入力 b。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_set_rand(n, x, a, b);
 @endcode
 @see genrand_int32()
 @endif
 */
void zvec_set_rand(int n, dcomplex *x, double a, double b){
  double xr,xi;
  int i;
  for(i=0; i<n; i++){
    xr=genrand_int32();
    xi=genrand_int32();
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_set_svec(n, y, x);
 @endcode
 @see callocate(), cset_s(), cget_z(), cmfree()
 @else
 @brief 入力文字列を数値に変換。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_set_svec(n, y, x);
 @endcode
 @see callocate(), cset_s(), cget_z(), cmfree()
 @endif
 */
void zvec_set_svec(int n, dcomplex *y, char **x)
{
  int i;
  cmulti *a=NULL;
  a=callocate();
  for(i=0; i<n; i++){
    cset_s(a,x[i]);
    y[i]=cget_z(a);
  }
  a=cmfree(a);
}

/**
 @if en
 @brief Format entries as strings.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 zvec_get_svec(n, y, x, format, digits);
 @endcode
 @see char_renew_sprintf()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 zvec_get_svec(n, y, x, format, digits);
 @endcode
 @see char_renew_sprintf()
 @endif
 */
void zvec_get_svec(int n, char **y, dcomplex *x, char format, int digits)
{
  char f[1024];
  int i;
  LIBIS_FORMAT(f,"%%-.%d%c%%+.%d%ci",digits,format,digits,format);
  for(i=0; i<n; i++){ y[i]=char_renew_sprintf(y[i],NULL,f,Z_R(x[i]),Z_I(x[i])); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(y[i],x[i],0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_set_ivec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(y[i],x[i],0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_set_ivec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_set_ivec(int n, dcomplex *y, int *x)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(y[i],x[i],0); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=Z_R(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_get_ivec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `y[i]=Z_R(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_get_ivec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_get_ivec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=Z_R(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=Z_R(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 ivec_set_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `y[i]=Z_R(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 ivec_set_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void ivec_set_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=Z_R(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `Z_SET(y[i],x[i],0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_set_dvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `Z_SET(y[i],x[i],0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_set_dvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_set_dvec(int n, dcomplex *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ Z_SET(y[i],x[i],0); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=Z_R(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_get_dvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `y[i]=Z_R(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_get_dvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_get_dvec(int n, double *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=Z_R(x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=Z_R(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 dvec_set_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < n` の各添字で `y[i]=Z_R(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_set_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void dvec_set_zvec(int n, double *y, dcomplex *x)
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
 zvec_swap(n, x, y);
 @endcode
 @see zvec.c
 @else
 @brief 対応する各要素を交換。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in,out] y 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_swap(n, x, y);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_swap(int n, dcomplex *x, dcomplex *y)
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
 zvec_reverse(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 要素順を反転。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_reverse(n, x);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_reverse(int n, dcomplex *x)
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
 zvec_swap_at(x, i, j);
 @endcode
 @see zvec.c
 @else
 @brief 指定した二つの要素を交換。
 @param[in,out] x 初期値と更新後の値。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_swap_at(x, i, j);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_swap_at(dcomplex *x, int i, int j)
{
  dcomplex a;
  a=x[i];
  x[i]=x[j];
  x[j]=a;
}

/**
 @if en
 @brief Permute entries using I.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_swap_index(n, x, I);
 @endcode
 @see zvec_allocate(), zvec_copy_zvec_index(), zvec_copy_zvec(), zvec_free()
 @else
 @brief I に従って要素を並べ替え。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_swap_index(n, x, I);
 @endcode
 @see zvec_allocate(), zvec_copy_zvec_index(), zvec_copy_zvec(), zvec_free()
 @endif
 */
void zvec_swap_index(int n, dcomplex *x, int *I)
{
  dcomplex *y=NULL;
  y=zvec_allocate(n);
  zvec_copy_zvec_index(n,y,x,I);
  zvec_copy_zvec(n,x,y);
  y=zvec_free(y);
}

/**
 @if en
 @brief Sort entries in place.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_sort(n, x, I);
 @endcode
 @see ivec_set_grid(), zvec_quick_sort()
 @else
 @brief 要素をその場で整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_sort(n, x, I);
 @endcode
 @see ivec_set_grid(), zvec_quick_sort()
 @endif
 */
void zvec_sort(int n, dcomplex *x, int *I)
{
  if(I!=NULL){ ivec_set_grid(n,I); }
  zvec_quick_sort(n,x,I,0,n-1);
}

/**
 @if en
 @brief Partition and sort the range left through right.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @param[in] left Left limit.
 @param[in] right Right limit.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_quick_sort(n, x, I, left, right);
 @endcode
 @see zvec_swap_at(), ivec_swap_at(), lt_zz()
 @else
 @brief left から right の範囲を分割して整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @param[in] left 左端。
 @param[in] right 右端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_quick_sort(n, x, I, left, right);
 @endcode
 @see zvec_swap_at(), ivec_swap_at(), lt_zz()
 @endif
 */
void zvec_quick_sort(int n, dcomplex *x, int *I, int left, int right)
{
  int i,last;
  if(left>=right) return;
  zvec_swap_at(x,left,(left+right)/2);
  if(I!=NULL) ivec_swap_at(I,left,(left+right)/2);
  last=left;
  for(i=left+1; i<=right; i++){
    if(lt_zz(x[i],x[left])){
      ++last;
      zvec_swap_at(x,last,i);
      if(I!=NULL) ivec_swap_at(I,last,i);
    }
  }
  zvec_swap_at(x,left,last);
  if(I!=NULL) ivec_swap_at(I,left,last);
  zvec_quick_sort(n,x,I,left,last-1);
  zvec_quick_sort(n,x,I,last+1,right);
}

/**
 @if en
 @brief Return the sorting permutation in I.
 @param[out] I Result storage for I.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_sort_index(I, n, X);
 @endcode
 @see zvec_allocate(), zvec_copy_zvec(), zvec_sort(), zvec_free()
 @else
 @brief 整列順の添字を I に格納。
 @param[out] I 結果 I の格納先。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_sort_index(I, n, X);
 @endcode
 @see zvec_allocate(), zvec_copy_zvec(), zvec_sort(), zvec_free()
 @endif
 */
void zvec_sort_index(int *I, int n, dcomplex *X)
{
  dcomplex *Y=NULL;
  Y=zvec_allocate(n);
  zvec_copy_zvec(n,Y,X);
  zvec_sort(n,Y,I);
  Y=zvec_free(Y);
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
 @return Test finiteness of all entries (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `0`, `1`.
 @code{.c}
 int result = zvec_is_finite(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 全要素が有限かを判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 全要素が有限かを判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = zvec_is_finite(n, x);
 @endcode
 @see zvec.c
 @endif
 */
int zvec_is_finite(int n, dcomplex *x)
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
 @return Detect a nonfinite entry (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `1`, `0`.
 @code{.c}
 int result = zvec_has_infinite(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 非有限値を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 非有限値を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = zvec_has_infinite(n, x);
 @endcode
 @see zvec.c
 @endif
 */
int zvec_has_infinite(int n, dcomplex *x)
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
 @return Detect NaN (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `1`, `0`.
 @code{.c}
 int result = zvec_has_nan(n, x);
 @endcode
 @see zvec.c
 @else
 @brief NaN を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return NaN を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = zvec_has_nan(n, x);
 @endcode
 @see zvec.c
 @endif
 */
int zvec_has_nan(int n, dcomplex *x)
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
 @return Detect infinity (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `1`, `0`.
 @code{.c}
 int result = zvec_has_inf(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 無限大を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 無限大を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = zvec_has_inf(n, x);
 @endcode
 @see zvec.c
 @endif
 */
int zvec_has_inf(int n, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ if(isinf(Z_R(x[i])) || isinf(Z_I(x[i]))){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Detect a negative entry.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Detect a negative entry (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `1`, `0`.
 @code{.c}
 int result = zvec_has_negative(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 負の要素を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 負の要素を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = zvec_has_negative(n, x);
 @endcode
 @see zvec.c
 @endif
 */
int zvec_has_negative(int n, dcomplex *x)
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
 @return Find a NaN in x paired with a finite y (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `1`, `0`.
 @code{.c}
 int result = zvec_has_nan_finite(n, x, y);
 @endcode
 @see zis_nan(), zis_finite()
 @else
 @brief x が NaN で y が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return x が NaN で y が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = zvec_has_nan_finite(n, x, y);
 @endcode
 @see zis_nan(), zis_finite()
 @endif
 */
int zvec_has_nan_finite(int n, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ if(zis_nan(x[i]) && zis_finite(y[i])){ return 1; } }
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `1`, `0`.
 @code{.c}
 int result = zvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see zis_nan(), zis_finite()
 @else
 @brief x が NaN で y と z が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @param[in] z 入力 z。
 @return x が NaN で y と z が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = zvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see zis_nan(), zis_finite()
 @endif
 */
int zvec_has_nan_finite_finite(int n, dcomplex *x, dcomplex *y, dcomplex *z)
{
  int i;
  for(i=0; i<n; i++){ if(zis_nan(x[i]) && zis_finite(y[i]) && zis_finite(z[i])){ return 1; } }
  return 0;
}

/** @} */

/////////////////////////////////////////////////////////////


/////////////////////////////////////////////////////

/** @name dcomplex型ベクトルの関数 y=f(x) */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=zget_exp(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zget_exp().
 @code{.c}
 zvec_get_exp(n, y, x);
 @endcode
 @see zget_exp()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=zget_exp(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zget_exp() に従う。
 @code{.c}
 zvec_get_exp(n, y, x);
 @endcode
 @see zget_exp()
 @endif
 */
void zvec_get_exp(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zget_exp(x[i]); }
}

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `y[i]=x[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_copy_zvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief コピー。`0 <= i < n` の各添字で `y[i]=x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_copy_zvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void zvec_copy_zvec(int n, dcomplex *y, dcomplex *x)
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
 zvec_copy_zvec_index(n, Y, X, I);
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
 zvec_copy_zvec_index(n, Y, X, I);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_copy_zvec_index(int n, dcomplex *Y, dcomplex *X, int *I)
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
 zvec_intfloor_zvec(n, y, x);
 @endcode
 @see zvec.c
 @else
 @brief 負の無限大方向への整数化。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_intfloor_zvec(n, y, x);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_intfloor_zvec(int n, dcomplex *y, dcomplex *x){ int i; for(i=0; i<n; i++){ Z_R(y[i])=floor(Z_R(x[i])); Z_I(y[i])=floor(Z_I(x[i])); }}
/**
 @if en
 @brief Round toward positive infinity.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_intceil_zvec(n, y, x);
 @endcode
 @see zvec.c
 @else
 @brief 正の無限大方向への整数化。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_intceil_zvec(n, y, x);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_intceil_zvec (int n, dcomplex *y, dcomplex *x){ int i; for(i=0; i<n; i++){ Z_R(y[i])=ceil (Z_R(x[i])); Z_I(y[i])=ceil (Z_I(x[i])); }}
/**
 @if en
 @brief Round to an integer.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_intround_zvec(n, y, x);
 @endcode
 @see zvec.c
 @else
 @brief 整数への丸め。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_intround_zvec(n, y, x);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_intround_zvec(int n, dcomplex *y, dcomplex *x){ int i; for(i=0; i<n; i++){ Z_R(y[i])=round(Z_R(x[i])); Z_I(y[i])=round(Z_I(x[i])); }}
/**
 @if en
 @brief Truncate toward zero.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_inttrunc_zvec(n, y, x);
 @endcode
 @see zvec.c
 @else
 @brief ゼロ方向への整数化。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_inttrunc_zvec(n, y, x);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_inttrunc_zvec(int n, dcomplex *y, dcomplex *x){ int i; for(i=0; i<n; i++){ Z_R(y[i])=trunc(Z_R(x[i])); Z_I(y[i])=trunc(Z_I(x[i])); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=ztrunc10_z(x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ztrunc10_z().
 @code{.c}
 zvec_trunc10_zvec(n, y, x, digits);
 @endcode
 @see ztrunc10_z()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=ztrunc10_z(x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ztrunc10_z() に従う。
 @code{.c}
 zvec_trunc10_zvec(n, y, x, digits);
 @endcode
 @see ztrunc10_z()
 @endif
 */
void zvec_trunc10_zvec(int n, dcomplex *y, dcomplex *x, int digits){ int i; for(i=0; i<n; i++){ y[i]=ztrunc10_z(x[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=ztrunc2_z(x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ztrunc2_z().
 @code{.c}
 zvec_trunc2_zvec(n, y, x, digits);
 @endcode
 @see ztrunc2_z()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=ztrunc2_z(x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ztrunc2_z() に従う。
 @code{.c}
 zvec_trunc2_zvec(n, y, x, digits);
 @endcode
 @see ztrunc2_z()
 @endif
 */
void zvec_trunc2_zvec( int n, dcomplex *y, dcomplex *x, int digits){ int i; for(i=0; i<n; i++){ y[i]=ztrunc2_z(x[i],digits); }}

/**
 @if en
 @brief Negate.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_neg_zvec(n, y, x);
 @endcode
 @see zvec.c
 @else
 @brief 符号反転。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_neg_zvec(n, y, x);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_neg_zvec(int n, dcomplex *y, dcomplex *x)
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
 dvec_real_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief 実部。`0 <= i < n` の各添字で `y[i]=Z_R(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_real_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void dvec_real_zvec(int n, double *y, dcomplex *x)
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
 dvec_imag_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief 虚部。`0 <= i < n` の各添字で `y[i]=Z_I(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_imag_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void dvec_imag_zvec(int n, double *y, dcomplex *x)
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
 zvec_conj_zvec(n, y, x);
 @endcode
 @see zvec.c
 @else
 @brief 複素共役。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_conj_zvec(n, y, x);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_conj_zvec(int n, dcomplex *y, dcomplex *x)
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
 dvec_abs_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @else
 @brief 絶対値。`0 <= i < n` の各添字で `y[i]=Z_ABS(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_abs_zvec(n, y, x);
 @endcode
 @see is_macros.h
 @endif
 */
void dvec_abs_zvec(int n, double *y, dcomplex *x){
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
 zvec_normalize_zvec(n, y, x);
 @endcode
 @see dnorm2_zvec(), zvec_mul_zvec_dscalar()
 @else
 @brief ノルムの逆数を掛けて正規化。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 zvec_normalize_zvec(n, y, x);
 @endcode
 @see dnorm2_zvec(), zvec_mul_zvec_dscalar()
 @endif
 */
void zvec_normalize_zvec(int n, dcomplex *y, dcomplex *x)
{
  double norm=0;
  norm=dnorm2_zvec(n,x);
  zvec_mul_zvec_dscalar(n,y,x,(1.0/norm));
}

/**
 @if en
 @brief Normalize direction and sign.
 @param[in] n Positive element count.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 zvec_normalize_sgn_zvec(n, y, x);
 @endcode
 @see dnorm2_zvec(), dmax_abs_zvec_index(), znormalize_z(), zvec_mul_zvec_zscalar()
 @else
 @brief 方向と符号を正規化。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 zvec_normalize_sgn_zvec(n, y, x);
 @endcode
 @see dnorm2_zvec(), dmax_abs_zvec_index(), znormalize_z(), zvec_mul_zvec_zscalar()
 @endif
 */
void zvec_normalize_sgn_zvec(int n, dcomplex *y, dcomplex *x)
{
  int k;
  double norm=0;
  dcomplex a;
  norm=dnorm2_zvec(n,x);
  dmax_abs_zvec_index(n,x,&k);
  a=znormalize_z(x[k]);
  Z_R(a)=Z_CONJ_R(a);
  Z_I(a)=Z_CONJ_I(a);
  Z_R(a)/=norm;
  Z_I(a)/=norm;
  zvec_mul_zvec_zscalar(n,y,x,a);
}

/**
 @if en
 @brief One-norm.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return One-norm (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dnorm1_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 1 ノルム。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 1 ノルム（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dnorm1_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
double dnorm1_zvec(int n, dcomplex *x)
{
  int i;
  double value=0;
  for(i=0; i<n; i++){
    value+=Z_ABS(x[i]);
  }
  return value;
}

/**
 @if en
 @brief Euclidean norm.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Euclidean norm (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dnorm2_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief ユークリッドノルム。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return ユークリッドノルム（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dnorm2_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
double dnorm2_zvec(int n, dcomplex *x)
{
  int i;
  double value=0;
  for(i=0; i<n; i++){
    value+=Z_ABS2(x[i]);
  }
  value=sqrt(value);
  return value;
}

/**
 @if en
 @brief Maximum norm.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Maximum norm (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dnorm_max_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 最大ノルム。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 最大ノルム（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dnorm_max_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
double dnorm_max_zvec(int n, dcomplex *x)
{
  int i;
  double value=0,foo;
  for(i=0; i<n; i++){
    foo=Z_ABS2(x[i]);
    if(foo>value) value=foo;
  }
  value=sqrt(value);
  return value;
}


/**
 @if en
 @brief Sum of squared magnitudes.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Sum of squared magnitudes (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dsum_pow2_abs_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 絶対値の二乗和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 絶対値の二乗和（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dsum_pow2_abs_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
double dsum_pow2_abs_zvec(int n, dcomplex *x)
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
 @return Maximum magnitude (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dmax_abs_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 絶対値の最大値。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 絶対値の最大値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dmax_abs_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
double dmax_abs_zvec(int n, dcomplex *x)
{
  int i;
  double value=0,foo;
  for(i=0; i<n; i++){
    foo=Z_ABS2(x[i]);
    if(foo>value){
      value=foo;
    }
  }
  value=sqrt(value);
  return value;
}

/**
 @if en
 @brief Minimum magnitude.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Minimum magnitude (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dmin_abs_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 絶対値の最小値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 絶対値の最小値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dmin_abs_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
double dmin_abs_zvec(int n, dcomplex *x)
{
  int i;
  double value,foo;
  value=Z_ABS2(x[0]);
  for(i=1; i<n; i++){
    foo=Z_ABS2(x[i]);
    if(foo<value){
      value=foo;
    }
  }
  value=sqrt(value);
  return value;
}

/**
 @if en
 @brief Maximum magnitude.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[out] I Index of the extremum.
 @return Maximum magnitude (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dmax_abs_zvec_index(n, x, I);
 @endcode
 @see zvec.c
 @else
 @brief 絶対値の最大値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 極値の添字。
 @return 絶対値の最大値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dmax_abs_zvec_index(n, x, I);
 @endcode
 @see zvec.c
 @endif
 */
double dmax_abs_zvec_index(int n, dcomplex *x, int *I)
{
  int i;
  double value=0,foo;
  value=Z_ABS2(x[0]);
  if(I!=NULL) (*I)=0;
  for(i=1; i<n; i++){
    foo=Z_ABS2(x[i]);
    if(foo>value){
      value=foo;
      if(I!=NULL) (*I)=i;
    }
  }
  value=sqrt(value);
  return value;
}

/**
 @if en
 @brief Minimum magnitude.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[out] I Index of the extremum.
 @return Minimum magnitude (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dmin_abs_zvec_index(n, x, I);
 @endcode
 @see zvec.c
 @else
 @brief 絶対値の最小値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 極値の添字。
 @return 絶対値の最小値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dmin_abs_zvec_index(n, x, I);
 @endcode
 @see zvec.c
 @endif
 */
double dmin_abs_zvec_index(int n, dcomplex *x, int *I)
{
  int i;
  double value,foo;
  value=Z_ABS2(x[0]);
  if(I!=NULL) (*I)=0;
  for(i=1; i<n; i++){
    foo=Z_ABS2(x[i]);
    if(foo<value){
      value=foo;
      if(I!=NULL) (*I)=i;
    }
  }
  value=sqrt(value);
  return value;
}

/**
 @if en
 @brief Maximum entry.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Maximum entry (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 dcomplex result = zmax_zvec(n, x);
 @endcode
 @see gt_zz()
 @else
 @brief 最大要素。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 最大要素（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 dcomplex result = zmax_zvec(n, x);
 @endcode
 @see gt_zz()
 @endif
 */
dcomplex zmax_zvec(int n, dcomplex *x)
{
  int i;
  dcomplex value;
  value=x[0];
  for(i=1; i<n; i++){
    if(gt_zz(x[i],value)){ value=x[i]; }
  }
  return value;
}

/**
 @if en
 @brief Minimum entry.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Minimum entry (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 dcomplex result = zmin_zvec(n, x);
 @endcode
 @see lt_zz()
 @else
 @brief 最小要素。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 最小要素（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 dcomplex result = zmin_zvec(n, x);
 @endcode
 @see lt_zz()
 @endif
 */
dcomplex zmin_zvec(int n, dcomplex *x)
{
  int i;
  dcomplex value=x[0];
  for(i=1; i<n; i++){
    if(lt_zz(x[i],value)){ value=x[i]; }
  }
  return value;
}

/**
 @if en
 @brief Sum the entries.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Sum the entries (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 dcomplex result = zsum_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 要素の総和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 要素の総和（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 dcomplex result = zsum_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex zsum_zvec(int n, dcomplex *x)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 dcomplex result = libis_zvec_average(n, x);
 @endcode
 @see zsum_zvec()
 @else
 @brief 算術平均（総和を n で除算）。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 算術平均（総和を n で除算）（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 dcomplex result = libis_zvec_average(n, x);
 @endcode
 @see zsum_zvec()
 @endif
 */
dcomplex libis_zvec_average(int n, dcomplex *x)
{
  dcomplex value;
  value=zsum_zvec(n,x);
  Z_R(value)/=n;
  Z_I(value)/=n;
  return value;
}

/**
 @if en
 @brief Arithmetic mean, compatibility spelling.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Arithmetic mean, compatibility spelling (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `libis_zvec_average(n,x)`.
 @code{.c}
 dcomplex result = zvec_avarage(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 算術平均（互換名）。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 算術平均（互換名）（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `libis_zvec_average(n,x)`。
 @code{.c}
 dcomplex result = zvec_avarage(n, x);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex zvec_avarage(int n, dcomplex *x)
{
  return libis_zvec_average(n,x);
}

/**
 @if en
 @brief Arithmetic mean, sum divided by n.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @return Arithmetic mean, sum divided by n (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `libis_zvec_average(n,x)`.
 @code{.c}
 dcomplex result = zaverage_zvec(n, x);
 @endcode
 @see zvec.c
 @else
 @brief 算術平均（総和を n で除算）。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 算術平均（総和を n で除算）（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `libis_zvec_average(n,x)`。
 @code{.c}
 dcomplex result = zaverage_zvec(n, x);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex zaverage_zvec(int n, dcomplex *x)
{
  return libis_zvec_average(n,x);
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `y[i]=zsqrt_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zsqrt_z().
 @code{.c}
 zvec_sqrt_zvec(n, y, x);
 @endcode
 @see zsqrt_z()
 @else
 @brief 平方根。`0 <= i < n` の各添字で `y[i]=zsqrt_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zsqrt_z() に従う。
 @code{.c}
 zvec_sqrt_zvec(n, y, x);
 @endcode
 @see zsqrt_z()
 @endif
 */
void zvec_sqrt_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zsqrt_z(x[i]); }
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `y[i]=zsqrt_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zsqrt_d().
 @code{.c}
 zvec_sqrt_dvec(n, y, x);
 @endcode
 @see zsqrt_d()
 @else
 @brief 平方根。`0 <= i < n` の各添字で `y[i]=zsqrt_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zsqrt_d() に従う。
 @code{.c}
 zvec_sqrt_dvec(n, y, x);
 @endcode
 @see zsqrt_d()
 @endif
 */
void zvec_sqrt_dvec(int n, dcomplex *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zsqrt_d(x[i]); }
}

/**
 @if en
 @brief Exponential. For `0 <= i < n`, evaluate `y[i]=zexp_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zexp_z().
 @code{.c}
 zvec_exp_zvec(n, y, x);
 @endcode
 @see zexp_z()
 @else
 @brief 指数関数。`0 <= i < n` の各添字で `y[i]=zexp_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zexp_z() に従う。
 @code{.c}
 zvec_exp_zvec(n, y, x);
 @endcode
 @see zexp_z()
 @endif
 */
void zvec_exp_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zexp_z(x[i]); }
}

/**
 @if en
 @brief Exponential. For `0 <= i < n`, evaluate `y[i]=zexp_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zexp_d().
 @code{.c}
 zvec_exp_dvec(n, y, x);
 @endcode
 @see zexp_d()
 @else
 @brief 指数関数。`0 <= i < n` の各添字で `y[i]=zexp_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zexp_d() に従う。
 @code{.c}
 zvec_exp_dvec(n, y, x);
 @endcode
 @see zexp_d()
 @endif
 */
void zvec_exp_dvec(int n, dcomplex *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zexp_d(x[i]); }
}

/**
 @if en
 @brief Natural logarithm. For `0 <= i < n`, evaluate `y[i]=zlog_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zlog_z().
 @code{.c}
 zvec_log_zvec(n, y, x);
 @endcode
 @see zlog_z()
 @else
 @brief 自然対数。`0 <= i < n` の各添字で `y[i]=zlog_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zlog_z() に従う。
 @code{.c}
 zvec_log_zvec(n, y, x);
 @endcode
 @see zlog_z()
 @endif
 */
void zvec_log_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zlog_z(x[i]); }
}

/**
 @if en
 @brief Natural logarithm. For `0 <= i < n`, evaluate `y[i]=zlog_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zlog_d().
 @code{.c}
 zvec_log_dvec(n, y, x);
 @endcode
 @see zlog_d()
 @else
 @brief 自然対数。`0 <= i < n` の各添字で `y[i]=zlog_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zlog_d() に従う。
 @code{.c}
 zvec_log_dvec(n, y, x);
 @endcode
 @see zlog_d()
 @endif
 */
void zvec_log_dvec(int n, dcomplex *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zlog_d(x[i]); }
}

/**
 @if en
 @brief Base-10 logarithm. For `0 <= i < n`, evaluate `y[i]=zlog10_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zlog10_z().
 @code{.c}
 zvec_log10_zvec(n, y, x);
 @endcode
 @see zlog10_z()
 @else
 @brief 常用対数。`0 <= i < n` の各添字で `y[i]=zlog10_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zlog10_z() に従う。
 @code{.c}
 zvec_log10_zvec(n, y, x);
 @endcode
 @see zlog10_z()
 @endif
 */
void zvec_log10_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zlog10_z(x[i]); }
}

/**
 @if en
 @brief Base-10 logarithm. For `0 <= i < n`, evaluate `y[i]=zlog10_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zlog10_d().
 @code{.c}
 zvec_log10_dvec(n, y, x);
 @endcode
 @see zlog10_d()
 @else
 @brief 常用対数。`0 <= i < n` の各添字で `y[i]=zlog10_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zlog10_d() に従う。
 @code{.c}
 zvec_log10_dvec(n, y, x);
 @endcode
 @see zlog10_d()
 @endif
 */
void zvec_log10_dvec(int n, dcomplex *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zlog10_d(x[i]); }
}

/**
 @if en
 @brief Base-2 logarithm. For `0 <= i < n`, evaluate `y[i]=zlog2_z(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zlog2_z().
 @code{.c}
 zvec_log2_zvec(n, y, x);
 @endcode
 @see zlog2_z()
 @else
 @brief 底 2 の対数。`0 <= i < n` の各添字で `y[i]=zlog2_z(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zlog2_z() に従う。
 @code{.c}
 zvec_log2_zvec(n, y, x);
 @endcode
 @see zlog2_z()
 @endif
 */
void zvec_log2_zvec(int n, dcomplex *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zlog2_z(x[i]); }
}

/**
 @if en
 @brief Base-2 logarithm. For `0 <= i < n`, evaluate `y[i]=zlog2_d(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zlog2_d().
 @code{.c}
 zvec_log2_dvec(n, y, x);
 @endcode
 @see zlog2_d()
 @else
 @brief 底 2 の対数。`0 <= i < n` の各添字で `y[i]=zlog2_d(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zlog2_d() に従う。
 @code{.c}
 zvec_log2_dvec(n, y, x);
 @endcode
 @see zlog2_d()
 @endif
 */
void zvec_log2_dvec(int n, dcomplex *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zlog2_d(x[i]); }
}

/** @} */

/////////////////////////////////////////////////////

/** @name dcomplex型ベクトルの関数 z=f(x,y) */
/** @{ */

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=zadd_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zadd_zz().
 @code{.c}
 zvec_add_zvec_zvec(n, z, x, y);
 @endcode
 @see zadd_zz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=zadd_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zadd_zz() に従う。
 @code{.c}
 zvec_add_zvec_zvec(n, z, x, y);
 @endcode
 @see zadd_zz()
 @endif
 */
void zvec_add_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zadd_zz(x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=zadd_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zadd_zd().
 @code{.c}
 zvec_add_zvec_dvec(n, z, x, y);
 @endcode
 @see zadd_zd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=zadd_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zadd_zd() に従う。
 @code{.c}
 zvec_add_zvec_dvec(n, z, x, y);
 @endcode
 @see zadd_zd()
 @endif
 */
void zvec_add_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zadd_zd(x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=zadd_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zadd_dz().
 @code{.c}
 zvec_add_dvec_zvec(n, z, x, y);
 @endcode
 @see zadd_dz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=zadd_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zadd_dz() に従う。
 @code{.c}
 zvec_add_dvec_zvec(n, z, x, y);
 @endcode
 @see zadd_dz()
 @endif
 */
void zvec_add_dvec_zvec(int n, dcomplex *z, double *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zadd_dz(x[i],y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=zadd_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zadd_zz().
 @code{.c}
 zvec_add_zvec_zscalar(n, z, x, y);
 @endcode
 @see zadd_zz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=zadd_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zadd_zz() に従う。
 @code{.c}
 zvec_add_zvec_zscalar(n, z, x, y);
 @endcode
 @see zadd_zz()
 @endif
 */
void zvec_add_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zadd_zz(x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=zadd_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zadd_zd().
 @code{.c}
 zvec_add_zvec_dscalar(n, z, x, y);
 @endcode
 @see zadd_zd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=zadd_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zadd_zd() に従う。
 @code{.c}
 zvec_add_zvec_dscalar(n, z, x, y);
 @endcode
 @see zadd_zd()
 @endif
 */
void zvec_add_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zadd_zd(x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=zadd_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zadd_dz().
 @code{.c}
 zvec_add_dvec_zscalar(n, z, x, y);
 @endcode
 @see zadd_dz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=zadd_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zadd_dz() に従う。
 @code{.c}
 zvec_add_dvec_zscalar(n, z, x, y);
 @endcode
 @see zadd_dz()
 @endif
 */
void zvec_add_dvec_zscalar(int n, dcomplex *z, double *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zadd_dz(x[i],y); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=zadd_zz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zadd_zz().
 @code{.c}
 zvec_add_zscalar_zvec(n, z, x, y);
 @endcode
 @see zadd_zz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=zadd_zz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zadd_zz() に従う。
 @code{.c}
 zvec_add_zscalar_zvec(n, z, x, y);
 @endcode
 @see zadd_zz()
 @endif
 */
void zvec_add_zscalar_zvec(int n, dcomplex *z, dcomplex x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zadd_zz(x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=zadd_zd(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zadd_zd().
 @code{.c}
 zvec_add_zscalar_dvec(n, z, x, y);
 @endcode
 @see zadd_zd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=zadd_zd(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zadd_zd() に従う。
 @code{.c}
 zvec_add_zscalar_dvec(n, z, x, y);
 @endcode
 @see zadd_zd()
 @endif
 */
void zvec_add_zscalar_dvec(int n, dcomplex *z, dcomplex x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zadd_zd(x,y[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `z[i]=zadd_dz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zadd_dz().
 @code{.c}
 zvec_add_dscalar_zvec(n, z, x, y);
 @endcode
 @see zadd_dz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `z[i]=zadd_dz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zadd_dz() に従う。
 @code{.c}
 zvec_add_dscalar_zvec(n, z, x, y);
 @endcode
 @see zadd_dz()
 @endif
 */
void zvec_add_dscalar_zvec(int n, dcomplex *z, double x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zadd_dz(x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=zsub_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zsub_zz().
 @code{.c}
 zvec_sub_zvec_zvec(n, z, x, y);
 @endcode
 @see zsub_zz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=zsub_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zsub_zz() に従う。
 @code{.c}
 zvec_sub_zvec_zvec(n, z, x, y);
 @endcode
 @see zsub_zz()
 @endif
 */
void zvec_sub_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zsub_zz(x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=zsub_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zsub_zd().
 @code{.c}
 zvec_sub_zvec_dvec(n, z, x, y);
 @endcode
 @see zsub_zd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=zsub_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zsub_zd() に従う。
 @code{.c}
 zvec_sub_zvec_dvec(n, z, x, y);
 @endcode
 @see zsub_zd()
 @endif
 */
void zvec_sub_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zsub_zd(x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=zsub_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zsub_dz().
 @code{.c}
 zvec_sub_dvec_zvec(n, z, x, y);
 @endcode
 @see zsub_dz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=zsub_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zsub_dz() に従う。
 @code{.c}
 zvec_sub_dvec_zvec(n, z, x, y);
 @endcode
 @see zsub_dz()
 @endif
 */
void zvec_sub_dvec_zvec(int n, dcomplex *z, double *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zsub_dz(x[i],y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=zsub_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zsub_zz().
 @code{.c}
 zvec_sub_zvec_zscalar(n, z, x, y);
 @endcode
 @see zsub_zz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=zsub_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zsub_zz() に従う。
 @code{.c}
 zvec_sub_zvec_zscalar(n, z, x, y);
 @endcode
 @see zsub_zz()
 @endif
 */
void zvec_sub_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zsub_zz(x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=zsub_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zsub_zd().
 @code{.c}
 zvec_sub_zvec_dscalar(n, z, x, y);
 @endcode
 @see zsub_zd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=zsub_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zsub_zd() に従う。
 @code{.c}
 zvec_sub_zvec_dscalar(n, z, x, y);
 @endcode
 @see zsub_zd()
 @endif
 */
void zvec_sub_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zsub_zd(x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=zsub_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zsub_dz().
 @code{.c}
 zvec_sub_dvec_zscalar(n, z, x, y);
 @endcode
 @see zsub_dz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=zsub_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zsub_dz() に従う。
 @code{.c}
 zvec_sub_dvec_zscalar(n, z, x, y);
 @endcode
 @see zsub_dz()
 @endif
 */
void zvec_sub_dvec_zscalar(int n, dcomplex *z, double *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zsub_dz(x[i],y); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=zsub_zz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zsub_zz().
 @code{.c}
 zvec_sub_zscalar_zvec(n, z, x, y);
 @endcode
 @see zsub_zz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=zsub_zz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zsub_zz() に従う。
 @code{.c}
 zvec_sub_zscalar_zvec(n, z, x, y);
 @endcode
 @see zsub_zz()
 @endif
 */
void zvec_sub_zscalar_zvec(int n, dcomplex *z, dcomplex x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zsub_zz(x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=zsub_zd(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zsub_zd().
 @code{.c}
 zvec_sub_zscalar_dvec(n, z, x, y);
 @endcode
 @see zsub_zd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=zsub_zd(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zsub_zd() に従う。
 @code{.c}
 zvec_sub_zscalar_dvec(n, z, x, y);
 @endcode
 @see zsub_zd()
 @endif
 */
void zvec_sub_zscalar_dvec(int n, dcomplex *z, dcomplex x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zsub_zd(x,y[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `z[i]=zsub_dz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zsub_dz().
 @code{.c}
 zvec_sub_dscalar_zvec(n, z, x, y);
 @endcode
 @see zsub_dz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `z[i]=zsub_dz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zsub_dz() に従う。
 @code{.c}
 zvec_sub_dscalar_zvec(n, z, x, y);
 @endcode
 @see zsub_dz()
 @endif
 */
void zvec_sub_dscalar_zvec(int n, dcomplex *z, double x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zsub_dz(x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=zmul_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zmul_zz().
 @code{.c}
 zvec_mul_zvec_zvec(n, z, x, y);
 @endcode
 @see zmul_zz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=zmul_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zmul_zz() に従う。
 @code{.c}
 zvec_mul_zvec_zvec(n, z, x, y);
 @endcode
 @see zmul_zz()
 @endif
 */
void zvec_mul_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zmul_zz(x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=zmul_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zmul_zd().
 @code{.c}
 zvec_mul_zvec_dvec(n, z, x, y);
 @endcode
 @see zmul_zd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=zmul_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zmul_zd() に従う。
 @code{.c}
 zvec_mul_zvec_dvec(n, z, x, y);
 @endcode
 @see zmul_zd()
 @endif
 */
void zvec_mul_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zmul_zd(x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=zmul_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zmul_dz().
 @code{.c}
 zvec_mul_dvec_zvec(n, z, x, y);
 @endcode
 @see zmul_dz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=zmul_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zmul_dz() に従う。
 @code{.c}
 zvec_mul_dvec_zvec(n, z, x, y);
 @endcode
 @see zmul_dz()
 @endif
 */
void zvec_mul_dvec_zvec(int n, dcomplex *z, double *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zmul_dz(x[i],y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=zmul_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zmul_zz().
 @code{.c}
 zvec_mul_zvec_zscalar(n, z, x, y);
 @endcode
 @see zmul_zz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=zmul_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zmul_zz() に従う。
 @code{.c}
 zvec_mul_zvec_zscalar(n, z, x, y);
 @endcode
 @see zmul_zz()
 @endif
 */
void zvec_mul_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zmul_zz(x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=zmul_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zmul_zd().
 @code{.c}
 zvec_mul_zvec_dscalar(n, z, x, y);
 @endcode
 @see zmul_zd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=zmul_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zmul_zd() に従う。
 @code{.c}
 zvec_mul_zvec_dscalar(n, z, x, y);
 @endcode
 @see zmul_zd()
 @endif
 */
void zvec_mul_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zmul_zd(x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=zmul_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zmul_dz().
 @code{.c}
 zvec_mul_dvec_zscalar(n, z, x, y);
 @endcode
 @see zmul_dz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=zmul_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zmul_dz() に従う。
 @code{.c}
 zvec_mul_dvec_zscalar(n, z, x, y);
 @endcode
 @see zmul_dz()
 @endif
 */
void zvec_mul_dvec_zscalar(int n, dcomplex *z, double *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zmul_dz(x[i],y); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=zmul_zz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zmul_zz().
 @code{.c}
 zvec_mul_zscalar_zvec(n, z, x, y);
 @endcode
 @see zmul_zz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=zmul_zz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zmul_zz() に従う。
 @code{.c}
 zvec_mul_zscalar_zvec(n, z, x, y);
 @endcode
 @see zmul_zz()
 @endif
 */
void zvec_mul_zscalar_zvec(int n, dcomplex *z, dcomplex x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zmul_zz(x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=zmul_zd(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zmul_zd().
 @code{.c}
 zvec_mul_zscalar_dvec(n, z, x, y);
 @endcode
 @see zmul_zd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=zmul_zd(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zmul_zd() に従う。
 @code{.c}
 zvec_mul_zscalar_dvec(n, z, x, y);
 @endcode
 @see zmul_zd()
 @endif
 */
void zvec_mul_zscalar_dvec(int n, dcomplex *z, dcomplex x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zmul_zd(x,y[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `z[i]=zmul_dz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zmul_dz().
 @code{.c}
 zvec_mul_dscalar_zvec(n, z, x, y);
 @endcode
 @see zmul_dz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `z[i]=zmul_dz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zmul_dz() に従う。
 @code{.c}
 zvec_mul_dscalar_zvec(n, z, x, y);
 @endcode
 @see zmul_dz()
 @endif
 */
void zvec_mul_dscalar_zvec(int n, dcomplex *z, double x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zmul_dz(x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=zdiv_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zdiv_zz().
 @code{.c}
 zvec_div_zvec_zvec(n, z, x, y);
 @endcode
 @see zdiv_zz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=zdiv_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zdiv_zz() に従う。
 @code{.c}
 zvec_div_zvec_zvec(n, z, x, y);
 @endcode
 @see zdiv_zz()
 @endif
 */
void zvec_div_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zdiv_zz(x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=zdiv_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zdiv_zd().
 @code{.c}
 zvec_div_zvec_dvec(n, z, x, y);
 @endcode
 @see zdiv_zd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=zdiv_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zdiv_zd() に従う。
 @code{.c}
 zvec_div_zvec_dvec(n, z, x, y);
 @endcode
 @see zdiv_zd()
 @endif
 */
void zvec_div_zvec_dvec(int n, dcomplex *z, dcomplex *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zdiv_zd(x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=zdiv_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zdiv_dz().
 @code{.c}
 zvec_div_dvec_zvec(n, z, x, y);
 @endcode
 @see zdiv_dz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=zdiv_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zdiv_dz() に従う。
 @code{.c}
 zvec_div_dvec_zvec(n, z, x, y);
 @endcode
 @see zdiv_dz()
 @endif
 */
void zvec_div_dvec_zvec(int n, dcomplex *z, double *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zdiv_dz(x[i],y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=zdiv_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zdiv_zz().
 @code{.c}
 zvec_div_zvec_zscalar(n, z, x, y);
 @endcode
 @see zdiv_zz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=zdiv_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zdiv_zz() に従う。
 @code{.c}
 zvec_div_zvec_zscalar(n, z, x, y);
 @endcode
 @see zdiv_zz()
 @endif
 */
void zvec_div_zvec_zscalar(int n, dcomplex *z, dcomplex *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zdiv_zz(x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=zdiv_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zdiv_zd().
 @code{.c}
 zvec_div_zvec_dscalar(n, z, x, y);
 @endcode
 @see zdiv_zd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=zdiv_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zdiv_zd() に従う。
 @code{.c}
 zvec_div_zvec_dscalar(n, z, x, y);
 @endcode
 @see zdiv_zd()
 @endif
 */
void zvec_div_zvec_dscalar(int n, dcomplex *z, dcomplex *x, double y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zdiv_zd(x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=zdiv_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zdiv_dz().
 @code{.c}
 zvec_div_dvec_zscalar(n, z, x, y);
 @endcode
 @see zdiv_dz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=zdiv_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zdiv_dz() に従う。
 @code{.c}
 zvec_div_dvec_zscalar(n, z, x, y);
 @endcode
 @see zdiv_dz()
 @endif
 */
void zvec_div_dvec_zscalar(int n, dcomplex *z, double *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zdiv_dz(x[i],y); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=zdiv_zz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zdiv_zz().
 @code{.c}
 zvec_div_zscalar_zvec(n, z, x, y);
 @endcode
 @see zdiv_zz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=zdiv_zz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zdiv_zz() に従う。
 @code{.c}
 zvec_div_zscalar_zvec(n, z, x, y);
 @endcode
 @see zdiv_zz()
 @endif
 */
void zvec_div_zscalar_zvec(int n, dcomplex *z, dcomplex x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zdiv_zz(x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=zdiv_zd(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zdiv_zd().
 @code{.c}
 zvec_div_zscalar_dvec(n, z, x, y);
 @endcode
 @see zdiv_zd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=zdiv_zd(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zdiv_zd() に従う。
 @code{.c}
 zvec_div_zscalar_dvec(n, z, x, y);
 @endcode
 @see zdiv_zd()
 @endif
 */
void zvec_div_zscalar_dvec(int n, dcomplex *z, dcomplex x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zdiv_zd(x,y[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `z[i]=zdiv_dz(x,y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Shared across iterations.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zdiv_dz().
 @code{.c}
 zvec_div_dscalar_zvec(n, z, x, y);
 @endcode
 @see zdiv_dz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `z[i]=zdiv_dz(x,y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 全反復で共通の入力。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zdiv_dz() に従う。
 @code{.c}
 zvec_div_dscalar_zvec(n, z, x, y);
 @endcode
 @see zdiv_dz()
 @endif
 */
void zvec_div_dscalar_zvec(int n, dcomplex *z, double x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zdiv_dz(x,y[i]); }
}

/**
 @if en
 @brief Inner product.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Inner product (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 dcomplex result = zinnprod_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @else
 @brief 内積。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 内積（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 dcomplex result = zinnprod_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex zinnprod_zvec_zvec(int n, dcomplex *x, dcomplex *y)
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
 @param[in] n Integer exponent.
 @return Raise x to the integer power n (dcomplex).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `y`.
 @code{.c}
 dcomplex result = zpow_i(x, n);
 @endcode
 @see zvec.c
 @else
 @brief x の整数 n 乗。
 @param[in] x 入力 x。
 @param[in] n 整数指数。
 @return x の整数 n 乗（dcomplex）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `y`。
 @code{.c}
 dcomplex result = zpow_i(x, n);
 @endcode
 @see zvec.c
 @endif
 */
dcomplex zpow_i(dcomplex x, int n)
{
  int i;
  dcomplex y={0,0},a;
  if(n==0){
    Z_SET(y,1,0);
  }else if(n>0){
    Z_LET(y,x);
    for(i=1 ;i<n ;i++){
      Z_SET_TIMES(a,y,x); Z_LET(y,a);
    }
  }else if(n<0){
    Z_LET(y,x);
    for(i=1; i<(-n); i++){
      Z_SET_TIMES(a,y,x); Z_LET(y,a);
    }
    Z_SET_INV(a,y); Z_LET(y,a);
  }else{
    // error
  }
  return y;
}

/**
 @if en
 @brief Absolute direction cosine.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Absolute direction cosine (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `dcos`.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 double result = ddcos_abs_zvec_zvec(n, x, y);
 @endcode
 @see dnorm2_zvec(), zinnprod_zvec_zvec()
 @else
 @brief 方向余弦の絶対値。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 方向余弦の絶対値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `dcos`。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 double result = ddcos_abs_zvec_zvec(n, x, y);
 @endcode
 @see dnorm2_zvec(), zinnprod_zvec_zvec()
 @endif
 */
double ddcos_abs_zvec_zvec(int n, dcomplex *x, dcomplex *y)
{
  double norm_x,norm_y,dcos;
  dcomplex dot;
  norm_x=dnorm2_zvec(n,x);
  norm_y=dnorm2_zvec(n,y);
  dot=zinnprod_zvec_zvec(n,x,y);
  dcos=Z_ABS(dot);
  dcos/=norm_x*norm_y;
  return dcos;
}

/**
 @if en
 @brief Compute an angle in radians.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Compute an angle in radians (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `theta`.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 double result = dangle_zvec_zvec(n, x, y);
 @endcode
 @see ddcos_abs_zvec_zvec()
 @else
 @brief 角度をラジアンで計算。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 角度をラジアンで計算（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `theta`。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 double result = dangle_zvec_zvec(n, x, y);
 @endcode
 @see ddcos_abs_zvec_zvec()
 @endif
 */
double dangle_zvec_zvec(int n, dcomplex *x, dcomplex *y)
{
  double theta;
  theta=ddcos_abs_zvec_zvec(n,x,y);
  if(theta>1) theta=1;
  theta=acos(theta);
  return theta;
}

/**
 @if en
 @brief Compute an angle in degrees.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Compute an angle in degrees (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `dangle_zvec_zvec(n,x,y)*(180.0/M_PI)`.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 double result = ddeg_angle_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @else
 @brief 角度を度単位で計算。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 角度を度単位で計算（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `dangle_zvec_zvec(n,x,y)*(180.0/M_PI)`。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 double result = ddeg_angle_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @endif
 */
double ddeg_angle_zvec_zvec(int n, dcomplex *x, dcomplex *y)
{
  return dangle_zvec_zvec(n,x,y)*(180.0/M_PI);
}

/**
 @if en
 @brief Sum of absolute differences.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Sum of absolute differences (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dsum_abs_sub_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @else
 @brief 差の絶対値の総和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 差の絶対値の総和（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dsum_abs_sub_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @endif
 */
double dsum_abs_sub_zvec_zvec(int n, dcomplex *x, dcomplex *y)
{
  int i;
  double value;
  value=0.0;
  for(i=0; i<n; i++) value+=Z_DIST(x[i],y[i]);
  return value;
}

/**
 @if en
 @brief Maximum absolute difference.
 @param[in] n Positive element count.
 @param[in] x Input x.
 @param[in] y Input y.
 @return Maximum absolute difference (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dmax_abs_sub_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @else
 @brief 差の絶対値の最大値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 差の絶対値の最大値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dmax_abs_sub_zvec_zvec(n, x, y);
 @endcode
 @see zvec.c
 @endif
 */
double dmax_abs_sub_zvec_zvec(int n, dcomplex *x, dcomplex *y)
{
  int i;
  double value,a;
  value=Z_DIST2(x[0],y[0]);
  for(i=1; i<n; i++){
    a=Z_DIST2(x[i],y[i]);
    if(a>value) value=a;
  }
  value=sqrt(value);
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
 dvec_abs_sub_zvec_zvec(n, z, x, y);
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
 dvec_abs_sub_zvec_zvec(n, z, x, y);
 @endcode
 @see is_macros.h
 @endif
 */
void dvec_abs_sub_zvec_zvec(int n, double *z, dcomplex *x, dcomplex *y)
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
 dvec_abs_sub_zvec_zscalar(n, z, x, y);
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
 dvec_abs_sub_zvec_zscalar(n, z, x, y);
 @endcode
 @see is_macros.h
 @endif
 */
void dvec_abs_sub_zvec_zscalar(int n, double *z, dcomplex *x, dcomplex y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=Z_DIST(x[i],y); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `z[i]=zmax2_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zmax2_zz().
 @code{.c}
 zvec_max2_zvec_zvec(n, z, x, y);
 @endcode
 @see zmax2_zz()
 @else
 @brief `0 <= i < n` の各添字で `z[i]=zmax2_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zmax2_zz() に従う。
 @code{.c}
 zvec_max2_zvec_zvec(n, z, x, y);
 @endcode
 @see zmax2_zz()
 @endif
 */
void zvec_max2_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zmax2_zz(x[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `z[i]=zmin2_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zmin2_zz().
 @code{.c}
 zvec_min2_zvec_zvec(n, z, x, y);
 @endcode
 @see zmin2_zz()
 @else
 @brief `0 <= i < n` の各添字で `z[i]=zmin2_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zmin2_zz() に従う。
 @code{.c}
 zvec_min2_zvec_zvec(n, z, x, y);
 @endcode
 @see zmin2_zz()
 @endif
 */
void zvec_min2_zvec_zvec(int n, dcomplex *z, dcomplex *x, dcomplex *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=zmin2_zz(x[i],y[i]); }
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
 zvec_add_scaled(n, y, a, x);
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
 zvec_add_scaled(n, y, a, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_add_scaled(int n, dcomplex *y, dcomplex a, dcomplex *x)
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
 zvec_sub_scaled(n, y, a, x);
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
 zvec_sub_scaled(n, y, a, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_sub_scaled(int n, dcomplex *y, dcomplex a, dcomplex *x)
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
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_orthogonalize(n, y, x);
 @endcode
 @see zinnprod_zvec_zvec(), zvec_add_scaled()
 @else
 @brief 単位ベクトル方向の射影を除去。
 @param[in] n 正の要素数。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_orthogonalize(n, y, x);
 @endcode
 @see zinnprod_zvec_zvec(), zvec_add_scaled()
 @endif
 */
void zvec_orthogonalize(int n, dcomplex *y, dcomplex *x)
{
  dcomplex dot;
  dot=zinnprod_zvec_zvec(n,x,y);
  Z_R(dot)=-Z_R(dot);
  Z_I(dot)=-Z_I(dot);
  zvec_add_scaled(n,y,dot,x);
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
 @param[in] name Display label.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_print(n, x, name, format, digits);
 @endcode
 @see svec_allocate(), zvec_get_svec(), svec_print(), svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_print(n, x, name, format, digits);
 @endcode
 @see svec_allocate(), zvec_get_svec(), svec_print(), svec_free()
 @endif
 */
void zvec_print(int n, dcomplex *x, char *name, char format, int digits)
{
  char **s=NULL;
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=svec_allocate(n);
  zvec_get_svec(n,s,x,format,digits);
  svec_print(n,s,name);
  s=svec_free(n,s);
  /*
   int i;
   char format[128];
   if(STR_EQ(f,"e")){ LIBIS_FORMAT(format,"(%%%d.%d%s, %%%d.%d%s)\n",digits+7,digits,f,digits+7,digits,f); }
   else             { LIBIS_FORMAT(format,"%%-.%d%s%%+.%d%si\n",digits,f,digits,f); }
   if(x==NULL){
   if(name!=NULL){ printf("%s=NULL\n",name); }
   else          { printf("NULL\n"); }
   return;
   }
   if(name!=NULL){ printf("%s\n",name); }
   if(x==NULL) return;
   for(i=0; i<n; i++){
   printf(format,Z_R(x[i]),Z_I(x[i]));
   }
   */
}

/**
 @if en
 @brief Save text data.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 zvec_save(n, x, offset, "%s", "data.bin");
 @endcode
 @see zvec.c
 @else
 @brief テキスト形式で保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 zvec_save(n, x, offset, "%s", "data.bin");
 @endcode
 @see zvec.c
 @endif
 */
void zvec_save(int n, dcomplex *x, int offset, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp);   // file name
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); } // open
  for(i=0; i<n; i++){ fprintf(fid,"%d\t%+.20e\t%+.20e\n",i+offset,Z_R(x[i]),Z_I(x[i])); } // write
  fclose(fid); // close
}

/**
 @if en
 @brief Save text data.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 zvec_save_cplane(n, x, "%s", "data.bin");
 @endcode
 @see zvec.c
 @else
 @brief テキスト形式で保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 zvec_save_cplane(n, x, "%s", "data.bin");
 @endcode
 @see zvec.c
 @endif
 */
void zvec_save_cplane(int n, dcomplex *x, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp);   // file name
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); } // open
  for(i=0; i<n; i++){ fprintf(fid,"%+.20e\t%+.20e\n",Z_R(x[i]),Z_I(x[i])); } // write
  fclose(fid); // close
}

/**
 @if en
 @brief Save text data.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] label Input label.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 zvec_save_cplane_label(n, x, offset, label, "%s", "data.bin");
 @endcode
 @see zvec.c
 @else
 @brief テキスト形式で保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] label 入力 label。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 zvec_save_cplane_label(n, x, offset, label, "%s", "data.bin");
 @endcode
 @see zvec.c
 @endif
 */
void zvec_save_cplane_label(int n, dcomplex *x, int offset, int *label, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp); // file name
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); } // open
  for(i=0; i<n; i++){ fprintf(fid,"%+.20e\t%+.20e\t%d\n",Z_R(x[i]),Z_I(x[i]),label[i]+offset); } // write
  fclose(fid); // close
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
 zvec_bin_save(n, x, "%s", "data.bin");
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
 zvec_bin_save(n, x, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void zvec_bin_save(int n, dcomplex *x, char* fmt, ...)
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
 @return Owned storage. Check for NULL and release with zvec_free().
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. Failure path: LIBIS_FAIL. Return expressions include `out`.
 @code{.c}
 dcomplex * result = zvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、zvec_free() で解放する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `out`。
 @code{.c}
 dcomplex * result = zvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
dcomplex *zvec_bin_load(int *n, char* fmt, ...)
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
 @param[out] y Result storage for y.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_mul_zmat_zvec(m, n, y, A, LDA, x);
 @endcode
 @see zvec.c
 @else
 @brief 行列ベクトル演算 `y = A x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_mul_zmat_zvec(m, n, y, A, LDA, x);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_mul_zmat_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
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
 @param[in,out] y Initial value and updated result.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_add_mul_zmat_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < m, 0 <= j < n` の各添字で `Z_ADD_TIMES(y[i],MAT(A,i,j,LDA),x[j])` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_add_mul_zmat_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_add_mul_zmat_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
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
 @param[in,out] y Initial value and updated result.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_sub_zmat_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief 減算。`0 <= i < m, 0 <= j < n` の各添字で `Z_SUB_TIMES(y[i],MAT(A,i,j,LDA),x[j])` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_sub_zmat_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_sub_zmat_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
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
 @param[out] y Result storage for y.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_mul_zmat_t_zvec(m, n, y, A, LDA, x);
 @endcode
 @see zvec.c
 @else
 @brief 行列ベクトル演算 `y = A^T x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_mul_zmat_t_zvec(m, n, y, A, LDA, x);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_mul_zmat_t_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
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
 @param[in,out] y Initial value and updated result.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_add_mul_zmat_t_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `Z_ADD_TIMES(y[j],MAT(A,i,j,LDA),x[i])` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_add_mul_zmat_t_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_add_mul_zmat_t_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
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
 @param[in,out] y Initial value and updated result.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_sub_zmat_t_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `Z_SUB_TIMES(y[j],MAT(A,i,j,LDA),x[i])` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_sub_zmat_t_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_sub_zmat_t_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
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
 @param[out] y Result storage for y.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zvec_mul_zmat_ct_zvec(m, n, y, A, LDA, x);
 @endcode
 @see zvec.c
 @else
 @brief 行列ベクトル演算 `y = A^H x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zvec_mul_zmat_ct_zvec(m, n, y, A, LDA, x);
 @endcode
 @see zvec.c
 @endif
 */
void zvec_mul_zmat_ct_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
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
 @param[in,out] y Initial value and updated result.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_add_mul_zmat_ct_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `Z_ADD_DOT(y[j],MAT(A,i,j,LDA),x[i])` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_add_mul_zmat_ct_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_add_mul_zmat_ct_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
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
 @param[in,out] y Initial value and updated result.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 zvec_sub_zmat_ct_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `Z_SUB_DOT(y[j],MAT(A,i,j,LDA),x[i])` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 zvec_sub_zmat_ct_zvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void zvec_sub_zmat_ct_zvec(int m, int n, dcomplex *y, dcomplex *A, int LDA, dcomplex *x)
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
 @brief For `0 <= i < n`, evaluate `y[i]=zis_nan(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zis_nan().
 @code{.c}
 isnan_zvec(n, y, x);
 @endcode
 @see zis_nan()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=zis_nan(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zis_nan() に従う。
 @code{.c}
 isnan_zvec(n, y, x);
 @endcode
 @see zis_nan()
 @endif
 */
void isnan_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zis_nan(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=zis_inf(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zis_inf().
 @code{.c}
 isinf_zvec(n, y, x);
 @endcode
 @see zis_inf()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=zis_inf(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zis_inf() に従う。
 @code{.c}
 isinf_zvec(n, y, x);
 @endcode
 @see zis_inf()
 @endif
 */
void isinf_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zis_inf(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=zis_finite(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zis_finite().
 @code{.c}
 isfinite_zvec(n, y, x);
 @endcode
 @see zis_finite()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=zis_finite(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zis_finite() に従う。
 @code{.c}
 isfinite_zvec(n, y, x);
 @endcode
 @see zis_finite()
 @endif
 */
void isfinite_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zis_finite(x[i]); }
  return;
}

/**
 @if en
 @brief Compute a number mask for individual entries.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 isnumber_zvec(n, y, x);
 @endcode
 @see isfinite_zvec()
 @else
 @brief 要素ごとの数値判定を格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 isnumber_zvec(n, y, x);
 @endcode
 @see isfinite_zvec()
 @endif
 */
void isnumber_zvec(int n, int *y, dcomplex *x)
{
  isfinite_zvec(n, y, x);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=zis_zero(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zis_zero().
 @code{.c}
 iszero_zvec(n, y, x);
 @endcode
 @see zis_zero()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=zis_zero(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zis_zero() に従う。
 @code{.c}
 iszero_zvec(n, y, x);
 @endcode
 @see zis_zero()
 @endif
 */
void iszero_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zis_zero(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=zis_real(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zis_real().
 @code{.c}
 isreal_zvec(n, y, x);
 @endcode
 @see zis_real()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=zis_real(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zis_real() に従う。
 @code{.c}
 isreal_zvec(n, y, x);
 @endcode
 @see zis_real()
 @endif
 */
void isreal_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zis_real(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=zis_pure_imaginary(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zis_pure_imaginary().
 @code{.c}
 ispureimaginary_zvec(n, y, x);
 @endcode
 @see zis_pure_imaginary()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=zis_pure_imaginary(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zis_pure_imaginary() に従う。
 @code{.c}
 ispureimaginary_zvec(n, y, x);
 @endcode
 @see zis_pure_imaginary()
 @endif
 */
void ispureimaginary_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zis_pure_imaginary(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=zis_imaginary(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow zis_imaginary().
 @code{.c}
 isimaginary_zvec(n, y, x);
 @endcode
 @see zis_imaginary()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=zis_imaginary(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは zis_imaginary() に従う。
 @code{.c}
 isimaginary_zvec(n, y, x);
 @endcode
 @see zis_imaginary()
 @endif
 */
void isimaginary_zvec(int n, int *y, dcomplex *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=zis_imaginary(x[i]); }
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
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_zvec_zvec(n, z, x, y);
 @endcode
 @see eq_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_zz() に従う。判定値の丸めなし。
 @code{.c}
 eq_zvec_zvec(n, z, x, y);
 @endcode
 @see eq_zz()
 @endif
 */
void eq_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=eq_zz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_zvec_dvec(n, z, x, y);
 @endcode
 @see eq_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_zd() に従う。判定値の丸めなし。
 @code{.c}
 eq_zvec_dvec(n, z, x, y);
 @endcode
 @see eq_zd()
 @endif
 */
void eq_zvec_dvec(int n, int *z, dcomplex *x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=eq_zd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_dvec_zvec(n, z, x, y);
 @endcode
 @see eq_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_dz() に従う。判定値の丸めなし。
 @code{.c}
 eq_dvec_zvec(n, z, x, y);
 @endcode
 @see eq_dz()
 @endif
 */
void eq_dvec_zvec(int n, int *z, double   *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=eq_dz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_zvec_zvec(n, z, x, y);
 @endcode
 @see ne_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_zz() に従う。判定値の丸めなし。
 @code{.c}
 ne_zvec_zvec(n, z, x, y);
 @endcode
 @see ne_zz()
 @endif
 */
void ne_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=ne_zz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_zvec_dvec(n, z, x, y);
 @endcode
 @see ne_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_zd() に従う。判定値の丸めなし。
 @code{.c}
 ne_zvec_dvec(n, z, x, y);
 @endcode
 @see ne_zd()
 @endif
 */
void ne_zvec_dvec(int n, int *z, dcomplex *x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=ne_zd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_dvec_zvec(n, z, x, y);
 @endcode
 @see ne_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_dz() に従う。判定値の丸めなし。
 @code{.c}
 ne_dvec_zvec(n, z, x, y);
 @endcode
 @see ne_dz()
 @endif
 */
void ne_dvec_zvec(int n, int *z, double   *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=ne_dz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_zvec_zvec(n, z, x, y);
 @endcode
 @see gt_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_zz() に従う。判定値の丸めなし。
 @code{.c}
 gt_zvec_zvec(n, z, x, y);
 @endcode
 @see gt_zz()
 @endif
 */
void gt_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=gt_zz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_zvec_dvec(n, z, x, y);
 @endcode
 @see gt_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_zd() に従う。判定値の丸めなし。
 @code{.c}
 gt_zvec_dvec(n, z, x, y);
 @endcode
 @see gt_zd()
 @endif
 */
void gt_zvec_dvec(int n, int *z, dcomplex *x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=gt_zd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_dvec_zvec(n, z, x, y);
 @endcode
 @see gt_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_dz() に従う。判定値の丸めなし。
 @code{.c}
 gt_dvec_zvec(n, z, x, y);
 @endcode
 @see gt_dz()
 @endif
 */
void gt_dvec_zvec(int n, int *z, double   *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=gt_dz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_zvec_zvec(n, z, x, y);
 @endcode
 @see ge_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_zz() に従う。判定値の丸めなし。
 @code{.c}
 ge_zvec_zvec(n, z, x, y);
 @endcode
 @see ge_zz()
 @endif
 */
void ge_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=ge_zz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_zvec_dvec(n, z, x, y);
 @endcode
 @see ge_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_zd() に従う。判定値の丸めなし。
 @code{.c}
 ge_zvec_dvec(n, z, x, y);
 @endcode
 @see ge_zd()
 @endif
 */
void ge_zvec_dvec(int n, int *z, dcomplex *x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=ge_zd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_dvec_zvec(n, z, x, y);
 @endcode
 @see ge_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_dz() に従う。判定値の丸めなし。
 @code{.c}
 ge_dvec_zvec(n, z, x, y);
 @endcode
 @see ge_dz()
 @endif
 */
void ge_dvec_zvec(int n, int *z, double   *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=ge_dz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_zvec_zvec(n, z, x, y);
 @endcode
 @see lt_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_zz() に従う。判定値の丸めなし。
 @code{.c}
 lt_zvec_zvec(n, z, x, y);
 @endcode
 @see lt_zz()
 @endif
 */
void lt_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=lt_zz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_zvec_dvec(n, z, x, y);
 @endcode
 @see lt_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_zd() に従う。判定値の丸めなし。
 @code{.c}
 lt_zvec_dvec(n, z, x, y);
 @endcode
 @see lt_zd()
 @endif
 */
void lt_zvec_dvec(int n, int *z, dcomplex *x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=lt_zd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_dvec_zvec(n, z, x, y);
 @endcode
 @see lt_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_dz() に従う。判定値の丸めなし。
 @code{.c}
 lt_dvec_zvec(n, z, x, y);
 @endcode
 @see lt_dz()
 @endif
 */
void lt_dvec_zvec(int n, int *z, double   *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=lt_dz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_zz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_zvec_zvec(n, z, x, y);
 @endcode
 @see le_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_zz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_zz() に従う。判定値の丸めなし。
 @code{.c}
 le_zvec_zvec(n, z, x, y);
 @endcode
 @see le_zz()
 @endif
 */
void le_zvec_zvec(int n, int *z, dcomplex *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=le_zz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_zd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_zvec_dvec(n, z, x, y);
 @endcode
 @see le_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_zd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_zd() に従う。判定値の丸めなし。
 @code{.c}
 le_zvec_dvec(n, z, x, y);
 @endcode
 @see le_zd()
 @endif
 */
void le_zvec_dvec(int n, int *z, dcomplex *x, double   *y){ int i; for(i=0; i<n; i++){ z[i]=le_zd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_dz(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_dvec_zvec(n, z, x, y);
 @endcode
 @see le_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_dz(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_dz() に従う。判定値の丸めなし。
 @code{.c}
 le_dvec_zvec(n, z, x, y);
 @endcode
 @see le_dz()
 @endif
 */
void le_dvec_zvec(int n, int *z, double   *x, dcomplex *y){ int i; for(i=0; i<n; i++){ z[i]=le_dz(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_zvec_zscalar(n, z, x, y);
 @endcode
 @see eq_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_zz() に従う。判定値の丸めなし。
 @code{.c}
 eq_zvec_zscalar(n, z, x, y);
 @endcode
 @see eq_zz()
 @endif
 */
void eq_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=eq_zz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_zvec_dscalar(n, z, x, y);
 @endcode
 @see eq_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_zd() に従う。判定値の丸めなし。
 @code{.c}
 eq_zvec_dscalar(n, z, x, y);
 @endcode
 @see eq_zd()
 @endif
 */
void eq_zvec_dscalar(int n, int *z, dcomplex *x, double   y){ int i; for(i=0; i<n; i++){ z[i]=eq_zd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_dvec_zscalar(n, z, x, y);
 @endcode
 @see eq_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_dz() に従う。判定値の丸めなし。
 @code{.c}
 eq_dvec_zscalar(n, z, x, y);
 @endcode
 @see eq_dz()
 @endif
 */
void eq_dvec_zscalar(int n, int *z, double   *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=eq_dz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_zvec_zscalar(n, z, x, y);
 @endcode
 @see ne_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_zz() に従う。判定値の丸めなし。
 @code{.c}
 ne_zvec_zscalar(n, z, x, y);
 @endcode
 @see ne_zz()
 @endif
 */
void ne_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=ne_zz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_zvec_dscalar(n, z, x, y);
 @endcode
 @see ne_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_zd() に従う。判定値の丸めなし。
 @code{.c}
 ne_zvec_dscalar(n, z, x, y);
 @endcode
 @see ne_zd()
 @endif
 */
void ne_zvec_dscalar(int n, int *z, dcomplex *x, double   y){ int i; for(i=0; i<n; i++){ z[i]=ne_zd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_dvec_zscalar(n, z, x, y);
 @endcode
 @see ne_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_dz() に従う。判定値の丸めなし。
 @code{.c}
 ne_dvec_zscalar(n, z, x, y);
 @endcode
 @see ne_dz()
 @endif
 */
void ne_dvec_zscalar(int n, int *z, double   *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=ne_dz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_zvec_zscalar(n, z, x, y);
 @endcode
 @see gt_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_zz() に従う。判定値の丸めなし。
 @code{.c}
 gt_zvec_zscalar(n, z, x, y);
 @endcode
 @see gt_zz()
 @endif
 */
void gt_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=gt_zz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_zvec_dscalar(n, z, x, y);
 @endcode
 @see gt_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_zd() に従う。判定値の丸めなし。
 @code{.c}
 gt_zvec_dscalar(n, z, x, y);
 @endcode
 @see gt_zd()
 @endif
 */
void gt_zvec_dscalar(int n, int *z, dcomplex *x, double   y){ int i; for(i=0; i<n; i++){ z[i]=gt_zd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_dvec_zscalar(n, z, x, y);
 @endcode
 @see gt_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_dz() に従う。判定値の丸めなし。
 @code{.c}
 gt_dvec_zscalar(n, z, x, y);
 @endcode
 @see gt_dz()
 @endif
 */
void gt_dvec_zscalar(int n, int *z, double   *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=gt_dz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_zvec_zscalar(n, z, x, y);
 @endcode
 @see ge_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_zz() に従う。判定値の丸めなし。
 @code{.c}
 ge_zvec_zscalar(n, z, x, y);
 @endcode
 @see ge_zz()
 @endif
 */
void ge_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=ge_zz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_zvec_dscalar(n, z, x, y);
 @endcode
 @see ge_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_zd() に従う。判定値の丸めなし。
 @code{.c}
 ge_zvec_dscalar(n, z, x, y);
 @endcode
 @see ge_zd()
 @endif
 */
void ge_zvec_dscalar(int n, int *z, dcomplex *x, double   y){ int i; for(i=0; i<n; i++){ z[i]=ge_zd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_dvec_zscalar(n, z, x, y);
 @endcode
 @see ge_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_dz() に従う。判定値の丸めなし。
 @code{.c}
 ge_dvec_zscalar(n, z, x, y);
 @endcode
 @see ge_dz()
 @endif
 */
void ge_dvec_zscalar(int n, int *z, double   *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=ge_dz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_zvec_zscalar(n, z, x, y);
 @endcode
 @see lt_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_zz() に従う。判定値の丸めなし。
 @code{.c}
 lt_zvec_zscalar(n, z, x, y);
 @endcode
 @see lt_zz()
 @endif
 */
void lt_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=lt_zz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_zvec_dscalar(n, z, x, y);
 @endcode
 @see lt_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_zd() に従う。判定値の丸めなし。
 @code{.c}
 lt_zvec_dscalar(n, z, x, y);
 @endcode
 @see lt_zd()
 @endif
 */
void lt_zvec_dscalar(int n, int *z, dcomplex *x, double   y){ int i; for(i=0; i<n; i++){ z[i]=lt_zd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_dvec_zscalar(n, z, x, y);
 @endcode
 @see lt_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_dz() に従う。判定値の丸めなし。
 @code{.c}
 lt_dvec_zscalar(n, z, x, y);
 @endcode
 @see lt_dz()
 @endif
 */
void lt_dvec_zscalar(int n, int *z, double   *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=lt_dz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_zz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_zz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_zvec_zscalar(n, z, x, y);
 @endcode
 @see le_zz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_zz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_zz() に従う。判定値の丸めなし。
 @code{.c}
 le_zvec_zscalar(n, z, x, y);
 @endcode
 @see le_zz()
 @endif
 */
void le_zvec_zscalar(int n, int *z, dcomplex *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=le_zz(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_zd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_zd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_zvec_dscalar(n, z, x, y);
 @endcode
 @see le_zd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_zd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_zd() に従う。判定値の丸めなし。
 @code{.c}
 le_zvec_dscalar(n, z, x, y);
 @endcode
 @see le_zd()
 @endif
 */
void le_zvec_dscalar(int n, int *z, dcomplex *x, double   y){ int i; for(i=0; i<n; i++){ z[i]=le_zd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_dz(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_dz() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_dvec_zscalar(n, z, x, y);
 @endcode
 @see le_dz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_dz(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_dz() に従う。判定値の丸めなし。
 @code{.c}
 le_dvec_zscalar(n, z, x, y);
 @endcode
 @see le_dz()
 @endif
 */
void le_dvec_zscalar(int n, int *z, double   *x, dcomplex y){ int i; for(i=0; i<n; i++){ z[i]=le_dz(x[i],y); }}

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
