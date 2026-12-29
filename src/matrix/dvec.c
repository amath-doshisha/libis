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
 @param[in] n Dimension n.
 @return Owned storage. Check for NULL and release with dvec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Return expressions include `(double*)libis_checked_storage(1,n,sizeof(double))`.
 @code{.c}
 double * result = dvec_allocate(n);
 @endcode
 @see dvec.c
 @else
 @brief 要素領域を確保。
 @param[in] n 寸法 n。
 @return 呼出側所有。NULL を確認し、dvec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 戻り式の例は `(double*)libis_checked_storage(1,n,sizeof(double))`。
 @code{.c}
 double * result = dvec_allocate(n);
 @endcode
 @see dvec.c
 @endif
 */
double *dvec_allocate(int n)
{
  return (double*)libis_checked_storage(1,n,sizeof(double));
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Owned storage. Check for NULL and release with dvec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Return expressions include `y`.
 @code{.c}
 double * result = libis_dvec_clone(n, x);
 @endcode
 @see dvec_allocate(), dvec_set_dvec()
 @else
 @brief 独立した複製を確保。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 呼出側所有。NULL を確認し、dvec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 戻り式の例は `y`。
 @code{.c}
 double * result = libis_dvec_clone(n, x);
 @endcode
 @see dvec_allocate(), dvec_set_dvec()
 @endif
 */
double *libis_dvec_clone(int n, double *x)
{
  double *y=NULL;
  y=dvec_allocate(n);
  dvec_set_dvec(n,y,x);
  return y;
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Owned storage. Check for NULL and release with dvec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Return expressions include `libis_dvec_clone(n,x)`.
 @code{.c}
 double * result = dvec_allocate_clone(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 独立した複製を確保。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 呼出側所有。NULL を確認し、dvec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 戻り式の例は `libis_dvec_clone(n,x)`。
 @code{.c}
 double * result = dvec_allocate_clone(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double *dvec_allocate_clone(int n, double *x)
{
  return libis_dvec_clone(n,x);
}

/**
 @if en
 @brief Allocate an independent copy.
 @param[in] n Dimension n.
 @param[in] y Input y.
 @return Owned storage. Check for NULL and release with dvec_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Return expressions include `libis_dvec_clone(n,y)`.
 @code{.c}
 double * result = dvec_allocate_clone_dvec(n, y);
 @endcode
 @see dvec.c
 @else
 @brief 独立した複製を確保。
 @param[in] n 寸法 n。
 @param[in] y 入力 y。
 @return 呼出側所有。NULL を確認し、dvec_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 戻り式の例は `libis_dvec_clone(n,y)`。
 @code{.c}
 double * result = dvec_allocate_clone_dvec(n, y);
 @endcode
 @see dvec.c
 @endif
 */
double *dvec_allocate_clone_dvec(int n, double *y)
{
  return libis_dvec_clone(n,y);
}

/**
 @if en
 @brief Release the allocation.
 @param[in] x Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation and its original dimensions where required. No rounding. Return expressions include `NULL`, `x=NULL`.
 @code{.c}
 double * result = dvec_free(x);
 @endcode
 @see dvec.c
 @else
 @brief 確保した領域を解放。
 @param[in] x 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保時のポインタと、必要に応じて確保時の寸法を渡す。丸めなし。 戻り式の例は `NULL`, `x=NULL`。
 @code{.c}
 double * result = dvec_free(x);
 @endcode
 @see dvec.c
 @endif
 */
double *dvec_free(double *x)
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
 dvec_set_nan(n, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `x[i]=NAN` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_set_nan(n, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_set_nan(int n, double *x)
{
  int i;
  for(i=0; i<n; i++){ x[i]=NAN; }
}

/**
 @if en
 @brief Set signed infinities.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] sgn Sign of infinity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dvec_set_inf(n, x, sgn);
 @endcode
 @see dvec.c
 @else
 @brief 符号付き無限大を設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] sgn 無限大の符号。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_set_inf(n, x, sgn);
 @endcode
 @see dvec.c
 @endif
 */
void dvec_set_inf(int n, double *x, int sgn)
{
  double zero=0;
  int i;
  for(i=0; i<n; i++){ x[i]=sgn/zero; }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `x[i]=0`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] x Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 dvec_set_zeros(n, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `x[i]=0` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_set_zeros(n, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_set_zeros(int n, double *x)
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
 dvec_set_ones(n, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `x[i]=1` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_set_ones(n, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_set_ones(int n, double *x)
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
 dvec_set_all_d(n, x, a);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `x[i]=a` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] x 書き込み可能な結果格納先。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_set_all_d(n, x, a);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_set_all_d(int n, double *x, double a)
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
 dvec_set_unit(n, x, k);
 @endcode
 @see dvec_set_zeros()
 @else
 @brief 第 k 基本ベクトルを設定。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] k 1 を置く位置。0 ≤ k < n。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_set_unit(n, x, k);
 @endcode
 @see dvec_set_zeros()
 @endif
 */
void dvec_set_unit(int n, double *x, int k)
{
  dvec_set_zeros(n,x);
  x[k]=1;
}

/**
 @if en
 @brief Fill with successive grid indices.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dvec_set_grid(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 連続した格子番号を格納。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_set_grid(n, x);
 @endcode
 @see dvec.c
 @endif
 */
void dvec_set_grid(int n, double *x)
{
  int i;
  for(i=0; i<n; i++) x[i]=i;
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
 dvec_set_rand(n, x, a, b);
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
 dvec_set_rand(n, x, a, b);
 @endcode
 @see genrand_int32()
 @endif
 */
void dvec_set_rand(int n, double *x, double a, double b){
  int i;
  for(i=0; i<n; i++){
    x[i]=genrand_int32();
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
 dvec_set_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_set_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_set_dvec(int n, double *y, double *x)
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
 dvec_set_ivec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_set_ivec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_set_ivec(int n, double *y, int *x)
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
 dvec_get_ivec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_get_ivec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_get_ivec(int n, int *y, double *x)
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
 ivec_set_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 ivec_set_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void ivec_set_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=x[i]; }
}

/**
 @if en
 @brief Parse the input strings.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dvec_set_svec(n, y, x);
 @endcode
 @see rallocate(), rset_s(), rget_d(), rmfree()
 @else
 @brief 入力文字列を数値に変換。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_set_svec(n, y, x);
 @endcode
 @see rallocate(), rset_s(), rget_d(), rmfree()
 @endif
 */
void dvec_set_svec(int n, double *y, char **x)
{
  int i;
  rmulti *a=NULL;
  a=rallocate();
  for(i=0; i<n; i++){
    rset_s(a,x[i]);
    y[i]=rget_d(a);    
  }
  a=rmfree(a);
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
 dvec_get_svec(n, y, x, format, digits);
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
 dvec_get_svec(n, y, x, format, digits);
 @endcode
 @see char_renew_sprintf()
 @endif
 */
void dvec_get_svec(int n, char **y, double *x, char format, int digits)
{
  char f[1024];
  int i;
  LIBIS_FORMAT(f,"%%-.%d%c",digits,format);
  for(i=0; i<n; i++){ y[i]=char_renew_sprintf(y[i],NULL,f,x[i]); }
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
 dvec_swap(n, x, y);
 @endcode
 @see dvec.c
 @else
 @brief 対応する各要素を交換。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in,out] y 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_swap(n, x, y);
 @endcode
 @see dvec.c
 @endif
 */
void dvec_swap(int n, double *x, double *y)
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
 dvec_reverse(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 要素順を反転。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_reverse(n, x);
 @endcode
 @see dvec.c
 @endif
 */
void dvec_reverse(int n, double *x)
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
 dvec_swap_at(x, i, j);
 @endcode
 @see dvec.c
 @else
 @brief 指定した二つの要素を交換。
 @param[in,out] x 初期値と更新後の値。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_swap_at(x, i, j);
 @endcode
 @see dvec.c
 @endif
 */
void dvec_swap_at(double *x, int i, int j)
{
  double foo;
  foo=x[i];
  x[i]=x[j];
  x[j]=foo;
}

/**
 @if en
 @brief Permute entries using I.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dvec_swap_index(n, x, I);
 @endcode
 @see dvec_allocate(), dvec_copy_dvec_index(), dvec_copy_dvec(), dvec_free()
 @else
 @brief I に従って要素を並べ替え。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_swap_index(n, x, I);
 @endcode
 @see dvec_allocate(), dvec_copy_dvec_index(), dvec_copy_dvec(), dvec_free()
 @endif
 */
void dvec_swap_index(int n, double *x, int *I)
{
  double *y=NULL;
  y=dvec_allocate(n);
  dvec_copy_dvec_index(n,y,x,I);
  dvec_copy_dvec(n,x,y);
  y=dvec_free(y);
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
 dvec_quick_sort(n, x, I, left, right);
 @endcode
 @see dvec_swap_at(), ivec_swap_at()
 @else
 @brief left から right の範囲を分割して整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @param[in] left 左端。
 @param[in] right 右端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_quick_sort(n, x, I, left, right);
 @endcode
 @see dvec_swap_at(), ivec_swap_at()
 @endif
 */
void dvec_quick_sort(int n, double *x, int *I, int left, int right)
{
  int i,last;
  if(left>=right) return;
  dvec_swap_at(x,left,(left+right)/2);
  if(I!=NULL) ivec_swap_at(I,left,(left+right)/2);
  last=left;
  for(i=left+1; i<=right; i++){
    if(x[i]<x[left]){
      ++last;
      dvec_swap_at(x,last,i);
      if(I!=NULL) ivec_swap_at(I,last,i);      
    }
  }
  dvec_swap_at(x,left,last);
  if(I!=NULL) ivec_swap_at(I,left,last);
  dvec_quick_sort(n,x,I,left,last-1);
  dvec_quick_sort(n,x,I,last+1,right);
}

/**
 @if en
 @brief Sort entries in place.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[out] I Optional n-entry permutation of the original indices. NULL omits it.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dvec_sort(n, x, I);
 @endcode
 @see ivec_set_grid(), dvec_quick_sort()
 @else
 @brief 要素をその場で整列。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] I 元の添字を記録する長さ n の配列。NULL なら記録を省略。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_sort(n, x, I);
 @endcode
 @see ivec_set_grid(), dvec_quick_sort()
 @endif
 */
void dvec_sort(int n, double *x, int *I)
{
  if(I!=NULL){ ivec_set_grid(n,I); }
  dvec_quick_sort(n,x,I,0,n-1);
}

/**
 @if en
 @brief Return the sorting permutation in I.
 @param[out] I Result storage for I.
 @param[in] n Dimension n.
 @param[in] X Input X.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dvec_sort_index(I, n, X);
 @endcode
 @see dvec_allocate(), dvec_copy_dvec(), dvec_sort(), dvec_free()
 @else
 @brief 整列順の添字を I に格納。
 @param[out] I 結果 I の格納先。
 @param[in] n 寸法 n。
 @param[in] X 入力 X。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_sort_index(I, n, X);
 @endcode
 @see dvec_allocate(), dvec_copy_dvec(), dvec_sort(), dvec_free()
 @endif
 */
void dvec_sort_index(int *I, int n, double *X)
{
  double *Y=NULL;
  Y=dvec_allocate(n);
  dvec_copy_dvec(n,Y,X);
  dvec_sort(n,Y,I);
  Y=dvec_free(Y);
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
 int result = dvec_is_finite(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 全要素が有限かを判定。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 全要素が有限かを判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `0`, `1`。
 @code{.c}
 int result = dvec_is_finite(n, x);
 @endcode
 @see dvec.c
 @endif
 */
int dvec_is_finite(int n, double *x)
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
 @return Detect a nonfinite entry (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `1`, `0`.
 @code{.c}
 int result = dvec_has_infinite(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 非有限値を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 非有限値を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = dvec_has_infinite(n, x);
 @endcode
 @see dvec.c
 @endif
 */
int dvec_has_infinite(int n, double *x)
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
 @return Detect NaN (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `1`, `0`.
 @code{.c}
 int result = dvec_has_nan(n, x);
 @endcode
 @see dvec.c
 @else
 @brief NaN を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return NaN を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = dvec_has_nan(n, x);
 @endcode
 @see dvec.c
 @endif
 */
int dvec_has_nan(int n, double *x)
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
 @return Detect infinity (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `1`, `0`.
 @code{.c}
 int result = dvec_has_inf(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 無限大を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 無限大を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = dvec_has_inf(n, x);
 @endcode
 @see dvec.c
 @endif
 */
int dvec_has_inf(int n, double *x)
{
  int i;
  for(i=0; i<n; i++){ if(isinf(x[i])){ return 1; } }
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
 int result = dvec_has_negative(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 負の要素を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 負の要素を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = dvec_has_negative(n, x);
 @endcode
 @see dvec.c
 @endif
 */
int dvec_has_negative(int n, double *x)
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
 @return Find a NaN in x paired with a finite y (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `1`, `0`.
 @code{.c}
 int result = dvec_has_nan_finite(n, x, y);
 @endcode
 @see dis_nan(), dis_finite()
 @else
 @brief x が NaN で y が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return x が NaN で y が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = dvec_has_nan_finite(n, x, y);
 @endcode
 @see dis_nan(), dis_finite()
 @endif
 */
int dvec_has_nan_finite(int n, double *x, double *y)
{
  int i;
  for(i=0; i<n; i++){ if(dis_nan(x[i]) && dis_finite(y[i])){ return 1; } }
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
 int result = dvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see dis_nan(), dis_finite()
 @else
 @brief x が NaN で y と z が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @param[in] z 入力 z。
 @return x が NaN で y と z が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = dvec_has_nan_finite_finite(n, x, y, z);
 @endcode
 @see dis_nan(), dis_finite()
 @endif
 */
int dvec_has_nan_finite_finite(int n, double *x, double *y, double *z)
{
  int i;
  for(i=0; i<n; i++){ if(dis_nan(x[i]) && dis_finite(y[i]) && dis_finite(z[i])){ return 1; } }
  return 0;
}

/** @} */

/////////////////////////////////////////////////////////////

/** @name double型ベクトルの関数 y=f(x) */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `frexp(x[i],&y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 dvec_get_exp(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `frexp(x[i],&y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_get_exp(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_get_exp(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ frexp(x[i],&y[i]); }
}

/**
 @if en
 @brief Map elements to their signs.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dvec_get_sgn(n, y, x);
 @endcode
 @see dvec.c
 @else
 @brief 各要素の符号を取得。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_get_sgn(n, y, x);
 @endcode
 @see dvec.c
 @endif
 */
void dvec_get_sgn(int n, int *y, double *x)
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
 dvec_copy_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief コピー。`0 <= i < n` の各添字で `y[i]=x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_copy_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_copy_dvec(int n, double *y, double *x)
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
 dvec_copy_dvec_index(n, Y, X, I);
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
 dvec_copy_dvec_index(n, Y, X, I);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_copy_dvec_index(int n, double *Y, double *X, int *I)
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
 dvec_intfloor_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=floor(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_intfloor_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_intfloor_dvec(int n, double *y, double *x){ int i; for(i=0; i<n; i++){ y[i]=floor(x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=ceil(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 dvec_intceil_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=ceil(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_intceil_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_intceil_dvec (int n, double *y, double *x){ int i; for(i=0; i<n; i++){ y[i]=ceil(x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=round(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 dvec_intround_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=round(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_intround_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_intround_dvec(int n, double *y, double *x){ int i; for(i=0; i<n; i++){ y[i]=round(x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=trunc(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 dvec_inttrunc_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=trunc(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_inttrunc_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_inttrunc_dvec(int n, double *y, double *x){ int i; for(i=0; i<n; i++){ y[i]=trunc(x[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=dtrunc10_d(x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow dtrunc10_d().
 @code{.c}
 dvec_trunc10_dvec(n, y, x, digits);
 @endcode
 @see dtrunc10_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=dtrunc10_d(x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは dtrunc10_d() に従う。
 @code{.c}
 dvec_trunc10_dvec(n, y, x, digits);
 @endcode
 @see dtrunc10_d()
 @endif
 */
void dvec_trunc10_dvec(int n, double *y, double *x, int digits){ int i; for(i=0; i<n; i++){ y[i]=dtrunc10_d(x[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=dtrunc2_d(x[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow dtrunc2_d().
 @code{.c}
 dvec_trunc2_dvec(n, y, x, digits);
 @endcode
 @see dtrunc2_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=dtrunc2_d(x[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは dtrunc2_d() に従う。
 @code{.c}
 dvec_trunc2_dvec(n, y, x, digits);
 @endcode
 @see dtrunc2_d()
 @endif
 */
void dvec_trunc2_dvec( int n, double *y, double *x, int digits){ int i; for(i=0; i<n; i++){ y[i]=dtrunc2_d(x[i],digits); }}

/**
 @if en
 @brief Negation. For `0 <= i < n`, evaluate `y[i]=-x[i]`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Uses native double arithmetic where applicable.
 @code{.c}
 dvec_neg_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 符号反転。`0 <= i < n` の各添字で `y[i]=-x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_neg_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_neg_dvec(int n, double *y, double *x)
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
 dvec_abs_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 絶対値。`0 <= i < n` の各添字で `y[i]=fabs(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_abs_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_abs_dvec(int n, double *y, double *x){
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
 dvec_pow2_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief `0 <= i < n` の各添字で `y[i]=x[i]*x[i]` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_pow2_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_pow2_dvec(int n, double *y, double *x){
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
 dvec_log2_abs_dvec(n, y, x);
 @endcode
 @see dvec.c
 @else
 @brief 要素別に絶対値の底 2 の対数を計算。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_log2_abs_dvec(n, y, x);
 @endcode
 @see dvec.c
 @endif
 */
void dvec_log2_abs_dvec(int n, double *y, double *x)
{
  int i;
  for(i=0; i<n; i++) y[i]=log(fabs(x[i]))/log(2);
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
 dvec_normalize_dvec(n, y, x);
 @endcode
 @see dnorm2_dvec(), dvec_mul_dvec_dscalar()
 @else
 @brief ノルムの逆数を掛けて正規化。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 dvec_normalize_dvec(n, y, x);
 @endcode
 @see dnorm2_dvec(), dvec_mul_dvec_dscalar()
 @endif
 */
void dvec_normalize_dvec(int n, double *y, double *x)
{
  double norm=0;
  norm=dnorm2_dvec(n,x);
  dvec_mul_dvec_dscalar(n,y,x,(1.0/norm));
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
 dvec_normalize_sgn_dvec(n, y, x);
 @endcode
 @see dnorm2_dvec(), dmax_abs_dvec_index(), dvec_mul_dvec_dscalar()
 @else
 @brief 方向と符号を正規化。
 @param[in] n 正の要素数。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 dvec_normalize_sgn_dvec(n, y, x);
 @endcode
 @see dnorm2_dvec(), dmax_abs_dvec_index(), dvec_mul_dvec_dscalar()
 @endif
 */
void dvec_normalize_sgn_dvec(int n, double *y, double *x)
{
  int k;
  double a=0;
  a=dnorm2_dvec(n,x);
  a=1.0/a;
  dmax_abs_dvec_index(n,x,&k);
  if(x[k]<0) a=-a;
  dvec_mul_dvec_dscalar(n,y,x,a);
}

/**
 @if en
 @brief Remove the projection onto a unit vector.
 @param[in] n Positive element count.
 @param[in,out] y Initial data and updated result.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dvec_orthogonalize(n, y, x);
 @endcode
 @see dinnprod_dvec_dvec(), dvec_sub_scaled()
 @else
 @brief 単位ベクトル方向の射影を除去。
 @param[in] n 正の要素数。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_orthogonalize(n, y, x);
 @endcode
 @see dinnprod_dvec_dvec(), dvec_sub_scaled()
 @endif
 */
void dvec_orthogonalize(int n, double *y, double *x)
{
  double dot;
  dot=dinnprod_dvec_dvec(n,x,y);
  dvec_sub_scaled(n,y,dot,x);
}

/**
 @if en
 @brief One-norm.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return One-norm (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dnorm1_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 1 ノルム。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 1 ノルム（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dnorm1_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double dnorm1_dvec(int n, double *x)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dnorm2_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief ユークリッドノルム。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return ユークリッドノルム（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dnorm2_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double dnorm2_dvec(int n, double *x)
{
  int i;
  double value=0;
  for(i=0; i<n; i++){
    value+=x[i]*x[i];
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
 double result = dnorm_max_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 最大ノルム。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 最大ノルム（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dnorm_max_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double dnorm_max_dvec(int n, double *x)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dsum_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 要素の総和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 要素の総和（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dsum_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double dsum_dvec(int n, double *x)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `dsum_dvec(n,x)/n`.
 @code{.c}
 double result = daverage_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 算術平均（総和を n で除算）。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 算術平均（総和を n で除算）（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `dsum_dvec(n,x)/n`。
 @code{.c}
 double result = daverage_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double daverage_dvec(int n, double *x)
{
  return dsum_dvec(n,x)/n;
}

/**
 @if en
 @brief Sum of squared magnitudes.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @return Sum of squared magnitudes (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dsum_pow2_abs_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 絶対値の二乗和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @return 絶対値の二乗和（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dsum_pow2_abs_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double dsum_pow2_abs_dvec(int n, double *x)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dmax_abs_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 絶対値の最大値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 絶対値の最大値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dmax_abs_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double dmax_abs_dvec(int n, double *x)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dmin_abs_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 絶対値の最小値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 絶対値の最小値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dmin_abs_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double dmin_abs_dvec(int n, double *x)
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
 @param[out] I Index of the extremum.
 @return Maximum magnitude (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dmax_abs_dvec_index(n, x, I);
 @endcode
 @see dvec.c
 @else
 @brief 絶対値の最大値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 極値の添字。
 @return 絶対値の最大値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dmax_abs_dvec_index(n, x, I);
 @endcode
 @see dvec.c
 @endif
 */
double dmax_abs_dvec_index(int n, double *x, int *I)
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
 @param[out] I Index of the extremum.
 @return Minimum magnitude (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dmin_abs_dvec_index(n, x, I);
 @endcode
 @see dvec.c
 @else
 @brief 絶対値の最小値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[out] I 極値の添字。
 @return 絶対値の最小値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dmin_abs_dvec_index(n, x, I);
 @endcode
 @see dvec.c
 @endif
 */
double dmin_abs_dvec_index(int n, double *x, int *I)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dmax_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 最大要素。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 最大要素（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dmax_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double dmax_dvec(int n, double *x)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dmin_dvec(n, x);
 @endcode
 @see dvec.c
 @else
 @brief 最小要素。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @return 最小要素（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dmin_dvec(n, x);
 @endcode
 @see dvec.c
 @endif
 */
double dmin_dvec(int n, double *x)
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
 dvec_sqrt_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 平方根。`0 <= i < n` の各添字で `y[i]=sqrt(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_sqrt_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_sqrt_dvec(int n, double *y, double *x)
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
 dvec_exp_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 指数関数。`0 <= i < n` の各添字で `y[i]=exp(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_exp_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_exp_dvec(int n, double *y, double *x)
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
 dvec_log_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 自然対数。`0 <= i < n` の各添字で `y[i]=log(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_log_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_log_dvec(int n, double *y, double *x)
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
 dvec_log10_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 常用対数。`0 <= i < n` の各添字で `y[i]=log10(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_log10_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_log10_dvec(int n, double *y, double *x)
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
 dvec_log2_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @else
 @brief 底 2 の対数。`0 <= i < n` の各添字で `y[i]=log2(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_log2_dvec(n, y, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_log2_dvec(int n, double *y, double *x)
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
 dvec_add_dvec_dvec(n, z, x, y);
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
 dvec_add_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_add_dvec_dvec(int n, double *z, double *x, double *y)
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
 dvec_add_dvec_dscalar(n, z, x, y);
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
 dvec_add_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_add_dvec_dscalar(int n, double *z, double *x, double y)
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
 dvec_add_dscalar_dvec(n, z, x, y);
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
 dvec_add_dscalar_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_add_dscalar_dvec(int n, double *z, double x, double *y)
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
 dvec_sub_dvec_dvec(n, z, x, y);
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
 dvec_sub_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_sub_dvec_dvec(int n, double *z, double *x, double *y)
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
 dvec_sub_dvec_dscalar(n, z, x, y);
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
 dvec_sub_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_sub_dvec_dscalar(int n, double *z, double *x, double y)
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
 dvec_sub_dscalar_dvec(n, z, x, y);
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
 dvec_sub_dscalar_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_sub_dscalar_dvec(int n, double *z, double x, double *y)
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
 dvec_mul_dvec_dvec(n, z, x, y);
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
 dvec_mul_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_mul_dvec_dvec(int n, double *z, double *x, double *y)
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
 dvec_mul_dvec_dscalar(n, z, x, y);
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
 dvec_mul_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_mul_dvec_dscalar(int n, double *z, double *x, double y)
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
 dvec_mul_dscalar_dvec(n, z, x, y);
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
 dvec_mul_dscalar_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_mul_dscalar_dvec(int n, double *z, double x, double *y)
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
 dvec_div_dvec_dvec(n, z, x, y);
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
 dvec_div_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_div_dvec_dvec(int n, double *z, double *x, double *y)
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
 dvec_div_dvec_dscalar(n, z, x, y);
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
 dvec_div_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_div_dvec_dscalar(int n, double *z, double *x, double y)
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
 dvec_div_dscalar_dvec(n, z, x, y);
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
 dvec_div_dscalar_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_div_dscalar_dvec(int n, double *z, double x, double *y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=x/y[i]; }
}

////////

/**
 @if en
 @brief Raise x to the integer power n.
 @param[in] x Input x.
 @param[in] n Integer exponent.
 @return Raise x to the integer power n (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `y`.
 @code{.c}
 double result = pow_i(x, n);
 @endcode
 @see dvec.c
 @else
 @brief x の整数 n 乗。
 @param[in] x 入力 x。
 @param[in] n 整数指数。
 @return x の整数 n 乗（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `y`。
 @code{.c}
 double result = pow_i(x, n);
 @endcode
 @see dvec.c
 @endif
 */
double pow_i(double x, int n)
{
  int i;
  double y=0;
  if(n==0){ y=1; }
  else if(n>0){
    y=x;
    for(i=1 ;i<n ;i++){ y=y*x; }
  }
  else if(n<0){
    y=x;
    for(i=1; i<(-n); i++){ y=y*x; }
    y=1/y;
  }
  return y;
}

/**
 @if en
 @brief Power. For `0 <= i < n`, evaluate `z[i]=pow_i(x[i],(int)y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Writable result storage.
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow pow_i().
 @code{.c}
 dvec_pow_dvec_iscalar(n, z, x, y);
 @endcode
 @see pow_i()
 @else
 @brief べき乗。`0 <= i < n` の各添字で `z[i]=pow_i(x[i],(int)y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは pow_i() に従う。
 @code{.c}
 dvec_pow_dvec_iscalar(n, z, x, y);
 @endcode
 @see pow_i()
 @endif
 */
void dvec_pow_dvec_iscalar(int n, double *z, double *x, int y)
{
  int i;
  for(i=0; i<n; i++){ z[i]=pow_i(x[i],(int)y); }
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
 dvec_pow_dvec_dscalar(n, z, x, y);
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
 dvec_pow_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_pow_dvec_dscalar(int n, double *z, double *x, double y)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dinnprod_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @else
 @brief 内積。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 内積（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dinnprod_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @endif
 */
double dinnprod_dvec_dvec(int n, double *x, double *y)
{
  int i;
  double value=0;
  for(i=0; i<n; i++){
    value+=x[i]*y[i];
  }
  return value;
  /*
   int i;
   double a1=0,a2=0,*Z=NULL;
   Z=dvec_allocate(n);
   for(i=0; i<n; i++){
   Z[i]=x[i]*y[i];
   }
   for(i=0; i<n; i++){
   if(Z[i]<0) a2+=Z[i];
   else a1+=Z[i];
   }
   FREE(Z);
   return a1+a2;
   */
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
 double result = ddcos_abs_dvec_dvec(n, x, y);
 @endcode
 @see dnorm2_dvec(), dinnprod_dvec_dvec()
 @else
 @brief 方向余弦の絶対値。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 方向余弦の絶対値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `dcos`。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 double result = ddcos_abs_dvec_dvec(n, x, y);
 @endcode
 @see dnorm2_dvec(), dinnprod_dvec_dvec()
 @endif
 */
double ddcos_abs_dvec_dvec(int n, double *x, double *y){
  double norm_x,norm_y,dcos,dot;
  norm_x=dnorm2_dvec(n,x);
  norm_y=dnorm2_dvec(n,y);
  dot=dinnprod_dvec_dvec(n,x,y);
  dcos=fabs(dot)/(norm_x*norm_y);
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
 double result = dangle_dvec_dvec(n, x, y);
 @endcode
 @see ddcos_abs_dvec_dvec()
 @else
 @brief 角度をラジアンで計算。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 角度をラジアンで計算（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `theta`。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 double result = dangle_dvec_dvec(n, x, y);
 @endcode
 @see ddcos_abs_dvec_dvec()
 @endif
 */
double dangle_dvec_dvec(int n, double *x, double *y)
{
  double theta;
  theta=ddcos_abs_dvec_dvec(n,x,y);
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `dangle_dvec_dvec(n,x,y)*(180.0/M_PI)`.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 double result = ddeg_angle_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @else
 @brief 角度を度単位で計算。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 角度を度単位で計算（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `dangle_dvec_dvec(n,x,y)*(180.0/M_PI)`。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 double result = ddeg_angle_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @endif
 */
double ddeg_angle_dvec_dvec(int n, double *x, double *y)
{
  return dangle_dvec_dvec(n,x,y)*(180.0/M_PI);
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
 double result = dsum_abs_sub_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @else
 @brief 差の絶対値の総和。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 差の絶対値の総和（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dsum_abs_sub_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @endif
 */
double dsum_abs_sub_dvec_dvec(int n, double *x, double *y)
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `value`.
 @code{.c}
 double result = dmax_abs_sub_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @else
 @brief 差の絶対値の最大値。
 @param[in] n 正の要素数。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @return 差の絶対値の最大値（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `value`。
 @code{.c}
 double result = dmax_abs_sub_dvec_dvec(n, x, y);
 @endcode
 @see dvec.c
 @endif
 */
double dmax_abs_sub_dvec_dvec(int n, double *x, double *y)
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
 dvec_abs_sub_dvec_dvec(n, z, x, y);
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
 dvec_abs_sub_dvec_dvec(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_abs_sub_dvec_dvec(int n, double *z, double *x, double *y)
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
 dvec_abs_sub_dvec_dscalar(n, z, x, y);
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
 dvec_abs_sub_dvec_dscalar(n, z, x, y);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_abs_sub_dvec_dscalar(int n, double *z, double *x, double y)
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
 dvec_max2_dvec_dvec(n, z, x, y);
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
 dvec_max2_dvec_dvec(n, z, x, y);
 @endcode
 @see is_macros.h
 @endif
 */
void dvec_max2_dvec_dvec(int n, double *z, double *x, double *y)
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
 dvec_min2_dvec_dvec(n, z, x, y);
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
 dvec_min2_dvec_dvec(n, z, x, y);
 @endcode
 @see is_macros.h
 @endif
 */
void dvec_min2_dvec_dvec(int n, double *z, double *x, double *y)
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
 dvec_add_scaled(n, y, a, x);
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
 dvec_add_scaled(n, y, a, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_add_scaled(int n, double *y, double a, double *x)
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
 dvec_sub_scaled(n, y, a, x);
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
 dvec_sub_scaled(n, y, a, x);
 @endcode
 @see ISO C, §6.5
 @endif
 */
void dvec_sub_scaled(int n, double *y, double a, double *x)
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
 @brief Read text data into existing storage.
 @param[in] n Dimension n.
 @param[out] x Result storage for x.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 dvec_load(n, x, "%s", "data.bin");
 @endcode
 @see dvec.c
 @else
 @brief 既存領域へテキストデータを読込。
 @param[in] n 寸法 n。
 @param[out] x 結果 x の格納先。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 dvec_load(n, x, "%s", "data.bin");
 @endcode
 @see dvec.c
 @endif
 */
void dvec_load(int n, double *x, char* fmt, ...)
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
  for(i=0;i<n;i++){ if(fscanf(fid,"%lf",&x[i])!=1){ ERROR_EXIT("Error in dvec_load(), fscanf(), fname=%s\n",fname); } }
  // close
  fclose(fid);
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
 dvec_save(n, x, offset, "%s", "data.bin");
 @endcode
 @see dvec.c
 @else
 @brief テキスト形式で保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 dvec_save(n, x, offset, "%s", "data.bin");
 @endcode
 @see dvec.c
 @endif
 */
void dvec_save(int n, double *x, int offset, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp); // file name
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); } // open
  for(i=0; i<n; i++){ fprintf(fid,"%d\t%+.20e\n",i+offset,x[i]); } // write
  fclose(fid); // close
}

/**
 @if en
 @brief Write text data.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] y Input y.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 dvec_save2(n, x, y, "%s", "data.bin");
 @endcode
 @see dvec.c
 @else
 @brief テキストデータを保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] y 入力 y。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 dvec_save2(n, x, y, "%s", "data.bin");
 @endcode
 @see dvec.c
 @endif
 */
void dvec_save2(int n, double *x, double *y, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX+1];
  va_list argp;
  FILE *fid;
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp); // file name
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); } // open
  for(i=0; i<n; i++){ fprintf(fid,"%+.20e\t%+.20e\n",x[i],y[i]); } // write
  fclose(fid); // close
}

/**
 @if en
 @brief Save log2 of absolute values.
 @param[in] n Dimension n.
 @param[in] x Input x.
 @param[in] offset Input offset.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 dvec_save_log2_abs(n, x, offset, "%s", "data.bin");
 @endcode
 @see dvec_allocate(), dvec_log2_abs_dvec()
 @else
 @brief 絶対値の底 2 の対数を保存。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] offset 入力 offset。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 dvec_save_log2_abs(n, x, offset, "%s", "data.bin");
 @endcode
 @see dvec_allocate(), dvec_log2_abs_dvec()
 @endif
 */
void dvec_save_log2_abs(int n, double *x, int offset, char* fmt, ...)
{
  int i;
  char fname[FILE_NAME_LENGTH_MAX+1];
  double *value=NULL;
  va_list argp;
  FILE *fid;
  value=dvec_allocate(n);
  // file name
  va_start(argp,fmt);
  LIBIS_VFORMAT(fname,fmt,argp);
  // open
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); } // open
  // write
  for(i=0; i<n; i++){
    dvec_log2_abs_dvec(n,value,x);
    fprintf(fid,"%d\t%+.20e\n",i+offset,value[i]);
  } // write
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
 dvec_bin_save(n, x, "%s", "data.bin");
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
 dvec_bin_save(n, x, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void dvec_bin_save(int n, double *x, char* fmt, ...)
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
 @return Owned storage. Check for NULL and release with dvec_free().
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. Failure path: LIBIS_FAIL. Return expressions include `out`.
 @code{.c}
 double * result = dvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、dvec_free() で解放する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `out`。
 @code{.c}
 double * result = dvec_bin_load(n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
double *dvec_bin_load(int *n, char* fmt, ...)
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
 @param[in] name Display label.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dvec_print(n, x, name, format, digits);
 @endcode
 @see svec_allocate(), dvec_get_svec(), svec_print(), svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x 入力 x。
 @param[in] name 表示名。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_print(n, x, name, format, digits);
 @endcode
 @see svec_allocate(), dvec_get_svec(), svec_print(), svec_free()
 @endif
 */
void dvec_print(int n, double *x, char *name, char format, int digits)
{
  char **s=NULL;
  if(x==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=svec_allocate(n);
  dvec_get_svec(n,s,x,format,digits);
  svec_print(n,s,name);
  s=svec_free(n,s);
}

/** @} */

/////////////////////////////////////////////////////////////


/** @name double型のベクトルの要素に関する問合せ関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=dis_nan(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow dis_nan().
 @code{.c}
 isnan_dvec(n, y, x);
 @endcode
 @see dis_nan()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=dis_nan(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは dis_nan() に従う。
 @code{.c}
 isnan_dvec(n, y, x);
 @endcode
 @see dis_nan()
 @endif
 */
void isnan_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=dis_nan(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=dis_inf(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow dis_inf().
 @code{.c}
 isinf_dvec(n, y, x);
 @endcode
 @see dis_inf()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=dis_inf(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは dis_inf() に従う。
 @code{.c}
 isinf_dvec(n, y, x);
 @endcode
 @see dis_inf()
 @endif
 */
void isinf_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=dis_inf(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=dis_finite(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow dis_finite().
 @code{.c}
 isfinite_dvec(n, y, x);
 @endcode
 @see dis_finite()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=dis_finite(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは dis_finite() に従う。
 @code{.c}
 isfinite_dvec(n, y, x);
 @endcode
 @see dis_finite()
 @endif
 */
void isfinite_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=dis_finite(x[i]); }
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
 isnumber_dvec(n, y, x);
 @endcode
 @see isfinite_dvec()
 @else
 @brief 要素ごとの数値判定を格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 isnumber_dvec(n, y, x);
 @endcode
 @see isfinite_dvec()
 @endif
 */
void isnumber_dvec(int n, int *y, double *x)
{
  isfinite_dvec(n,y,x);
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=dis_zero(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow dis_zero().
 @code{.c}
 iszero_dvec(n, y, x);
 @endcode
 @see dis_zero()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=dis_zero(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは dis_zero() に従う。
 @code{.c}
 iszero_dvec(n, y, x);
 @endcode
 @see dis_zero()
 @endif
 */
void iszero_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=dis_zero(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=dis_positive(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow dis_positive().
 @code{.c}
 ispositive_dvec(n, y, x);
 @endcode
 @see dis_positive()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=dis_positive(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは dis_positive() に従う。
 @code{.c}
 ispositive_dvec(n, y, x);
 @endcode
 @see dis_positive()
 @endif
 */
void ispositive_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=dis_positive(x[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=dis_negative(x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow dis_negative().
 @code{.c}
 isnegative_dvec(n, y, x);
 @endcode
 @see dis_negative()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=dis_negative(x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは dis_negative() に従う。
 @code{.c}
 isnegative_dvec(n, y, x);
 @endcode
 @see dis_negative()
 @endif
 */
void isnegative_dvec(int n, int *y, double *x)
{
  int i;
  for(i=0; i<n; i++){ y[i]=dis_negative(x[i]); }
  return;
}

/** @} */


/////////////////////////////////////////////////////

/** @name 比較関数 z=cmp(x,y) */
/** @{ */

/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_dd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_dvec_dvec(n, z, x, y);
 @endcode
 @see eq_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_dd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_dd() に従う。判定値の丸めなし。
 @code{.c}
 eq_dvec_dvec(n, z, x, y);
 @endcode
 @see eq_dd()
 @endif
 */
void eq_dvec_dvec(int n, int *z, double *x, double *y){ int i; for(i=0; i<n; i++){ z[i]=eq_dd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_dd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_dvec_dvec(n, z, x, y);
 @endcode
 @see ne_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_dd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_dd() に従う。判定値の丸めなし。
 @code{.c}
 ne_dvec_dvec(n, z, x, y);
 @endcode
 @see ne_dd()
 @endif
 */
void ne_dvec_dvec(int n, int *z, double *x, double *y){ int i; for(i=0; i<n; i++){ z[i]=ne_dd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_dd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_dvec_dvec(n, z, x, y);
 @endcode
 @see gt_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_dd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_dd() に従う。判定値の丸めなし。
 @code{.c}
 gt_dvec_dvec(n, z, x, y);
 @endcode
 @see gt_dd()
 @endif
 */
void gt_dvec_dvec(int n, int *z, double *x, double *y){ int i; for(i=0; i<n; i++){ z[i]=gt_dd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_dd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_dvec_dvec(n, z, x, y);
 @endcode
 @see ge_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_dd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_dd() に従う。判定値の丸めなし。
 @code{.c}
 ge_dvec_dvec(n, z, x, y);
 @endcode
 @see ge_dd()
 @endif
 */
void ge_dvec_dvec(int n, int *z, double *x, double *y){ int i; for(i=0; i<n; i++){ z[i]=ge_dd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_dd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_dvec_dvec(n, z, x, y);
 @endcode
 @see lt_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_dd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_dd() に従う。判定値の丸めなし。
 @code{.c}
 lt_dvec_dvec(n, z, x, y);
 @endcode
 @see lt_dd()
 @endif
 */
void lt_dvec_dvec(int n, int *z, double *x, double *y){ int i; for(i=0; i<n; i++){ z[i]=lt_dd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_dd(x[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_dvec_dvec(n, z, x, y);
 @endcode
 @see le_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_dd(x[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_dd() に従う。判定値の丸めなし。
 @code{.c}
 le_dvec_dvec(n, z, x, y);
 @endcode
 @see le_dd()
 @endif
 */
void le_dvec_dvec(int n, int *z, double *x, double *y){ int i; for(i=0; i<n; i++){ z[i]=le_dd(x[i],y[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_dd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 eq_dvec_dscalar(n, z, x, y);
 @endcode
 @see eq_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_dd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_dd() に従う。判定値の丸めなし。
 @code{.c}
 eq_dvec_dscalar(n, z, x, y);
 @endcode
 @see eq_dd()
 @endif
 */
void eq_dvec_dscalar(int n, int *z, double *x, double y){ int i; for(i=0; i<n; i++){ z[i]=eq_dd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_dd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ne_dvec_dscalar(n, z, x, y);
 @endcode
 @see ne_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_dd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_dd() に従う。判定値の丸めなし。
 @code{.c}
 ne_dvec_dscalar(n, z, x, y);
 @endcode
 @see ne_dd()
 @endif
 */
void ne_dvec_dscalar(int n, int *z, double *x, double y){ int i; for(i=0; i<n; i++){ z[i]=ne_dd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_dd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 gt_dvec_dscalar(n, z, x, y);
 @endcode
 @see gt_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_dd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_dd() に従う。判定値の丸めなし。
 @code{.c}
 gt_dvec_dscalar(n, z, x, y);
 @endcode
 @see gt_dd()
 @endif
 */
void gt_dvec_dscalar(int n, int *z, double *x, double y){ int i; for(i=0; i<n; i++){ z[i]=gt_dd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_dd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 ge_dvec_dscalar(n, z, x, y);
 @endcode
 @see ge_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_dd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_dd() に従う。判定値の丸めなし。
 @code{.c}
 ge_dvec_dscalar(n, z, x, y);
 @endcode
 @see ge_dd()
 @endif
 */
void ge_dvec_dscalar(int n, int *z, double *x, double y){ int i; for(i=0; i<n; i++){ z[i]=ge_dd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_dd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 lt_dvec_dscalar(n, z, x, y);
 @endcode
 @see lt_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_dd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_dd() に従う。判定値の丸めなし。
 @code{.c}
 lt_dvec_dscalar(n, z, x, y);
 @endcode
 @see lt_dd()
 @endif
 */
void lt_dvec_dscalar(int n, int *z, double *x, double y){ int i; for(i=0; i<n; i++){ z[i]=lt_dd(x[i],y); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_dd(x[i],y)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x Input array indexed in the expression.
 @param[in] y Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_dd() defines comparison and NaN handling. The mask is exact.
 @code{.c}
 le_dvec_dscalar(n, z, x, y);
 @endcode
 @see le_dd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_dd(x[i],y)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_dd() に従う。判定値の丸めなし。
 @code{.c}
 le_dvec_dscalar(n, z, x, y);
 @endcode
 @see le_dd()
 @endif
 */
void le_dvec_dscalar(int n, int *z, double *x, double y){ int i; for(i=0; i<n; i++){ z[i]=le_dd(x[i],y); }}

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
