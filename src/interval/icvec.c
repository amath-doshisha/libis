/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include"is_strings.h"
#include"is_svec.h"
#include"is_zvec.h"
#include"is_cmulti.h"
#include"is_rvec.h"
#include"is_cvec.h"
#include"is_cmat.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_irvec.h"
#include"is_icvec.h"
#include"is_func.h"

/**
 @file  icvec.c
 @brief 多倍長精度実数型cmultiの機械区間演算のベクトルに関する関数の定義.
 @details スカラーに関しては @ref icmulti.c を参照のこと.
          ベクトルに関しては @ref icvec.c を参照のこと.
          行列に関しては @ref icmat.c を参照のこと.
 */

#define RA(X,P)    ((X)=rallocate_prec(P))
#define RF(X)      ((X)=rmfree(X))
#define CA(X,P)    ((X)=callocate_prec(P))
#define CA2p(X,P0,P1) ((X)=callocate_prec(MAX2(P0,P1)))
#define CF(X)      ((X)=cmfree(X))
#define CVA(X,N,P) { X=cvec_allocate_prec(N,P); }
#define CVF(X,N)   { X=cvec_free(N,X); }
#define RVA(X,Y,N) { X=rvec_allocate_prec(N,rvec_get_prec_max(N,Y)); }
#define RVF(X,N)   { X=rvec_free(N,X); }

/** @name icmulti型ベクトルの値の設定に関する関数 */
/** @{ */


/**
 @if en
 @brief For `0 <= i < n`, evaluate `icset_s(y0[i],y1[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_s().
 @code{.c}
 icvec_set_svec(n, y0, y1, x);
 @endcode
 @see icset_s()
 @else
 @brief `0 <= i < n` の各添字で `icset_s(y0[i],y1[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_s() に従う。
 @code{.c}
 icvec_set_svec(n, y0, y1, x);
 @endcode
 @see icset_s()
 @endif
 */
void icvec_set_svec(int n, cmulti **y0, cmulti **y1, char **x)
{
  int i;
  for(i=0; i<n; i++){ icset_s(y0[i],y1[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icset_d(y0[i],y1[i],x[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_d().
 @code{.c}
 icvec_set_ivec(n, y0, y1, x);
 @endcode
 @see icset_d()
 @else
 @brief `0 <= i < n` の各添字で `icset_d(y0[i],y1[i],x[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_d() に従う。
 @code{.c}
 icvec_set_ivec(n, y0, y1, x);
 @endcode
 @see icset_d()
 @endif
 */
void icvec_set_ivec(int n, cmulti **y0, cmulti **y1, int *x)
{
  int i;
  for(i=0; i<n; i++){ icset_d(y0[i],y1[i],x[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icset_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_c().
 @code{.c}
 icvec_set_cvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_c()
 @else
 @brief `0 <= i < n` の各添字で `icset_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_c() に従う。
 @code{.c}
 icvec_set_cvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_c()
 @endif
 */
void icvec_set_cvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icset_c(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icset_d(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_d().
 @code{.c}
 icvec_set_dvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_d()
 @else
 @brief `0 <= i < n` の各添字で `icset_d(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_d() に従う。
 @code{.c}
 icvec_set_dvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_d()
 @endif
 */
void icvec_set_dvec(int n, cmulti **y0, cmulti **y1, double *x0, double *x1)
{
  int i;
  for(i=0; i<n; i++){ icset_d(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icset_z(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_z().
 @code{.c}
 icvec_set_zvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_z()
 @else
 @brief `0 <= i < n` の各添字で `icset_z(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_z() に従う。
 @code{.c}
 icvec_set_zvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_z()
 @endif
 */
void icvec_set_zvec(int n, cmulti **y0, cmulti **y1, dcomplex *x0, dcomplex *x1)
{
  int i;
  for(i=0; i<n; i++){ icset_z(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icset_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_r().
 @code{.c}
 icvec_set_rvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_r()
 @else
 @brief `0 <= i < n` の各添字で `icset_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_r() に従う。
 @code{.c}
 icvec_set_rvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_r()
 @endif
 */
void icvec_set_rvec(int n, cmulti **y0, cmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icset_r(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irmid_r(y[i],C_R(x0[i]),C_R(x1[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmid_r().
 @code{.c}
 rvec_set_icvec(n, y, x0, x1);
 @endcode
 @see irmid_r()
 @else
 @brief `0 <= i < n` の各添字で `irmid_r(y[i],C_R(x0[i]),C_R(x1[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmid_r() に従う。
 @code{.c}
 rvec_set_icvec(n, y, x0, x1);
 @endcode
 @see irmid_r()
 @endif
 */
void rvec_set_icvec(int n, rmulti **y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irmid_r(y[i],C_R(x0[i]),C_R(x1[i])); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icmid_c(y[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmid_c().
 @code{.c}
 cvec_set_icvec(n, y, x0, x1);
 @endcode
 @see icmid_c()
 @else
 @brief `0 <= i < n` の各添字で `icmid_c(y[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmid_c() に従う。
 @code{.c}
 cvec_set_icvec(n, y, x0, x1);
 @endcode
 @see icmid_c()
 @endif
 */
void cvec_set_icvec(int n, cmulti **y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icmid_c(y[i],x0[i],x1[i]); }
}


/**
 @if en
 @brief For `0 <= i < n`, evaluate `icset_dz(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_dz().
 @code{.c}
 icvec_set_dvec_zvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_dz()
 @else
 @brief `0 <= i < n` の各添字で `icset_dz(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_dz() に従う。
 @code{.c}
 icvec_set_dvec_zvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_dz()
 @endif
 */
void icvec_set_dvec_zvec(int n, cmulti **y0, cmulti **y1, double *x0, dcomplex *x1)
{
  int i;
  for(i=0; i<n; i++){ icset_dz(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icset_zd(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_zd().
 @code{.c}
 icvec_set_zvec_dvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_zd()
 @else
 @brief `0 <= i < n` の各添字で `icset_zd(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_zd() に従う。
 @code{.c}
 icvec_set_zvec_dvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_zd()
 @endif
 */
void icvec_set_zvec_dvec(int n, cmulti **y0, cmulti **y1, dcomplex *x0, double *x1)
{
  int i;
  for(i=0; i<n; i++){ icset_zd(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icset_cr(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_cr().
 @code{.c}
 icvec_set_cvec_rvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_cr()
 @else
 @brief `0 <= i < n` の各添字で `icset_cr(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_cr() に従う。
 @code{.c}
 icvec_set_cvec_rvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_cr()
 @endif
 */
void icvec_set_cvec_rvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icset_cr(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icset_rc(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_rc().
 @code{.c}
 icvec_set_rvec_cvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_rc()
 @else
 @brief `0 <= i < n` の各添字で `icset_rc(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_rc() に従う。
 @code{.c}
 icvec_set_rvec_cvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_rc()
 @endif
 */
void icvec_set_rvec_cvec(int n, cmulti **y0, cmulti **y1, rmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icset_rc(y0[i],y1[i],x0[i],x1[i]); }
}

// y=x
/**
 @if en
 @brief Convert and assign entries.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 dvec_set_icvec(n, y, x0, x1);
 @endcode
 @see cget_z()
 @else
 @brief 各要素を変換して格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 dvec_set_icvec(n, y, x0, x1);
 @endcode
 @see cget_z()
 @endif
 */
void dvec_set_icvec(int n, double *y, cmulti **x0, cmulti **x1)
{
  dcomplex z0,z1;
  int i;
  for(i=0; i<n; i++){
    z0=cget_z(x0[i]);
    z1=cget_z(x1[i]);
    Z_ADD(z0,z1);
    Z_SCALE(z0,0.5);
    y[i]=Z_R(z0);
  }
}

// y=x
/**
 @if en
 @brief Convert and assign entries.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 zvec_set_icvec(n, y, x0, x1);
 @endcode
 @see cget_z()
 @else
 @brief 各要素を変換して格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 zvec_set_icvec(n, y, x0, x1);
 @endcode
 @see cget_z()
 @endif
 */
void zvec_set_icvec(int n, dcomplex *y, cmulti **x0, cmulti **x1)
{
  dcomplex z0,z1;
  int i;
  for(i=0; i<n; i++){
    z0=cget_z(x0[i]);
    z1=cget_z(x1[i]);
    Z_ADD(z0,z1);
    Z_SCALE(z0,0.5);
    y[i]=z0;
  }
}

//////////////////////////////////////////////////////////////////////

/** @} */
/** @name icmulti型ベクトルの入出力に関する関数 */
/** @{ */

/**
 @if en
 @brief Print formatted entries.
 @param[in] n Dimension n.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @param[in] name Display label.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icvec_print(n, x0, x1, name, format, digits);
 @endcode
 @see svec_allocate(), icvec_get_svec(), svec_print(), svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @param[in] name 表示名。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icvec_print(n, x0, x1, name, format, digits);
 @endcode
 @see svec_allocate(), icvec_get_svec(), svec_print(), svec_free()
 @endif
 */
void icvec_print(int n, cmulti **x0, cmulti **x1, char *name, char format, int digits)
{
  char **s=NULL;
  if(x0==NULL || x1==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=svec_allocate(n);
  icvec_get_svec(n,s,x0,x1,format,digits);
  svec_print(n,s,name);
  s=svec_free(n,s);
}

/** @} */
/** @name icmulti型ベクトルの型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief Convert entries to integers.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icvec_get_ivec(n, y, x0, x1);
 @endcode
 @see cget_z()
 @else
 @brief 各要素を整数に変換。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icvec_get_ivec(n, y, x0, x1);
 @endcode
 @see cget_z()
 @endif
 */
void icvec_get_ivec(int n, int *y, cmulti **x0, cmulti **x1)
{
  dcomplex z0,z1;
  int i;
  for(i=0; i<n; i++){
    z0=cget_z(x0[i]);
    z1=cget_z(x1[i]);
    Z_ADD(z0,z1);
    Z_SCALE(z0,0.5);
    y[i]=Z_R(z0);
  }
}

/**
 @if en
 @brief Convert entries to double complex.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icvec_get_zvec(n, y, x0, x1);
 @endcode
 @see cget_z()
 @else
 @brief 各要素を倍精度複素数に変換。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icvec_get_zvec(n, y, x0, x1);
 @endcode
 @see cget_z()
 @endif
 */
void icvec_get_zvec(int n, dcomplex *y, cmulti **x0, cmulti **x1)
{
  dcomplex z0,z1;
  int i;
  for(i=0; i<n; i++){
    z0=cget_z(x0[i]);
    z1=cget_z(x1[i]);
    Z_ADD(z0,z1);
    Z_SCALE(z0,0.5);
    y[i]=z0;
  }
}

/**
 @if en
 @brief Format entries as strings.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 icvec_get_svec(n, y, x0, x1, format, digits);
 @endcode
 @see cvec_get_prec_max(), icmr(), char_renew()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 icvec_get_svec(n, y, x0, x1, format, digits);
 @endcode
 @see cvec_get_prec_max(), icmr(), char_renew()
 @endif
 */
void icvec_get_svec(int n, char **y, cmulti **x0, cmulti **x1, char format, int digits)
{
  cmulti *mid=NULL,*rad=NULL;
  char f[1024],buf[1<<13];
  int i,p0,p1;
//  if(format=='e'){ sprintf(f,"[%%+.%dR%c%%+.%dR%ci, %%+.%dR%c%%+.%dR%ci]",digits,format,digits,format,digits,format,digits,format); }
//  else           { sprintf(f,"[%%-.%dR%c%%+.%dR%ci, %%-.%dR%c%%+.%dR%ci]",digits,format,digits,format,digits,format,digits,format); }
  if(format=='e'){ LIBIS_FORMAT(f,"(%%+.%dRe|%%.1Re, %%+.%dRe|%%.1Re)",digits,digits); }
  else           { LIBIS_FORMAT(f,"[%%-.%dR%c%%+.%dR%ci, %%-.%dR%c%%+.%dR%ci]",digits,format,digits,format,digits,format,digits,format); }
  if(format=='e'){
    p0=cvec_get_prec_max(n, x0);
    p1=cvec_get_prec_max(n, x1);
    CA2p(mid,p0,p1); CA2p(rad,p0,p1);
    for(i=0; i<n; i++){
      icmr(mid,rad,x0[i],x1[i]);
      LIBIS_MPFR_FORMAT(buf,f,C_R(mid),C_R(rad),C_I(mid),C_I(rad));
      y[i]=char_renew(y[i],buf,NULL);
    }
    CF(mid); CF(rad);
  }else{
    for(i=0; i<n; i++){
      LIBIS_MPFR_FORMAT(buf,f,C_R(x0[i]),C_I(x0[i]),C_R(x1[i]),C_I(x1[i]));
      y[i]=char_renew(y[i],buf,NULL);
    }
  }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icmid_c(y[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmid_c().
 @code{.c}
 icvec_get_cvec(n, y, x0, x1);
 @endcode
 @see icmid_c()
 @else
 @brief `0 <= i < n` の各添字で `icmid_c(y[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmid_c() に従う。
 @code{.c}
 icvec_get_cvec(n, y, x0, x1);
 @endcode
 @see icmid_c()
 @endif
 */
void icvec_get_cvec(int n, cmulti **y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icmid_c(y[i],x0[i],x1[i]); }
}


/** @} */
/** @name icmulti型ベクトルに関する関数子 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `icset_cr(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_cr().
 @code{.c}
 icvec_copy_crvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_cr()
 @else
 @brief コピー。`0 <= i < n` の各添字で `icset_cr(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_cr() に従う。
 @code{.c}
 icvec_copy_crvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_cr()
 @endif
 */
void icvec_copy_crvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icset_cr(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `icset_rc(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_rc().
 @code{.c}
 icvec_copy_rcvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_rc()
 @else
 @brief コピー。`0 <= i < n` の各添字で `icset_rc(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_rc() に従う。
 @code{.c}
 icvec_copy_rcvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_rc()
 @endif
 */
void icvec_copy_rcvec(int n, cmulti **y0, cmulti **y1, rmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icset_rc(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `icset_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_c().
 @code{.c}
 icvec_copy_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_c()
 @else
 @brief コピー。`0 <= i < n` の各添字で `icset_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_c() に従う。
 @code{.c}
 icvec_copy_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_c()
 @endif
 */
void icvec_copy_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icset_c(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `icset_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_r().
 @code{.c}
 icvec_copy_irvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_r()
 @else
 @brief コピー。`0 <= i < n` の各添字で `icset_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_r() に従う。
 @code{.c}
 icvec_copy_irvec(n, y0, y1, x0, x1);
 @endcode
 @see icset_r()
 @endif
 */
void icvec_copy_irvec(int n, cmulti **y0, cmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icset_r(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icset_rrrr(y0[i],y1[i],x0_r[i],x0_i[i],x1_r[i],x1_i[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0_r Input array indexed in the expression.
 @param[in] x0_i Input array indexed in the expression.
 @param[in] x1_r Input array indexed in the expression.
 @param[in] x1_i Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icset_rrrr().
 @code{.c}
 icvec_set_rvec_rvec(n, y0, y1, x0_r, x0_i, x1_r, x1_i);
 @endcode
 @see icset_rrrr()
 @else
 @brief `0 <= i < n` の各添字で `icset_rrrr(y0[i],y1[i],x0_r[i],x0_i[i],x1_r[i],x1_i[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0_r 式中の添字で参照する入力配列。
 @param[in] x0_i 式中の添字で参照する入力配列。
 @param[in] x1_r 式中の添字で参照する入力配列。
 @param[in] x1_i 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icset_rrrr() に従う。
 @code{.c}
 icvec_set_rvec_rvec(n, y0, y1, x0_r, x0_i, x1_r, x1_i);
 @endcode
 @see icset_rrrr()
 @endif
 */
void icvec_set_rvec_rvec(int n, cmulti **y0, cmulti **y1, rmulti **x0_r, rmulti **x0_i, rmulti **x1_r, rmulti **x1_i)
{
  int i;
  for(i=0; i<n; i++){ icset_rrrr(y0[i],y1[i],x0_r[i],x0_i[i],x1_r[i],x1_i[i]); }
}

/**
 @if en
 @brief Compute midpoints and radii.
 @param[in] n Dimension n.
 @param[out] xc Result storage for xc.
 @param[out] xr Result storage for xr.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Rounding: get_round_mode(), MPFR_RNDU. No return value.
 @code{.c}
 icvec_mid_rad_icvec(n, xc, xr, x0, x1);
 @endcode
 @see get_round_mode(), set_round_mode(), cvec_sub_cvec_cvec(), cvec_mul_cvec_dscalar(), cvec_add_cvec_cvec()
 @else
 @brief 区間の中点と半径を計算。
 @param[in] n 寸法 n。
 @param[out] xc 結果 xc の格納先。
 @param[out] xr 結果 xr の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 丸めは get_round_mode(), MPFR_RNDU。 戻り値なし。
 @code{.c}
 icvec_mid_rad_icvec(n, xc, xr, x0, x1);
 @endcode
 @see get_round_mode(), set_round_mode(), cvec_sub_cvec_cvec(), cvec_mul_cvec_dscalar(), cvec_add_cvec_cvec()
 @endif
 */
void icvec_mid_rad_icvec(int n, cmulti **xc, cmulti **xr, cmulti **x0, cmulti **x1)
{
  mpfr_rnd_t mode;
  mode=get_round_mode();
  set_round_mode(MPFR_RNDU);  // up
  cvec_sub_cvec_cvec(n,xc,x1,x0);    // xc=x1-x0
  cvec_mul_cvec_dscalar(n,xc,xc,0.5); // xc=(x1-x0)/2
  cvec_add_cvec_cvec(n,xc,xc,x0);    // xc=(x1-x0)/2+x0
  cvec_sub_cvec_cvec(n,xr,xc,x0);    // xr=xc-x0
  set_round_mode(mode);       // back
}


/**
 @if en
 @brief Real part. For `0 <= i < n`, evaluate `irset_r(y0[i],y1[i],C_R(x0[i]),C_R(x1[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irset_r().
 @code{.c}
 irvec_real_icvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_r()
 @else
 @brief 実部。`0 <= i < n` の各添字で `irset_r(y0[i],y1[i],C_R(x0[i]),C_R(x1[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irset_r() に従う。
 @code{.c}
 irvec_real_icvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_r()
 @endif
 */
void irvec_real_icvec(int n, rmulti **y0, rmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irset_r(y0[i],y1[i],C_R(x0[i]),C_R(x1[i])); }
}

/**
 @if en
 @brief Imaginary part. For `0 <= i < n`, evaluate `irset_r(y0[i],y1[i],C_I(x0[i]),C_I(x1[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irset_r().
 @code{.c}
 irvec_imag_icvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_r()
 @else
 @brief 虚部。`0 <= i < n` の各添字で `irset_r(y0[i],y1[i],C_I(x0[i]),C_I(x1[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irset_r() に従う。
 @code{.c}
 irvec_imag_icvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_r()
 @endif
 */
void irvec_imag_icvec(int n, rmulti **y0, rmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irset_r(y0[i],y1[i],C_I(x0[i]),C_I(x1[i])); }
}

/**
 @if en
 @brief Complex conjugation. For `0 <= i < n`, evaluate `icconj_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icconj_c().
 @code{.c}
 icvec_conj_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icconj_c()
 @else
 @brief 複素共役。`0 <= i < n` の各添字で `icconj_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icconj_c() に従う。
 @code{.c}
 icvec_conj_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icconj_c()
 @endif
 */
void icvec_conj_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icconj_c(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icintfloor_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icintfloor_c().
 @warning The scalar operation writes only the real component.
 @code{.c}
 icvec_intfloor_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icintfloor_c()
 @else
 @brief `0 <= i < n` の各添字で `icintfloor_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icintfloor_c() に従う。
 @warning 現行のスカラー演算は実部だけを更新する。
 @code{.c}
 icvec_intfloor_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icintfloor_c()
 @endif
 */
void icvec_intfloor_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1){ int i; for(i=0; i<n; i++){ icintfloor_c(y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `icintceil_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icintceil_c().
 @warning The scalar operation writes only the real component.
 @code{.c}
 icvec_intceil_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icintceil_c()
 @else
 @brief `0 <= i < n` の各添字で `icintceil_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icintceil_c() に従う。
 @warning 現行のスカラー演算は実部だけを更新する。
 @code{.c}
 icvec_intceil_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icintceil_c()
 @endif
 */
void icvec_intceil_icvec (int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1){ int i; for(i=0; i<n; i++){ icintceil_c (y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `icintround_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icintround_c().
 @warning The scalar operation writes only the real component.
 @code{.c}
 icvec_intround_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icintround_c()
 @else
 @brief `0 <= i < n` の各添字で `icintround_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icintround_c() に従う。
 @warning 現行のスカラー演算は実部だけを更新する。
 @code{.c}
 icvec_intround_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icintround_c()
 @endif
 */
void icvec_intround_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1){ int i; for(i=0; i<n; i++){ icintround_c(y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `icinttrunc_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icinttrunc_c().
 @warning The scalar operation writes only the real component.
 @code{.c}
 icvec_inttrunc_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icinttrunc_c()
 @else
 @brief `0 <= i < n` の各添字で `icinttrunc_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icinttrunc_c() に従う。
 @warning 現行のスカラー演算は実部だけを更新する。
 @code{.c}
 icvec_inttrunc_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icinttrunc_c()
 @endif
 */
void icvec_inttrunc_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1){ int i; for(i=0; i<n; i++){ icinttrunc_c(y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `ictrunc10_c(y0[i],y1[i],x0[i],x1[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ictrunc10_c().
 @warning The scalar operation writes only the real component.
 @code{.c}
 icvec_trunc10_icvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see ictrunc10_c()
 @else
 @brief `0 <= i < n` の各添字で `ictrunc10_c(y0[i],y1[i],x0[i],x1[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ictrunc10_c() に従う。
 @warning 現行のスカラー演算は実部だけを更新する。
 @code{.c}
 icvec_trunc10_icvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see ictrunc10_c()
 @endif
 */
void icvec_trunc10_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1, int digits){ int i; for(i=0; i<n; i++){ ictrunc10_c(y0[i],y1[i],x0[i],x1[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `ictrunc2_c(y0[i],y1[i],x0[i],x1[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ictrunc2_c().
 @warning The scalar operation writes only the real component.
 @code{.c}
 icvec_trunc2_icvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see ictrunc2_c()
 @else
 @brief `0 <= i < n` の各添字で `ictrunc2_c(y0[i],y1[i],x0[i],x1[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ictrunc2_c() に従う。
 @warning 現行のスカラー演算は実部だけを更新する。
 @code{.c}
 icvec_trunc2_icvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see ictrunc2_c()
 @endif
 */
void icvec_trunc2_icvec (int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1, int digits){ int i; for(i=0; i<n; i++){ ictrunc2_c (y0[i],y1[i],x0[i],x1[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `ictrunc10_c(y0[i],y1[i],x0[i],x1[i],digits[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] digits Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ictrunc10_c().
 @warning The scalar operation writes only the real component.
 @code{.c}
 icvec_trunc10_icvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see ictrunc10_c()
 @else
 @brief `0 <= i < n` の各添字で `ictrunc10_c(y0[i],y1[i],x0[i],x1[i],digits[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] digits 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ictrunc10_c() に従う。
 @warning 現行のスカラー演算は実部だけを更新する。
 @code{.c}
 icvec_trunc10_icvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see ictrunc10_c()
 @endif
 */
void icvec_trunc10_icvec_dvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1, double *digits){ int i; for(i=0; i<n; i++){ ictrunc10_c(y0[i],y1[i],x0[i],x1[i],digits[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `ictrunc2_c(y0[i],y1[i],x0[i],x1[i],digits[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] digits Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow ictrunc2_c().
 @warning The scalar operation writes only the real component.
 @code{.c}
 icvec_trunc2_icvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see ictrunc2_c()
 @else
 @brief `0 <= i < n` の各添字で `ictrunc2_c(y0[i],y1[i],x0[i],x1[i],digits[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] digits 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは ictrunc2_c() に従う。
 @warning 現行のスカラー演算は実部だけを更新する。
 @code{.c}
 icvec_trunc2_icvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see ictrunc2_c()
 @endif
 */
void icvec_trunc2_icvec_dvec (int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1, double *digits){ int i; for(i=0; i<n; i++){ ictrunc2_c (y0[i],y1[i],x0[i],x1[i],digits[i]); }}

/**
 @if en
 @brief Negation. For `0 <= i < n`, evaluate `icneg_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icneg_c().
 @code{.c}
 icvec_neg_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icneg_c()
 @else
 @brief 符号反転。`0 <= i < n` の各添字で `icneg_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icneg_c() に従う。
 @code{.c}
 icvec_neg_icvec(n, y0, y1, x0, x1);
 @endcode
 @see icneg_c()
 @endif
 */
void icvec_neg_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icneg_c(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icpm(y0[i],y1[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icpm().
 @code{.c}
 icvec_pm_icvec(n, y0, y1, x);
 @endcode
 @see icpm()
 @else
 @brief `0 <= i < n` の各添字で `icpm(y0[i],y1[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icpm() に従う。
 @code{.c}
 icvec_pm_icvec(n, y0, y1, x);
 @endcode
 @see icpm()
 @endif
 */
void icvec_pm_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ icpm(y0[i],y1[i],x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_pm_cc(z0[i],z1[i],x0[i],x1[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_pm_cc().
 @code{.c}
 icvec_add_pm_cvec(n, z0, z1, x0, x1, y);
 @endcode
 @see icadd_pm_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_pm_cc(z0[i],z1[i],x0[i],x1[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_pm_cc() に従う。
 @code{.c}
 icvec_add_pm_cvec(n, z0, z1, x0, x1, y);
 @endcode
 @see icadd_pm_cc()
 @endif
 */
void icvec_add_pm_cvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ icadd_pm_cc(z0[i],z1[i],x0[i],x1[i],y[i]); }
}


/**
 @if en
 @brief Radius. For `0 <= i < n`, evaluate `icrad_c(rad[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] rad Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icrad_c().
 @code{.c}
 cvec_rad_icvec(n, rad, x0, x1);
 @endcode
 @see icrad_c()
 @else
 @brief 半径。`0 <= i < n` の各添字で `icrad_c(rad[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] rad 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icrad_c() に従う。
 @code{.c}
 cvec_rad_icvec(n, rad, x0, x1);
 @endcode
 @see icrad_c()
 @endif
 */
void cvec_rad_icvec(int n, cmulti **rad, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icrad_c(rad[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Midpoint. For `0 <= i < n`, evaluate `icmid_c(mid[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] mid Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmid_c().
 @code{.c}
 cvec_mid_icvec(n, mid, x0, x1);
 @endcode
 @see icmid_c()
 @else
 @brief 中点。`0 <= i < n` の各添字で `icmid_c(mid[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] mid 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmid_c() に従う。
 @code{.c}
 cvec_mid_icvec(n, mid, x0, x1);
 @endcode
 @see icmid_c()
 @endif
 */
void cvec_mid_icvec(int n, cmulti **mid, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icmid_c(mid[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irmag_c(mag[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] mag Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmag_c().
 @code{.c}
 rvec_mag_icvec(n, mag, x0, x1);
 @endcode
 @see irmag_c()
 @else
 @brief `0 <= i < n` の各添字で `irmag_c(mag[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] mag 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmag_c() に従う。
 @code{.c}
 rvec_mag_icvec(n, mag, x0, x1);
 @endcode
 @see irmag_c()
 @endif
 */
void rvec_mag_icvec(int n, rmulti **mag, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irmag_c(mag[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irmig_c(mig[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] mig Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmig_c().
 @code{.c}
 rvec_mig_icvec(n, mig, x0, x1);
 @endcode
 @see irmig_c()
 @else
 @brief `0 <= i < n` の各添字で `irmig_c(mig[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] mig 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmig_c() に従う。
 @code{.c}
 rvec_mig_icvec(n, mig, x0, x1);
 @endcode
 @see irmig_c()
 @endif
 */
void rvec_mig_icvec(int n, rmulti **mig, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irmig_c(mig[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Midpoint and radius. For `0 <= i < n`, evaluate `icmr(mid[i],rad[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] mid Writable result storage.
 @param[out] rad Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmr().
 @code{.c}
 icvec_mr_icvec(n, mid, rad, x0, x1);
 @endcode
 @see icmr()
 @else
 @brief 中点と半径。`0 <= i < n` の各添字で `icmr(mid[i],rad[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] mid 書き込み可能な結果格納先。
 @param[out] rad 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmr() に従う。
 @code{.c}
 icvec_mr_icvec(n, mid, rad, x0, x1);
 @endcode
 @see icmr()
 @endif
 */
void icvec_mr_icvec(int n, cmulti **mid, cmulti **rad, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ icmr(mid[i],rad[i],x0[i],x1[i]); }
}


///////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=icget_prec(x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icget_prec().
 @code{.c}
 icvec_get_prec(n, p, x0, x1);
 @endcode
 @see icget_prec()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=icget_prec(x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icget_prec() に従う。
 @code{.c}
 icvec_get_prec(n, p, x0, x1);
 @endcode
 @see icget_prec()
 @endif
 */
void icvec_get_prec(int n, int *p, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ p[i]=icget_prec(x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=icget_sgn(x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icget_sgn().
 @code{.c}
 icvec_get_sgn(n, p, x0, x1);
 @endcode
 @see icget_sgn()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=icget_sgn(x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icget_sgn() に従う。
 @code{.c}
 icvec_get_sgn(n, p, x0, x1);
 @endcode
 @see icget_sgn()
 @endif
 */
void icvec_get_sgn(int n, int *p, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ p[i]=icget_sgn(x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=icget_exp(x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icget_exp().
 @code{.c}
 icvec_get_exp(n, p, x0, x1);
 @endcode
 @see icget_exp()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=icget_exp(x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icget_exp() に従う。
 @code{.c}
 icvec_get_exp(n, p, x0, x1);
 @endcode
 @see icget_exp()
 @endif
 */
void icvec_get_exp(int n, int *p, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ p[i]=icget_exp(x0[i],x1[i]); }
}


///////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=icis_nan(x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icis_nan().
 @code{.c}
 isnan_icvec(n, y, x0, x1);
 @endcode
 @see icis_nan()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=icis_nan(x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icis_nan() に従う。
 @code{.c}
 isnan_icvec(n, y, x0, x1);
 @endcode
 @see icis_nan()
 @endif
 */
void isnan_icvec(int n, int *y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=icis_nan(x0[i],x1[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=icis_inf(x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icis_inf().
 @code{.c}
 isinf_icvec(n, y, x0, x1);
 @endcode
 @see icis_inf()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=icis_inf(x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icis_inf() に従う。
 @code{.c}
 isinf_icvec(n, y, x0, x1);
 @endcode
 @see icis_inf()
 @endif
 */
void isinf_icvec(int n, int *y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=icis_inf(x0[i],x1[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=icis_number(x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icis_number().
 @code{.c}
 isfinite_icvec(n, y, x0, x1);
 @endcode
 @see icis_number()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=icis_number(x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icis_number() に従う。
 @code{.c}
 isfinite_icvec(n, y, x0, x1);
 @endcode
 @see icis_number()
 @endif
 */
void isfinite_icvec(int n, int *y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=icis_number(x0[i],x1[i]); }
  return;
}



////////////////////////////////////////////////

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_cc().
 @code{.c}
 icvec_add_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_cc() に従う。
 @code{.c}
 icvec_add_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cc()
 @endif
 */
void icvec_add_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_cr().
 @code{.c}
 icvec_add_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_cr() に従う。
 @code{.c}
 icvec_add_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cr()
 @endif
 */
void icvec_add_icvec_irvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_rc().
 @code{.c}
 icvec_add_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_rc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_rc() に従う。
 @code{.c}
 icvec_add_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_rc()
 @endif
 */
void icvec_add_irvec_icvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_cz().
 @code{.c}
 icvec_add_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_cz() に従う。
 @code{.c}
 icvec_add_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cz()
 @endif
 */
void icvec_add_icvec_izvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_zc().
 @code{.c}
 icvec_add_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_zc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_zc() に従う。
 @code{.c}
 icvec_add_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_zc()
 @endif
 */
void icvec_add_izvec_icvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_cd().
 @code{.c}
 icvec_add_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_cd() に従う。
 @code{.c}
 icvec_add_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cd()
 @endif
 */
void icvec_add_icvec_idvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_dc().
 @code{.c}
 icvec_add_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_dc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_dc() に従う。
 @code{.c}
 icvec_add_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_dc()
 @endif
 */
void icvec_add_idvec_icvec(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_rz().
 @code{.c}
 icvec_add_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_rz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_rz() に従う。
 @code{.c}
 icvec_add_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_rz()
 @endif
 */
void icvec_add_irvec_izvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_zr().
 @code{.c}
 icvec_add_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_zr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_zr() に従う。
 @code{.c}
 icvec_add_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_zr()
 @endif
 */
void icvec_add_izvec_irvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_cc().
 @code{.c}
 icvec_add_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_cc() に従う。
 @code{.c}
 icvec_add_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cc()
 @endif
 */
void icvec_add_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_cc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_cr().
 @code{.c}
 icvec_add_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_cr() に従う。
 @code{.c}
 icvec_add_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cr()
 @endif
 */
void icvec_add_icvec_irscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_cr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_rc().
 @code{.c}
 icvec_add_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_rc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_rc() に従う。
 @code{.c}
 icvec_add_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_rc()
 @endif
 */
void icvec_add_irvec_icscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_rc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_cz().
 @code{.c}
 icvec_add_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_cz() に従う。
 @code{.c}
 icvec_add_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cz()
 @endif
 */
void icvec_add_icvec_izscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_cz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_zc().
 @code{.c}
 icvec_add_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_zc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_zc() に従う。
 @code{.c}
 icvec_add_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_zc()
 @endif
 */
void icvec_add_izvec_icscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_zc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_cd().
 @code{.c}
 icvec_add_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_cd() に従う。
 @code{.c}
 icvec_add_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cd()
 @endif
 */
void icvec_add_icvec_idscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_cd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_dc().
 @code{.c}
 icvec_add_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_dc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_dc() に従う。
 @code{.c}
 icvec_add_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_dc()
 @endif
 */
void icvec_add_idvec_icscalar(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_dc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_rz().
 @code{.c}
 icvec_add_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_rz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_rz() に従う。
 @code{.c}
 icvec_add_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_rz()
 @endif
 */
void icvec_add_irvec_izscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_rz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_zr().
 @code{.c}
 icvec_add_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_zr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_zr() に従う。
 @code{.c}
 icvec_add_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_zr()
 @endif
 */
void icvec_add_izvec_irscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_zr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_cc().
 @code{.c}
 icvec_add_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_cc() に従う。
 @code{.c}
 icvec_add_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cc()
 @endif
 */
void icvec_add_icscalar_icvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_cc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_cr().
 @code{.c}
 icvec_add_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_cr() に従う。
 @code{.c}
 icvec_add_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cr()
 @endif
 */
void icvec_add_icscalar_irvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_cr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_rc().
 @code{.c}
 icvec_add_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_rc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_rc() に従う。
 @code{.c}
 icvec_add_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_rc()
 @endif
 */
void icvec_add_irscalar_icvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_rc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_cz().
 @code{.c}
 icvec_add_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_cz() に従う。
 @code{.c}
 icvec_add_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cz()
 @endif
 */
void icvec_add_icscalar_izvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_cz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_zc().
 @code{.c}
 icvec_add_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_zc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_zc() に従う。
 @code{.c}
 icvec_add_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_zc()
 @endif
 */
void icvec_add_izscalar_icvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_zc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_cd().
 @code{.c}
 icvec_add_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_cd() に従う。
 @code{.c}
 icvec_add_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_cd()
 @endif
 */
void icvec_add_icscalar_idvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_cd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_dc().
 @code{.c}
 icvec_add_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_dc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_dc() に従う。
 @code{.c}
 icvec_add_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_dc()
 @endif
 */
void icvec_add_idscalar_icvec(int n, cmulti **z0, cmulti **z1, double x0, double x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_dc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_rz().
 @code{.c}
 icvec_add_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_rz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_rz() に従う。
 @code{.c}
 icvec_add_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_rz()
 @endif
 */
void icvec_add_irscalar_izvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_rz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `icadd_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icadd_zr().
 @code{.c}
 icvec_add_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_zr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `icadd_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icadd_zr() に従う。
 @code{.c}
 icvec_add_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icadd_zr()
 @endif
 */
void icvec_add_izscalar_irvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icadd_zr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_cc().
 @code{.c}
 icvec_sub_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_cc() に従う。
 @code{.c}
 icvec_sub_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cc()
 @endif
 */
void icvec_sub_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_cr().
 @code{.c}
 icvec_sub_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_cr() に従う。
 @code{.c}
 icvec_sub_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cr()
 @endif
 */
void icvec_sub_icvec_irvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_rc().
 @code{.c}
 icvec_sub_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_rc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_rc() に従う。
 @code{.c}
 icvec_sub_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_rc()
 @endif
 */
void icvec_sub_irvec_icvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_cz().
 @code{.c}
 icvec_sub_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_cz() に従う。
 @code{.c}
 icvec_sub_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cz()
 @endif
 */
void icvec_sub_icvec_izvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_zc().
 @code{.c}
 icvec_sub_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_zc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_zc() に従う。
 @code{.c}
 icvec_sub_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_zc()
 @endif
 */
void icvec_sub_izvec_icvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_cd().
 @code{.c}
 icvec_sub_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_cd() に従う。
 @code{.c}
 icvec_sub_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cd()
 @endif
 */
void icvec_sub_icvec_idvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_dc().
 @code{.c}
 icvec_sub_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_dc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_dc() に従う。
 @code{.c}
 icvec_sub_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_dc()
 @endif
 */
void icvec_sub_idvec_icvec(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_rz().
 @code{.c}
 icvec_sub_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_rz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_rz() に従う。
 @code{.c}
 icvec_sub_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_rz()
 @endif
 */
void icvec_sub_irvec_izvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_zr().
 @code{.c}
 icvec_sub_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_zr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_zr() に従う。
 @code{.c}
 icvec_sub_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_zr()
 @endif
 */
void icvec_sub_izvec_irvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_cc().
 @code{.c}
 icvec_sub_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_cc() に従う。
 @code{.c}
 icvec_sub_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cc()
 @endif
 */
void icvec_sub_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_cc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_cr().
 @code{.c}
 icvec_sub_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_cr() に従う。
 @code{.c}
 icvec_sub_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cr()
 @endif
 */
void icvec_sub_icvec_irscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_cr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_rc().
 @code{.c}
 icvec_sub_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_rc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_rc() に従う。
 @code{.c}
 icvec_sub_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_rc()
 @endif
 */
void icvec_sub_irvec_icscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_rc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_cz().
 @code{.c}
 icvec_sub_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_cz() に従う。
 @code{.c}
 icvec_sub_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cz()
 @endif
 */
void icvec_sub_icvec_izscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_cz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_zc().
 @code{.c}
 icvec_sub_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_zc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_zc() に従う。
 @code{.c}
 icvec_sub_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_zc()
 @endif
 */
void icvec_sub_izvec_icscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_zc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_cd().
 @code{.c}
 icvec_sub_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_cd() に従う。
 @code{.c}
 icvec_sub_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cd()
 @endif
 */
void icvec_sub_icvec_idscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_cd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_dc().
 @code{.c}
 icvec_sub_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_dc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_dc() に従う。
 @code{.c}
 icvec_sub_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_dc()
 @endif
 */
void icvec_sub_idvec_icscalar(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_dc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_rz().
 @code{.c}
 icvec_sub_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_rz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_rz() に従う。
 @code{.c}
 icvec_sub_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_rz()
 @endif
 */
void icvec_sub_irvec_izscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_rz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_zr().
 @code{.c}
 icvec_sub_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_zr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_zr() に従う。
 @code{.c}
 icvec_sub_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_zr()
 @endif
 */
void icvec_sub_izvec_irscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_zr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_cc().
 @code{.c}
 icvec_sub_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_cc() に従う。
 @code{.c}
 icvec_sub_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cc()
 @endif
 */
void icvec_sub_icscalar_icvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_cc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_cr().
 @code{.c}
 icvec_sub_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_cr() に従う。
 @code{.c}
 icvec_sub_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cr()
 @endif
 */
void icvec_sub_icscalar_irvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_cr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_rc().
 @code{.c}
 icvec_sub_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_rc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_rc() に従う。
 @code{.c}
 icvec_sub_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_rc()
 @endif
 */
void icvec_sub_irscalar_icvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_rc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_cz().
 @code{.c}
 icvec_sub_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_cz() に従う。
 @code{.c}
 icvec_sub_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cz()
 @endif
 */
void icvec_sub_icscalar_izvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_cz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_zc().
 @code{.c}
 icvec_sub_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_zc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_zc() に従う。
 @code{.c}
 icvec_sub_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_zc()
 @endif
 */
void icvec_sub_izscalar_icvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_zc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_cd().
 @code{.c}
 icvec_sub_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_cd() に従う。
 @code{.c}
 icvec_sub_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_cd()
 @endif
 */
void icvec_sub_icscalar_idvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_cd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_dc().
 @code{.c}
 icvec_sub_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_dc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_dc() に従う。
 @code{.c}
 icvec_sub_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_dc()
 @endif
 */
void icvec_sub_idscalar_icvec(int n, cmulti **z0, cmulti **z1, double x0, double x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_dc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_rz().
 @code{.c}
 icvec_sub_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_rz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_rz() に従う。
 @code{.c}
 icvec_sub_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_rz()
 @endif
 */
void icvec_sub_irscalar_izvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_rz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `icsub_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icsub_zr().
 @code{.c}
 icvec_sub_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_zr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `icsub_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icsub_zr() に従う。
 @code{.c}
 icvec_sub_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icsub_zr()
 @endif
 */
void icvec_sub_izscalar_irvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icsub_zr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_cc().
 @code{.c}
 icvec_mul_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_cc() に従う。
 @code{.c}
 icvec_mul_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cc()
 @endif
 */
void icvec_mul_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_cr().
 @code{.c}
 icvec_mul_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_cr() に従う。
 @code{.c}
 icvec_mul_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cr()
 @endif
 */
void icvec_mul_icvec_irvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_rc().
 @code{.c}
 icvec_mul_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_rc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_rc() に従う。
 @code{.c}
 icvec_mul_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_rc()
 @endif
 */
void icvec_mul_irvec_icvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_cz().
 @code{.c}
 icvec_mul_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_cz() に従う。
 @code{.c}
 icvec_mul_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cz()
 @endif
 */
void icvec_mul_icvec_izvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_zc().
 @code{.c}
 icvec_mul_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_zc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_zc() に従う。
 @code{.c}
 icvec_mul_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_zc()
 @endif
 */
void icvec_mul_izvec_icvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_cd().
 @code{.c}
 icvec_mul_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_cd() に従う。
 @code{.c}
 icvec_mul_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cd()
 @endif
 */
void icvec_mul_icvec_idvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_dc().
 @code{.c}
 icvec_mul_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_dc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_dc() に従う。
 @code{.c}
 icvec_mul_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_dc()
 @endif
 */
void icvec_mul_idvec_icvec(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_rz().
 @code{.c}
 icvec_mul_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_rz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_rz() に従う。
 @code{.c}
 icvec_mul_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_rz()
 @endif
 */
void icvec_mul_irvec_izvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_zr().
 @code{.c}
 icvec_mul_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_zr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_zr() に従う。
 @code{.c}
 icvec_mul_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_zr()
 @endif
 */
void icvec_mul_izvec_irvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_cc().
 @code{.c}
 icvec_mul_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_cc() に従う。
 @code{.c}
 icvec_mul_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cc()
 @endif
 */
void icvec_mul_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_cc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_cr().
 @code{.c}
 icvec_mul_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_cr() に従う。
 @code{.c}
 icvec_mul_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cr()
 @endif
 */
void icvec_mul_icvec_irscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_cr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_rc().
 @code{.c}
 icvec_mul_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_rc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_rc() に従う。
 @code{.c}
 icvec_mul_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_rc()
 @endif
 */
void icvec_mul_irvec_icscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_rc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_cz().
 @code{.c}
 icvec_mul_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_cz() に従う。
 @code{.c}
 icvec_mul_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cz()
 @endif
 */
void icvec_mul_icvec_izscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_cz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_zc().
 @code{.c}
 icvec_mul_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_zc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_zc() に従う。
 @code{.c}
 icvec_mul_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_zc()
 @endif
 */
void icvec_mul_izvec_icscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_zc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_cd().
 @code{.c}
 icvec_mul_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_cd() に従う。
 @code{.c}
 icvec_mul_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cd()
 @endif
 */
void icvec_mul_icvec_idscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_cd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_dc().
 @code{.c}
 icvec_mul_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_dc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_dc() に従う。
 @code{.c}
 icvec_mul_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_dc()
 @endif
 */
void icvec_mul_idvec_icscalar(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_dc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_rz().
 @code{.c}
 icvec_mul_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_rz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_rz() に従う。
 @code{.c}
 icvec_mul_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_rz()
 @endif
 */
void icvec_mul_irvec_izscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_rz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_zr().
 @code{.c}
 icvec_mul_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_zr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_zr() に従う。
 @code{.c}
 icvec_mul_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_zr()
 @endif
 */
void icvec_mul_izvec_irscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_zr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_cc().
 @code{.c}
 icvec_mul_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_cc() に従う。
 @code{.c}
 icvec_mul_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cc()
 @endif
 */
void icvec_mul_icscalar_icvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_cc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_cr().
 @code{.c}
 icvec_mul_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_cr() に従う。
 @code{.c}
 icvec_mul_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cr()
 @endif
 */
void icvec_mul_icscalar_irvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_cr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_rc().
 @code{.c}
 icvec_mul_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_rc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_rc() に従う。
 @code{.c}
 icvec_mul_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_rc()
 @endif
 */
void icvec_mul_irscalar_icvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_rc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_cz().
 @code{.c}
 icvec_mul_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_cz() に従う。
 @code{.c}
 icvec_mul_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cz()
 @endif
 */
void icvec_mul_icscalar_izvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_cz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_zc().
 @code{.c}
 icvec_mul_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_zc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_zc() に従う。
 @code{.c}
 icvec_mul_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_zc()
 @endif
 */
void icvec_mul_izscalar_icvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_zc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_cd().
 @code{.c}
 icvec_mul_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_cd() に従う。
 @code{.c}
 icvec_mul_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_cd()
 @endif
 */
void icvec_mul_icscalar_idvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_cd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_dc().
 @code{.c}
 icvec_mul_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_dc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_dc() に従う。
 @code{.c}
 icvec_mul_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_dc()
 @endif
 */
void icvec_mul_idscalar_icvec(int n, cmulti **z0, cmulti **z1, double x0, double x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_dc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_rz().
 @code{.c}
 icvec_mul_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_rz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_rz() に従う。
 @code{.c}
 icvec_mul_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_rz()
 @endif
 */
void icvec_mul_irscalar_izvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_rz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `icmul_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmul_zr().
 @code{.c}
 icvec_mul_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_zr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `icmul_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmul_zr() に従う。
 @code{.c}
 icvec_mul_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmul_zr()
 @endif
 */
void icvec_mul_izscalar_irvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icmul_zr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

///////////////////////////////////////////////////


/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_cc().
 @code{.c}
 icvec_div_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_cc() に従う。
 @code{.c}
 icvec_div_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cc()
 @endif
 */
void icvec_div_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_cr().
 @code{.c}
 icvec_div_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_cr() に従う。
 @code{.c}
 icvec_div_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cr()
 @endif
 */
void icvec_div_icvec_irvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_rc().
 @code{.c}
 icvec_div_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_rc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_rc() に従う。
 @code{.c}
 icvec_div_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_rc()
 @endif
 */
void icvec_div_irvec_icvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_cz().
 @code{.c}
 icvec_div_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_cz() に従う。
 @code{.c}
 icvec_div_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cz()
 @endif
 */
void icvec_div_icvec_izvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_zc().
 @code{.c}
 icvec_div_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_zc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_zc() に従う。
 @code{.c}
 icvec_div_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_zc()
 @endif
 */
void icvec_div_izvec_icvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_cd().
 @code{.c}
 icvec_div_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_cd() に従う。
 @code{.c}
 icvec_div_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cd()
 @endif
 */
void icvec_div_icvec_idvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_dc().
 @code{.c}
 icvec_div_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_dc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_dc() に従う。
 @code{.c}
 icvec_div_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_dc()
 @endif
 */
void icvec_div_idvec_icvec(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_rz().
 @code{.c}
 icvec_div_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_rz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_rz() に従う。
 @code{.c}
 icvec_div_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_rz()
 @endif
 */
void icvec_div_irvec_izvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_zr().
 @code{.c}
 icvec_div_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_zr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_zr() に従う。
 @code{.c}
 icvec_div_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_zr()
 @endif
 */
void icvec_div_izvec_irvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_cc().
 @code{.c}
 icvec_div_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_cc() に従う。
 @code{.c}
 icvec_div_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cc()
 @endif
 */
void icvec_div_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_cc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_cr().
 @code{.c}
 icvec_div_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_cr() に従う。
 @code{.c}
 icvec_div_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cr()
 @endif
 */
void icvec_div_icvec_irscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_cr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_rc().
 @code{.c}
 icvec_div_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_rc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_rc() に従う。
 @code{.c}
 icvec_div_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_rc()
 @endif
 */
void icvec_div_irvec_icscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_rc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_cz().
 @code{.c}
 icvec_div_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_cz() に従う。
 @code{.c}
 icvec_div_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cz()
 @endif
 */
void icvec_div_icvec_izscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_cz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_zc().
 @code{.c}
 icvec_div_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_zc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_zc() に従う。
 @code{.c}
 icvec_div_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_zc()
 @endif
 */
void icvec_div_izvec_icscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_zc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_cd().
 @code{.c}
 icvec_div_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_cd() に従う。
 @code{.c}
 icvec_div_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cd()
 @endif
 */
void icvec_div_icvec_idscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_cd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_dc().
 @code{.c}
 icvec_div_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_dc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_dc() に従う。
 @code{.c}
 icvec_div_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_dc()
 @endif
 */
void icvec_div_idvec_icscalar(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_dc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_rz().
 @code{.c}
 icvec_div_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_rz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_rz() に従う。
 @code{.c}
 icvec_div_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_rz()
 @endif
 */
void icvec_div_irvec_izscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_rz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_zr().
 @code{.c}
 icvec_div_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_zr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_zr() に従う。
 @code{.c}
 icvec_div_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_zr()
 @endif
 */
void icvec_div_izvec_irscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_zr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_cc().
 @code{.c}
 icvec_div_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_cc() に従う。
 @code{.c}
 icvec_div_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cc()
 @endif
 */
void icvec_div_icscalar_icvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_cc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_cr().
 @code{.c}
 icvec_div_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_cr() に従う。
 @code{.c}
 icvec_div_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cr()
 @endif
 */
void icvec_div_icscalar_irvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_cr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_rc().
 @code{.c}
 icvec_div_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_rc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_rc() に従う。
 @code{.c}
 icvec_div_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_rc()
 @endif
 */
void icvec_div_irscalar_icvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_rc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_cz().
 @code{.c}
 icvec_div_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_cz() に従う。
 @code{.c}
 icvec_div_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cz()
 @endif
 */
void icvec_div_icscalar_izvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_cz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_zc().
 @code{.c}
 icvec_div_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_zc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_zc() に従う。
 @code{.c}
 icvec_div_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_zc()
 @endif
 */
void icvec_div_izscalar_icvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_zc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_cd().
 @code{.c}
 icvec_div_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_cd() に従う。
 @code{.c}
 icvec_div_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_cd()
 @endif
 */
void icvec_div_icscalar_idvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_cd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_dc().
 @code{.c}
 icvec_div_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_dc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_dc() に従う。
 @code{.c}
 icvec_div_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_dc()
 @endif
 */
void icvec_div_idscalar_icvec(int n, cmulti **z0, cmulti **z1, double x0, double x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_dc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_rz().
 @code{.c}
 icvec_div_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_rz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_rz() に従う。
 @code{.c}
 icvec_div_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_rz()
 @endif
 */
void icvec_div_irscalar_izvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_rz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `icdiv_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icdiv_zr().
 @code{.c}
 icvec_div_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_zr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `icdiv_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icdiv_zr() に従う。
 @code{.c}
 icvec_div_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icdiv_zr()
 @endif
 */
void icvec_div_izscalar_irvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ icdiv_zr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

///////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `icmax2_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmax2_cc().
 @code{.c}
 icvec_max2_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmax2_cc()
 @else
 @brief `0 <= i < n` の各添字で `icmax2_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmax2_cc() に従う。
 @code{.c}
 icvec_max2_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmax2_cc()
 @endif
 */
void icvec_max2_icvec_icvec   (int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1){ int i; for(i=0; i<n; i++){ icmax2_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `icmax2_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmax2_cc().
 @code{.c}
 icvec_max2_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmax2_cc()
 @else
 @brief `0 <= i < n` の各添字で `icmax2_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmax2_cc() に従う。
 @code{.c}
 icvec_max2_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmax2_cc()
 @endif
 */
void icvec_max2_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ icmax2_cc(z0[i],z1[i],x0[i],x1[i],y0,   y1); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `icmin2_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmin2_cc().
 @code{.c}
 icvec_min2_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmin2_cc()
 @else
 @brief `0 <= i < n` の各添字で `icmin2_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmin2_cc() に従う。
 @code{.c}
 icvec_min2_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmin2_cc()
 @endif
 */
void icvec_min2_icvec_icvec   (int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1){ int i; for(i=0; i<n; i++){ icmin2_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `icmin2_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow icmin2_cc().
 @code{.c}
 icvec_min2_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmin2_cc()
 @else
 @brief `0 <= i < n` の各添字で `icmin2_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは icmin2_cc() に従う。
 @code{.c}
 icvec_min2_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see icmin2_cc()
 @endif
 */
void icvec_min2_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ icmin2_cc(z0[i],z1[i],x0[i],x1[i],y0,   y1); }}

///////////////////////////////////////////////////

/**
 @if en
 @brief Sum of squared magnitudes.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Dimension n.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irsum_pow2_abs_icvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_d(), iradd_abs2_c()
 @else
 @brief 絶対値の二乗和。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irsum_pow2_abs_icvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_d(), iradd_abs2_c()
 @endif
 */
void irsum_pow2_abs_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int i;
  irset_d(y0,y1,0,0);
  for(i=0; i<n; i++){ iradd_abs2_c(y0,y1,x0[i],x1[i]); }
}

/**
 @if en
 @brief Absolute value. For `0 <= i < n`, evaluate `irabs_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irabs_c().
 @code{.c}
 irvec_abs_icvec(n, y0, y1, x0, x1);
 @endcode
 @see irabs_c()
 @else
 @brief 絶対値。`0 <= i < n` の各添字で `irabs_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irabs_c() に従う。
 @code{.c}
 irvec_abs_icvec(n, y0, y1, x0, x1);
 @endcode
 @see irabs_c()
 @endif
 */
void irvec_abs_icvec(int n, rmulti **y0, rmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irabs_c(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irabs_sub_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irabs_sub_cc().
 @code{.c}
 irvec_abs_sub_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irabs_sub_cc()
 @else
 @brief `0 <= i < n` の各添字で `irabs_sub_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irabs_sub_cc() に従う。
 @code{.c}
 irvec_abs_sub_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irabs_sub_cc()
 @endif
 */
void irvec_abs_sub_icvec_icvec(int n, rmulti **z0, rmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irabs_sub_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Maximum entry.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icmax_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_c(), gt_icc()
 @else
 @brief 最大要素。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icmax_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_c(), gt_icc()
 @endif
 */
void icmax_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int i;
  icset_c(y0,y1,x0[0],x1[0]);      // y=x[0]
  for(i=1; i<n; i++){
    if(gt_icc(x0[i],x1[i],y0,y1)){ // x[i]>y
      icset_c(y0,y1,x0[i],x1[i]);  // y=x[i]
    }
  }
}

/**
 @if en
 @brief Upper maximum bound.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icmax_up_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_c(), gt_cc()
 @else
 @brief 最大値の上端。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icmax_up_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_c(), gt_cc()
 @endif
 */
void icmax_up_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int i;
  icset_c(y0,y1,x0[0],x1[0]);      // y0=x0[0], y1=x1[0]
  for(i=1; i<n; i++){
    if(gt_cc(x1[i],y1)){            // x1[i]>y1
      icset_c(y0,y1,x0[i],x1[i]);  // y0=x0[i], y1=x1[i]
    }
  }
}

/**
 @if en
 @brief Lower maximum bound.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icmax_down_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_c(), gt_cc()
 @else
 @brief 最大値の下端。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icmax_down_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_c(), gt_cc()
 @endif
 */
void icmax_down_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int i;
  icset_c(y0,y1,x0[0],x1[0]);      // y0=x0[0], y1=x1[0]
  for(i=1; i<n; i++){
    if(gt_cc(x0[i],y0)){            // x0[i]>y0
      icset_c(y0,y1,x0[i],x1[i]);  // y0=x0[i], y1=x1[i]
    }
  }
}

/**
 @if en
 @brief Minimum entry.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icmin_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_c(), lt_icc()
 @else
 @brief 最小要素。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icmin_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_c(), lt_icc()
 @endif
 */
void icmin_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int i;
  icset_c(y0,y1,x0[0],x1[0]);      // y=x[0]
  for(i=1; i<n; i++){
    if(lt_icc(x0[i],x1[i],y0,y1)){ // x[i]<y
      icset_c(y0,y1,x0[i],x1[i]);  // y=x[i]
    }
  }
}

//ここまで

/**
 @if en
 @brief Upper minimum bound.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icmin_up_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_c(), lt_cc()
 @else
 @brief 最小値の上端。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icmin_up_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_c(), lt_cc()
 @endif
 */
void icmin_up_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int i;
  icset_c(y0,y1,x0[0],x1[0]);      // y0=x0[0], y1=x1[0]
  for(i=1; i<n; i++){
    if(lt_cc(x1[i],y1)){            // x1[i]<y1
      icset_c(y0,y1,x0[i],x1[i]);  // y0=x0[i], y1=x1[i]
    }
  }
}

/**
 @if en
 @brief Lower minimum bound.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icmin_down_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_c(), lt_cc()
 @else
 @brief 最小値の下端。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icmin_down_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_c(), lt_cc()
 @endif
 */
void icmin_down_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int i;
  icset_c(y0,y1,x0[0],x1[0]);      // y0=x0[0], y1=x1[0]
  for(i=1; i<n; i++){
    if(lt_cc(x0[i],y0)){            // x0[i]<y0
      icset_c(y0,y1,x0[i],x1[i]);  // y0=x0[i], y1=x1[i]
    }
  }
}

/**
 @if en
 @brief Upper bound on maximum magnitude.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Dimension n.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irmax_up_abs_icvec(y0, y1, n, x0, x1);
 @endcode
 @see rget_prec(), rvec_allocate_prec(), irvec_abs_icvec(), irmax_up_irvec()
 @else
 @brief 絶対値の最大値の上限。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmax_up_abs_icvec(y0, y1, n, x0, x1);
 @endcode
 @see rget_prec(), rvec_allocate_prec(), irvec_abs_icvec(), irmax_up_irvec()
 @endif
 */
void irmax_up_abs_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int prec;
  rmulti **ax0=NULL,**ax1=NULL;
  prec=MAX2(rget_prec(y0),rget_prec(y1));
  ax0=rvec_allocate_prec(n,prec);
  ax1=rvec_allocate_prec(n,prec);
  irvec_abs_icvec(n,ax0,ax1,x0,x1);
  irmax_up_irvec(y0,y1,n,ax0,ax1);
  RVF(ax0,n); RVF(ax1,n);
}

/**
 @if en
 @brief Lower bound on minimum magnitude.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Dimension n.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irmin_down_abs_icvec(y0, y1, n, x0, x1);
 @endcode
 @see rget_prec(), rvec_allocate_prec(), irvec_abs_icvec(), irmin_down_irvec()
 @else
 @brief 絶対値の最小値の下限。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmin_down_abs_icvec(y0, y1, n, x0, x1);
 @endcode
 @see rget_prec(), rvec_allocate_prec(), irvec_abs_icvec(), irmin_down_irvec()
 @endif
 */
void irmin_down_abs_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int prec;
  rmulti **ax0=NULL,**ax1=NULL;
  prec=MAX2(rget_prec(y0),rget_prec(y1));
  ax0=rvec_allocate_prec(n,prec);
  ax1=rvec_allocate_prec(n,prec);
  irvec_abs_icvec(n,ax0,ax1,x0,x1);
  irmin_down_irvec(y0,y1,n,ax0,ax1);
  RVF(ax0,n); RVF(ax1,n);
}

/**
 @if en
 @brief Sum the entries.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Dimension n.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icsum_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_d(), icadd_cc()
 @else
 @brief 要素の総和。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icsum_icvec(y0, y1, n, x0, x1);
 @endcode
 @see icset_d(), icadd_cc()
 @endif
 */
void icsum_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int i;
  icset_d(y0,y1,0,0);
  for(i=0; i<n; i++){ icadd_cc(y0,y1,y0,y1,x0[i],x1[i]); }
}

/**
 @if en
 @brief Matrix-vector operation `y = A x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icvec_mul_icmat_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_d(), icadd_mul_rr(), icvec_copy_icvec()
 @else
 @brief 行列ベクトル演算 `y = A x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icvec_mul_icmat_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_d(), icadd_mul_rr(), icvec_copy_icvec()
 @endif
 */
void icvec_mul_icmat_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(cvec_get_prec_max(m,y0),cvec_get_prec_max(m,y1));
  CVA(z0,m,prec); CVA(z1,m,prec);
  for(i=0; i<m; i++){
    icset_d(z0[i],z1[i],0,0);
    for(j=0; j<n; j++){
      icadd_mul_rr(z0[i],z1[i],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[j],x1[j]);
    }
  }
  icvec_copy_icvec(m,y0,y1,z0,z1);
  CVF(z0,m); CVF(z1,m);
}

/**
 @if en
 @brief Matrix-vector operation `y += A x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y0 Initial data and updated result.
 @param[in,out] y1 Initial data and updated result.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icvec_add_lintr(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_c(), icadd_mul_rr(), icvec_copy_icvec()
 @else
 @brief 行列ベクトル演算 `y += A x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y0 初期値と更新後の値。
 @param[in,out] y1 初期値と更新後の値。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icvec_add_lintr(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_c(), icadd_mul_rr(), icvec_copy_icvec()
 @endif
 */
void icvec_add_lintr(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(cvec_get_prec_max(m,y0),cvec_get_prec_max(m,y1));
  CVA(z0,m,prec); CVA(z1,m,prec);
  for(i=0; i<m; i++){
    icset_c(z0[i],z1[i],y0[i],y1[i]);
    for(j=0; j<n; j++){
      icadd_mul_rr(z0[i],z1[i],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[j],x1[j]);
    }
  }
  icvec_copy_icvec(m,y0,y1,z0,z1);
  CVF(z0,m); CVF(z1,m);
}

/**
 @if en
 @brief Matrix-vector operation `y -= A x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y0 Initial data and updated result.
 @param[in,out] y1 Initial data and updated result.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icvec_sub_lintr(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_c(), icsub_mul_cc(), icvec_copy_icvec()
 @else
 @brief 行列ベクトル演算 `y -= A x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y0 初期値と更新後の値。
 @param[in,out] y1 初期値と更新後の値。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icvec_sub_lintr(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_c(), icsub_mul_cc(), icvec_copy_icvec()
 @endif
 */
void icvec_sub_lintr(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(cvec_get_prec_max(m,y0),cvec_get_prec_max(m,y1));
  CVA(z0,m,prec); CVA(z1,m,prec);
  for(i=0; i<m; i++){
    icset_c(z0[i],z1[i],y0[i],y1[i]);
    for(j=0; j<n; j++){
      icsub_mul_cc(z0[i],z1[i],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[j],x1[j]);
    }
  }
  icvec_copy_icvec(m,y0,y1,z0,z1);
  CVF(z0,m); CVF(z1,m);
}

/**
 @if en
 @brief Matrix-vector operation `y = A^T x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icvec_lintr_t(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_d(), icadd_mul_rr(), icvec_copy_icvec()
 @else
 @brief 行列ベクトル演算 `y = A^T x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icvec_lintr_t(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_d(), icadd_mul_rr(), icvec_copy_icvec()
 @endif
 */
void icvec_lintr_t(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(cvec_get_prec_max(n,y0),cvec_get_prec_max(n,y1));
  CVA(z0,n,prec); CVA(z1,n,prec);
  for(j=0; j<n; j++){
    icset_d(z0[j],z1[j],0,0);
    for(i=0; i<m; i++){
      icadd_mul_rr(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  icvec_copy_icvec(n,y0,y1,z0,z1);
  CVF(z0,n); CVF(z1,n);
}

/**
 @if en
 @brief Matrix-vector operation `y += A^T x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y0 Initial data and updated result.
 @param[in,out] y1 Initial data and updated result.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icvec_add_lintr_t(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_c(), icadd_mul_rr(), icvec_copy_icvec()
 @else
 @brief 行列ベクトル演算 `y += A^T x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y0 初期値と更新後の値。
 @param[in,out] y1 初期値と更新後の値。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icvec_add_lintr_t(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_c(), icadd_mul_rr(), icvec_copy_icvec()
 @endif
 */
void icvec_add_lintr_t(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(cvec_get_prec_max(n,y0),cvec_get_prec_max(n,y1));
  CVA(z0,n,prec); CVA(z1,n,prec);
  for(j=0; j<n; j++){
    icset_c(z0[j],z1[j],y0[j],y1[j]);
    for(i=0; i<m; i++){
      icadd_mul_rr(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  icvec_copy_icvec(n,y0,y1,z0,z1);
  CVF(z0,n); CVF(z1,n);
}

/**
 @if en
 @brief Matrix-vector operation `y -= A^T x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y0 Initial data and updated result.
 @param[in,out] y1 Initial data and updated result.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icvec_sub_lintr_t(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_c(), icsub_mul_cc(), icvec_copy_icvec()
 @else
 @brief 行列ベクトル演算 `y -= A^T x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y0 初期値と更新後の値。
 @param[in,out] y1 初期値と更新後の値。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icvec_sub_lintr_t(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_c(), icsub_mul_cc(), icvec_copy_icvec()
 @endif
 */
void icvec_sub_lintr_t(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(cvec_get_prec_max(n,y0),cvec_get_prec_max(n,y1));
  CVA(z0,n,prec); CVA(z1,n,prec);
  for(j=0; j<n; j++){
    icset_c(z0[j],z1[j],y0[j],y1[j]);
    for(i=0; i<m; i++){
      icsub_mul_cc(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  icvec_copy_icvec(n,y0,y1,z0,z1);
  CVF(z0,n); CVF(z1,n);
}

/**
 @if en
 @brief Matrix-vector operation `y = A^H x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icvec_lintr_ct(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_d(), icadd_dot_cc(), icvec_copy_icvec()
 @else
 @brief 行列ベクトル演算 `y = A^H x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icvec_lintr_ct(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_d(), icadd_dot_cc(), icvec_copy_icvec()
 @endif
 */
void icvec_lintr_ct(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(cvec_get_prec_max(n,y0),cvec_get_prec_max(n,y1));
  CVA(z0,n,prec); CVA(z1,n,prec);
  for(j=0; j<n; j++){
    icset_d(z0[j],z1[j],0,0);
    for(i=0; i<m; i++){
      icadd_dot_cc(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  icvec_copy_icvec(n,y0,y1,z0,z1);
  CVF(z0,n); CVF(z1,n);
}

/**
 @if en
 @brief Matrix-vector operation `y += A^H x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y0 Initial data and updated result.
 @param[in,out] y1 Initial data and updated result.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icvec_add_lintr_ct(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_c(), icadd_dot_cc(), icvec_copy_icvec()
 @else
 @brief 行列ベクトル演算 `y += A^H x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y0 初期値と更新後の値。
 @param[in,out] y1 初期値と更新後の値。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icvec_add_lintr_ct(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_c(), icadd_dot_cc(), icvec_copy_icvec()
 @endif
 */
void icvec_add_lintr_ct(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(cvec_get_prec_max(n,y0),cvec_get_prec_max(n,y1));
  CVA(z0,n,prec); CVA(z1,n,prec);
  for(j=0; j<n; j++){
    icset_c(z0[j],z1[j],y0[j],y1[j]);
    for(i=0; i<m; i++){
      icadd_dot_cc(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  icvec_copy_icvec(n,y0,y1,z0,z1);
  CVF(z0,n); CVF(z1,n);
}

/**
 @if en
 @brief Matrix-vector operation `y -= A^H x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] y0 Initial data and updated result.
 @param[in,out] y1 Initial data and updated result.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 icvec_sub_lintr_ct(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_c(), icsub_dot_cc(), icvec_copy_icvec()
 @else
 @brief 行列ベクトル演算 `y -= A^H x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] y0 初期値と更新後の値。
 @param[in,out] y1 初期値と更新後の値。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 icvec_sub_lintr_ct(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see cvec_get_prec_max(), icset_c(), icsub_dot_cc(), icvec_copy_icvec()
 @endif
 */
void icvec_sub_lintr_ct(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(cvec_get_prec_max(n,y0),cvec_get_prec_max(n,y1));
  CVA(z0,n,prec); CVA(z1,n,prec);
  for(j=0; j<n; j++){
    icset_c(z0[j],z1[j],y0[j],y1[j]);
    for(i=0; i<m; i++){
      icsub_dot_cc(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  icvec_copy_icvec(n,y0,y1,z0,z1);
  CVF(z0,n); CVF(z1,n);
}

/** @} */



//////////////////////////////////////////////////////////

/**
 @name 比較関数
 */

/** @{ */

/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_icc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_icc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_icc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_icc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icc()
 @endif
 */
void eq_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=eq_icc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_icr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_icr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_icr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_icr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icr()
 @endif
 */
void eq_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=eq_icr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_irc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_irc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_irc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_irc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_irc()
 @endif
 */
void eq_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=eq_irc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_icz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_icz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_icz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_icz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icz()
 @endif
 */
void eq_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=eq_icz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_izc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_izc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_izc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_izc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_izc()
 @endif
 */
void eq_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=eq_izc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_icd(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_icd() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_icd(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_icd() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icd()
 @endif
 */
void eq_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=eq_icd(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_idc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_idc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_idc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_idc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_idc()
 @endif
 */
void eq_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=eq_idc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_icc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_icc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_icc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_icc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icc()
 @endif
 */
void ne_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ne_icc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_icr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_icr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_icr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_icr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icr()
 @endif
 */
void ne_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ne_icr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_irc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_irc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_irc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_irc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_irc()
 @endif
 */
void ne_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ne_irc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_icz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_icz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_icz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_icz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icz()
 @endif
 */
void ne_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=ne_icz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_izc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_izc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_izc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_izc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_izc()
 @endif
 */
void ne_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ne_izc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_icd(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_icd() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_icd(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_icd() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icd()
 @endif
 */
void ne_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=ne_icd(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_idc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_idc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_idc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_idc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_idc()
 @endif
 */
void ne_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ne_idc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_icc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_icc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_icc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_icc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icc()
 @endif
 */
void gt_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=gt_icc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_icr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_icr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_icr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_icr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icr()
 @endif
 */
void gt_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=gt_icr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_irc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_irc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_irc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_irc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_irc()
 @endif
 */
void gt_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=gt_irc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_icz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_icz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_icz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_icz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icz()
 @endif
 */
void gt_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=gt_icz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_izc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_izc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_izc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_izc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_izc()
 @endif
 */
void gt_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=gt_izc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_icd(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_icd() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_icd(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_icd() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icd()
 @endif
 */
void gt_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=gt_icd(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_idc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_idc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_idc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_idc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_idc()
 @endif
 */
void gt_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=gt_idc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_icc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_icc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_icc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_icc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icc()
 @endif
 */
void ge_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ge_icc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_icr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_icr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_icr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_icr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icr()
 @endif
 */
void ge_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ge_icr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_irc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_irc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_irc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_irc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_irc()
 @endif
 */
void ge_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ge_irc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_icz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_icz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_icz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_icz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icz()
 @endif
 */
void ge_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=ge_icz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_izc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_izc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_izc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_izc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_izc()
 @endif
 */
void ge_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ge_izc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_icd(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_icd() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_icd(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_icd() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icd()
 @endif
 */
void ge_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=ge_icd(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_idc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_idc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_idc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_idc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_idc()
 @endif
 */
void ge_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ge_idc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_icc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_icc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_icc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_icc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icc()
 @endif
 */
void lt_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=lt_icc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_icr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_icr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_icr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_icr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icr()
 @endif
 */
void lt_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=lt_icr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_irc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_irc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_irc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_irc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_irc()
 @endif
 */
void lt_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=lt_irc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_icz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_icz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_icz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_icz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icz()
 @endif
 */
void lt_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=lt_icz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_izc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_izc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_izc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_izc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_izc()
 @endif
 */
void lt_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=lt_izc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_icd(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_icd() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_icd(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_icd() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icd()
 @endif
 */
void lt_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=lt_icd(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_idc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_idc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_idc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_idc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_idc()
 @endif
 */
void lt_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=lt_idc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_icc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_icc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_icc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_icc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icc()
 @endif
 */
void le_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=le_icc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_icr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_icr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_icr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_icr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icr()
 @endif
 */
void le_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=le_icr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_irc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_irc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_irc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_irc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_irc()
 @endif
 */
void le_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=le_irc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_icz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_icz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_icz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_icz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icz()
 @endif
 */
void le_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=le_icz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_izc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_izc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_izc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_izc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_izc()
 @endif
 */
void le_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=le_izc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_icd(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_icd() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_icd(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_icd() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icd()
 @endif
 */
void le_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=le_icd(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_idc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_idc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_idc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_idc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_idc()
 @endif
 */
void le_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=le_idc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_icc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_icc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_icc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_icc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icc()
 @endif
 */
void eq_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=eq_icc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_icr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_icr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_icr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_icr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icr()
 @endif
 */
void eq_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=eq_icr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_irc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_irc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_irc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_irc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_irc()
 @endif
 */
void eq_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=eq_irc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_icz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_icz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_icz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_icz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icz()
 @endif
 */
void eq_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=eq_icz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_izc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_izc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_izc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_izc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_izc()
 @endif
 */
void eq_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=eq_izc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_icd(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_icd() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_icd(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_icd() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_icd()
 @endif
 */
void eq_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=eq_icd(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_idc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_idc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_idc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_idc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_idc()
 @endif
 */
void eq_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=eq_idc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_icc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_icc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_icc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_icc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icc()
 @endif
 */
void ne_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ne_icc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_icr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_icr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_icr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_icr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icr()
 @endif
 */
void ne_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ne_icr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_irc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_irc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_irc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_irc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_irc()
 @endif
 */
void ne_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ne_irc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_icz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_icz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_icz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_icz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icz()
 @endif
 */
void ne_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=ne_icz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_izc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_izc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_izc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_izc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_izc()
 @endif
 */
void ne_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ne_izc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_icd(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_icd() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_icd(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_icd() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_icd()
 @endif
 */
void ne_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=ne_icd(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_idc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_idc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_idc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_idc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_idc()
 @endif
 */
void ne_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ne_idc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_icc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_icc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_icc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_icc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icc()
 @endif
 */
void gt_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=gt_icc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_icr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_icr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_icr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_icr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icr()
 @endif
 */
void gt_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=gt_icr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_irc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_irc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_irc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_irc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_irc()
 @endif
 */
void gt_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=gt_irc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_icz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_icz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_icz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_icz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icz()
 @endif
 */
void gt_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=gt_icz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_izc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_izc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_izc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_izc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_izc()
 @endif
 */
void gt_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=gt_izc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_icd(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_icd() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_icd(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_icd() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_icd()
 @endif
 */
void gt_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=gt_icd(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_idc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_idc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_idc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_idc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_idc()
 @endif
 */
void gt_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=gt_idc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_icc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_icc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_icc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_icc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icc()
 @endif
 */
void ge_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ge_icc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_icr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_icr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_icr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_icr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icr()
 @endif
 */
void ge_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ge_icr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_irc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_irc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_irc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_irc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_irc()
 @endif
 */
void ge_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ge_irc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_icz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_icz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_icz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_icz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icz()
 @endif
 */
void ge_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=ge_icz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_izc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_izc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_izc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_izc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_izc()
 @endif
 */
void ge_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ge_izc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_icd(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_icd() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_icd(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_icd() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_icd()
 @endif
 */
void ge_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=ge_icd(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_idc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_idc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_idc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_idc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_idc()
 @endif
 */
void ge_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ge_idc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_icc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_icc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_icc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_icc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icc()
 @endif
 */
void lt_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=lt_icc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_icr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_icr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_icr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_icr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icr()
 @endif
 */
void lt_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=lt_icr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_irc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_irc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_irc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_irc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_irc()
 @endif
 */
void lt_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=lt_irc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_icz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_icz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_icz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_icz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icz()
 @endif
 */
void lt_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=lt_icz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_izc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_izc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_izc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_izc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_izc()
 @endif
 */
void lt_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=lt_izc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_icd(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_icd() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_icd(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_icd() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_icd()
 @endif
 */
void lt_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=lt_icd(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_idc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_idc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_idc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_idc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_idc()
 @endif
 */
void lt_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=lt_idc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_icc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_icc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_icc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_icc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icc()
 @endif
 */
void le_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=le_icc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_icr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_icr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_icr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_icr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icr()
 @endif
 */
void le_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=le_icr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_irc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_irc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_irc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_irc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_irc()
 @endif
 */
void le_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=le_irc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_icz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_icz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_icz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_icz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icz()
 @endif
 */
void le_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=le_icz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_izc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_izc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_izc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_izc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_izc()
 @endif
 */
void le_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=le_izc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_icd(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_icd() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_icd(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_icd() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_icd()
 @endif
 */
void le_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=le_icd(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_idc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_idc() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_idc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_idc() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_idc()
 @endif
 */
void le_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=le_idc(x0[i],x1[i],y0,y1); }}

/** @} */

///////////////////////////////////////////////////////////////////////
/**
 @name query
 */

/** @{ */

/**
 @if en
 @brief Find a NaN in x paired with a finite y.
 @param[in] n Dimension n.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @param[in] y0 Lower bounds.
 @param[in] y1 Upper bounds.
 @return Find a NaN in x paired with a finite y (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `1`, `0`.
 @code{.c}
 int result = icvec_has_nan_finite(n, x0, x1, y0, y1);
 @endcode
 @see icis_nan(), icis_finite()
 @else
 @brief x が NaN で y が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @param[in] y0 下端。
 @param[in] y1 上端。
 @return x が NaN で y が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = icvec_has_nan_finite(n, x0, x1, y0, y1);
 @endcode
 @see icis_nan(), icis_finite()
 @endif
 */
int icvec_has_nan_finite(int n, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ if(icis_nan(x0[i],x1[i]) && icis_finite(y0[i],y1[i])){ return 1; } }
  return 0;
}

/**
 @if en
 @brief Find a NaN in x paired with finite y and z.
 @param[in] n Dimension n.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @param[in] y0 Lower bounds.
 @param[in] y1 Upper bounds.
 @param[in] z0 Input z0.
 @param[in] z1 Input z1.
 @return Find a NaN in x paired with finite y and z (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `1`, `0`.
 @code{.c}
 int result = icvec_has_nan_finite_finite(n, x0, x1, y0, y1, z0, z1);
 @endcode
 @see icis_nan(), icis_finite()
 @else
 @brief x が NaN で y と z が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @param[in] y0 下端。
 @param[in] y1 上端。
 @param[in] z0 入力 z0。
 @param[in] z1 入力 z1。
 @return x が NaN で y と z が有限となる組を検出（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `1`, `0`。
 @code{.c}
 int result = icvec_has_nan_finite_finite(n, x0, x1, y0, y1, z0, z1);
 @endcode
 @see icis_nan(), icis_finite()
 @endif
 */
int icvec_has_nan_finite_finite(int n, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1, cmulti **z0, cmulti **z1)
{
  int i;
  for(i=0; i<n; i++){ if(icis_nan(x0[i],x1[i]) && icis_finite(y0[i],y1[i]) && icis_finite(z0[i],z1[i])){ return 1; } }
  return 0;
}

/** @} */

//////////////////////////////////////////////////////////



/**
 @name
 */

/** @{ */

/**
 @brief
 */

/** @} */


//EOF
