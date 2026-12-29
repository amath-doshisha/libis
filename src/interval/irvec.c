/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include"is_svec.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_rvec.h"
#include"is_cvec.h"
#include"is_rmat.h"
#include"is_cmat.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_irvec.h"
#include"is_icvec.h"
#include"is_func.h"

/**
 @file  irvec.c
 @brief 多倍長精度実数型rmultiの機械区間演算のベクトルに関する関数の定義.
 @details スカラーに関しては @ref irmulti.c を参照のこと.
          ベクトルに関しては @ref irvec.c を参照のこと.
          行列に関しては @ref irmat.c を参照のこと.
 */

#define RA2p(X,P0,P1) ((X)=rallocate_prec(MAX2(P0,P1)))
#define RA(X,Y)      ((X)=rallocate_prec(rget_prec(Y)))
#define RA2(X,Y0,Y1) ((X)=rallocate_prec(MAX2(rget_prec(Y0),rget_prec(Y1))))
#define RAP(X,Z,N)   ((X)=rallocate_prec(rvec_get_prec_max(N,Z)))
#define RF(X)        ((X)=rmfree(X))
#define RVA(X,Y,N)   { X=rvec_allocate_prec(N,rvec_get_prec_max(N,Y)); }
#define RVF(X,N)     { X=rvec_free(N,X); }


/** @name irmulti型ベクトルの値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irset_d(y0[i],y1[i],0,0)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irset_d().
 @code{.c}
 irvec_set_zeros(n, y0, y1);
 @endcode
 @see irset_d()
 @else
 @brief `0 <= i < n` の各添字で `irset_d(y0[i],y1[i],0,0)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irset_d() に従う。
 @code{.c}
 irvec_set_zeros(n, y0, y1);
 @endcode
 @see irset_d()
 @endif
 */
void irvec_set_zeros(int n, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irset_d(y0[i],y1[i],0,0); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irset_s(y0[i],y1[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irset_s().
 @code{.c}
 irvec_set_svec(n, y0, y1, x);
 @endcode
 @see irset_s()
 @else
 @brief `0 <= i < n` の各添字で `irset_s(y0[i],y1[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irset_s() に従う。
 @code{.c}
 irvec_set_svec(n, y0, y1, x);
 @endcode
 @see irset_s()
 @endif
 */
void irvec_set_svec(int n, rmulti **y0, rmulti **y1, char **x)
{
  int i;
  for(i=0; i<n; i++){ irset_s(y0[i],y1[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irset_d(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irset_d().
 @code{.c}
 irvec_set_ivec(n, y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @else
 @brief `0 <= i < n` の各添字で `irset_d(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irset_d() に従う。
 @code{.c}
 irvec_set_ivec(n, y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @endif
 */
void irvec_set_ivec(int n, rmulti **y0, rmulti **y1, int *x0, int *x1)
{
  int i;
  for(i=0; i<n; i++){ irset_d(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irset_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irset_r().
 @code{.c}
 irvec_set_rvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_r()
 @else
 @brief `0 <= i < n` の各添字で `irset_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irset_r() に従う。
 @code{.c}
 irvec_set_rvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_r()
 @endif
 */
void irvec_set_rvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irset_r(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irmid_r(y[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmid_r().
 @code{.c}
 rvec_set_irvec(n, y, x0, x1);
 @endcode
 @see irmid_r()
 @else
 @brief `0 <= i < n` の各添字で `irmid_r(y[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmid_r() に従う。
 @code{.c}
 rvec_set_irvec(n, y, x0, x1);
 @endcode
 @see irmid_r()
 @endif
 */
void rvec_set_irvec(int n, rmulti **y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irmid_r(y[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Convert and assign entries.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 cvec_set_irvec(n, y, x0, x1);
 @endcode
 @see irmid_r(), rset_d()
 @else
 @brief 各要素を変換して格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 cvec_set_irvec(n, y, x0, x1);
 @endcode
 @see irmid_r(), rset_d()
 @endif
 */
void cvec_set_irvec(int n, cmulti **y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irmid_r(C_R(y[i]),x0[i],x1[i]); rset_d(C_I(y[i]),0); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irset_d(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irset_d().
 @code{.c}
 irvec_set_dvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @else
 @brief `0 <= i < n` の各添字で `irset_d(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irset_d() に従う。
 @code{.c}
 irvec_set_dvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @endif
 */
void irvec_set_dvec(int n, rmulti **y0, rmulti **y1, double *x0, double *x1)
{
  int i;
  for(i=0; i<n; i++){ irset_d(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irset_d(y0[i],y1[i],Z_R(x0[i]),Z_R(x1[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irset_d().
 @code{.c}
 irvec_set_zvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @else
 @brief `0 <= i < n` の各添字で `irset_d(y0[i],y1[i],Z_R(x0[i]),Z_R(x1[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irset_d() に従う。
 @code{.c}
 irvec_set_zvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_d()
 @endif
 */
void irvec_set_zvec(int n, rmulti **y0, rmulti **y1, dcomplex *x0, dcomplex *x1)
{
  int i;
  for(i=0; i<n; i++){ irset_d(y0[i],y1[i],Z_R(x0[i]),Z_R(x1[i])); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irset_r(y0[i],y1[i],C_R(x0[i]),C_R(x1[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irset_r().
 @code{.c}
 irvec_set_cvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_r()
 @else
 @brief `0 <= i < n` の各添字で `irset_r(y0[i],y1[i],C_R(x0[i]),C_R(x1[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irset_r() に従う。
 @code{.c}
 irvec_set_cvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_r()
 @endif
 */
void irvec_set_cvec(int n, rmulti **y0, rmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irset_r(y0[i],y1[i],C_R(x0[i]),C_R(x1[i])); }
}

// y=x
/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=0.5*(rget_d(x0[i])+rget_d(x1[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rget_d().
 @code{.c}
 dvec_set_irvec(n, y, x0, x1);
 @endcode
 @see rget_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=0.5*(rget_d(x0[i])+rget_d(x1[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rget_d() に従う。
 @code{.c}
 dvec_set_irvec(n, y, x0, x1);
 @endcode
 @see rget_d()
 @endif
 */
void dvec_set_irvec(int n, double *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=0.5*(rget_d(x0[i])+rget_d(x1[i])); }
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
 zvec_set_irvec(n, y, x0, x1);
 @endcode
 @see rget_d()
 @else
 @brief 各要素を変換して格納。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 zvec_set_irvec(n, y, x0, x1);
 @endcode
 @see rget_d()
 @endif
 */
void zvec_set_irvec(int n, dcomplex *y, rmulti **x0, rmulti **x1)
{
  double a;
  int i;
  for(i=0; i<n; i++){
    a=0.5*(rget_d(x0[i])+rget_d(x1[i]));
    Z_SET(y[i],a,0);
  }
}

///////////////////////////////////////////////////////////////////////

/** @* */
/** @} */
/** @name irmulti型ベクトルの型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=0.5*(rget_d(x0[i])+rget_d(x1[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rget_d().
 @code{.c}
 irvec_get_ivec(n, y, x0, x1);
 @endcode
 @see rget_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=0.5*(rget_d(x0[i])+rget_d(x1[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rget_d() に従う。
 @code{.c}
 irvec_get_ivec(n, y, x0, x1);
 @endcode
 @see rget_d()
 @endif
 */
void irvec_get_ivec(int n, int *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=0.5*(rget_d(x0[i])+rget_d(x1[i])); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=0.5*(rget_d(x0[i])+rget_d(x1[i]))`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow rget_d().
 @code{.c}
 irvec_get_dvec(n, y, x0, x1);
 @endcode
 @see rget_d()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=0.5*(rget_d(x0[i])+rget_d(x1[i]))` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは rget_d() に従う。
 @code{.c}
 irvec_get_dvec(n, y, x0, x1);
 @endcode
 @see rget_d()
 @endif
 */
void irvec_get_dvec(int n, double *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=0.5*(rget_d(x0[i])+rget_d(x1[i])); }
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
 irvec_get_svec(n, y, x0, x1, format, digits);
 @endcode
 @see rvec_get_prec_max(), irmr(), char_renew()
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
 irvec_get_svec(n, y, x0, x1, format, digits);
 @endcode
 @see rvec_get_prec_max(), irmr(), char_renew()
 @endif
 */
void irvec_get_svec(int n, char **y, rmulti **x0, rmulti **x1, char format, int digits)
{
  rmulti *mid=NULL,*rad=NULL;
  char f[1024],buf[1<<13];
  int i,p0,p1;
//  if(format=='e'){ mpfr_sprintf(f,"[%%+.%dR%c, %%+.%dR%c]",digits,format,digits,format); }
//  else           { mpfr_sprintf(f,"[%%.%dR%c, %%.%dR%c]",digits,format,digits,format); }
  if(format=='e'){ LIBIS_MPFR_FORMAT(f,"%%.%dRe|%%.1Re",digits); }
  else           { LIBIS_MPFR_FORMAT(f,"[%%.%dR%c, %%.%dR%c]",digits,format,digits,format);  }
  if(format=='e'){
    p0=rvec_get_prec_max(n, x0);
    p1=rvec_get_prec_max(n, x1);
    RA2p(mid,p0,p1); RA2p(rad,p0,p1);
    for(i=0; i<n; i++){
      irmr(mid,rad,x0[i],x1[i]);
      LIBIS_MPFR_FORMAT(buf,f,mid,rad);
      y[i]=char_renew(y[i],buf,NULL);
    }
    RF(mid); RF(rad);
  }else{
    for(i=0; i<n; i++){
      LIBIS_MPFR_FORMAT(buf,f,x0[i],x1[i]);
      y[i]=char_renew(y[i],buf,NULL);
    }
  }
}

/** @} */
/** @name irmulti型ベクトルの入出力に関する関数 */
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
 irvec_print(n, x0, x1, name, format, digits);
 @endcode
 @see svec_allocate(), irvec_get_svec(), svec_print(), svec_free()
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
 irvec_print(n, x0, x1, name, format, digits);
 @endcode
 @see svec_allocate(), irvec_get_svec(), svec_print(), svec_free()
 @endif
 */
void irvec_print(int n, rmulti **x0, rmulti **x1, char *name, char format, int digits)
{
  char **s=NULL;
  if(x0==NULL || x1==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=svec_allocate(n);
  irvec_get_svec(n,s,x0,x1,format,digits);
  svec_print(n,s,name);
  s=svec_free(n,s);
}


/** @} */
/** @name irmulti型ベクトルの型変換に関する関数 */
/** @{ */

/** @} */
/** @name irmulti型ベクトルに関する関数子 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `irset_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irset_r().
 @code{.c}
 irvec_copy_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_r()
 @else
 @brief コピー。`0 <= i < n` の各添字で `irset_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irset_r() に従う。
 @code{.c}
 irvec_copy_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irset_r()
 @endif
 */
void irvec_copy_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irset_r(y0[i],y1[i],x0[i],x1[i]); }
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
 irvec_mid_rad_irvec(n, xc, xr, x0, x1);
 @endcode
 @see get_round_mode(), set_round_mode(), rvec_sub_rvec_rvec(), rvec_mul_rvec_dscalar(), rvec_add_rvec_rvec()
 @else
 @brief 区間の中点と半径を計算。
 @param[in] n 寸法 n。
 @param[out] xc 結果 xc の格納先。
 @param[out] xr 結果 xr の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 丸めは get_round_mode(), MPFR_RNDU。 戻り値なし。
 @code{.c}
 irvec_mid_rad_irvec(n, xc, xr, x0, x1);
 @endcode
 @see get_round_mode(), set_round_mode(), rvec_sub_rvec_rvec(), rvec_mul_rvec_dscalar(), rvec_add_rvec_rvec()
 @endif
 */
void irvec_mid_rad_irvec(int n, rmulti **xc, rmulti **xr, rmulti **x0, rmulti **x1)
{
  mpfr_rnd_t mode;
  mode=get_round_mode();
  set_round_mode(MPFR_RNDU);  // up
  rvec_sub_rvec_rvec(n,xc,x1,x0);    // xc=x1-x0
  rvec_mul_rvec_dscalar(n,xc,xc,0.5); // xc=(x1-x0)/2
  rvec_add_rvec_rvec(n,xc,xc,x0);    // xc=(x1-x0)/2+x0
  rvec_sub_rvec_rvec(n,xr,xc,x0);    // xr=xc-x0
  set_round_mode(mode);       // back
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irintfloor_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irintfloor_r().
 @code{.c}
 irvec_intfloor_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irintfloor_r()
 @else
 @brief `0 <= i < n` の各添字で `irintfloor_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irintfloor_r() に従う。
 @code{.c}
 irvec_intfloor_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irintfloor_r()
 @endif
 */
void irvec_intfloor_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1){ int i; for(i=0; i<n; i++){ irintfloor_r(y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `irintceil_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irintceil_r().
 @code{.c}
 irvec_intceil_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irintceil_r()
 @else
 @brief `0 <= i < n` の各添字で `irintceil_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irintceil_r() に従う。
 @code{.c}
 irvec_intceil_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irintceil_r()
 @endif
 */
void irvec_intceil_irvec (int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1){ int i; for(i=0; i<n; i++){ irintceil_r (y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `irintround_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irintround_r().
 @code{.c}
 irvec_intround_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irintround_r()
 @else
 @brief `0 <= i < n` の各添字で `irintround_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irintround_r() に従う。
 @code{.c}
 irvec_intround_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irintround_r()
 @endif
 */
void irvec_intround_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1){ int i; for(i=0; i<n; i++){ irintround_r(y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `irinttrunc_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irinttrunc_r().
 @code{.c}
 irvec_inttrunc_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irinttrunc_r()
 @else
 @brief `0 <= i < n` の各添字で `irinttrunc_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irinttrunc_r() に従う。
 @code{.c}
 irvec_inttrunc_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irinttrunc_r()
 @endif
 */
void irvec_inttrunc_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1){ int i; for(i=0; i<n; i++){ irinttrunc_r(y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `irtrunc10_r(y0[i],y1[i],x0[i],x1[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irtrunc10_r().
 @code{.c}
 irvec_trunc10_irvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see irtrunc10_r()
 @else
 @brief `0 <= i < n` の各添字で `irtrunc10_r(y0[i],y1[i],x0[i],x1[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irtrunc10_r() に従う。
 @code{.c}
 irvec_trunc10_irvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see irtrunc10_r()
 @endif
 */
void irvec_trunc10_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, int digits){ int i; for(i=0; i<n; i++){ irtrunc10_r(y0[i],y1[i],x0[i],x1[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `irtrunc2_r(y0[i],y1[i],x0[i],x1[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irtrunc2_r().
 @code{.c}
 irvec_trunc2_irvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see irtrunc2_r()
 @else
 @brief `0 <= i < n` の各添字で `irtrunc2_r(y0[i],y1[i],x0[i],x1[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irtrunc2_r() に従う。
 @code{.c}
 irvec_trunc2_irvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see irtrunc2_r()
 @endif
 */
void irvec_trunc2_irvec (int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, int digits){ int i; for(i=0; i<n; i++){ irtrunc2_r (y0[i],y1[i],x0[i],x1[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `irtrunc10_r(y0[i],y1[i],x0[i],x1[i],digits[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] digits Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irtrunc10_r().
 @code{.c}
 irvec_trunc10_irvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see irtrunc10_r()
 @else
 @brief `0 <= i < n` の各添字で `irtrunc10_r(y0[i],y1[i],x0[i],x1[i],digits[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] digits 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irtrunc10_r() に従う。
 @code{.c}
 irvec_trunc10_irvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see irtrunc10_r()
 @endif
 */
void irvec_trunc10_irvec_dvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, double *digits){ int i; for(i=0; i<n; i++){ irtrunc10_r(y0[i],y1[i],x0[i],x1[i],digits[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `irtrunc2_r(y0[i],y1[i],x0[i],x1[i],digits[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] digits Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irtrunc2_r().
 @code{.c}
 irvec_trunc2_irvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see irtrunc2_r()
 @else
 @brief `0 <= i < n` の各添字で `irtrunc2_r(y0[i],y1[i],x0[i],x1[i],digits[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] digits 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irtrunc2_r() に従う。
 @code{.c}
 irvec_trunc2_irvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see irtrunc2_r()
 @endif
 */
void irvec_trunc2_irvec_dvec (int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, double *digits){ int i; for(i=0; i<n; i++){ irtrunc2_r (y0[i],y1[i],x0[i],x1[i],digits[i]); }}

/**
 @if en
 @brief Negation. For `0 <= i < n`, evaluate `irneg_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irneg_r().
 @code{.c}
 irvec_neg_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irneg_r()
 @else
 @brief 符号反転。`0 <= i < n` の各添字で `irneg_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irneg_r() に従う。
 @code{.c}
 irvec_neg_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irneg_r()
 @endif
 */
void irvec_neg_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irneg_r(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irpm(y0[i],y1[i],x[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irpm().
 @code{.c}
 irvec_pm_irvec(n, y0, y1, x);
 @endcode
 @see irpm()
 @else
 @brief `0 <= i < n` の各添字で `irpm(y0[i],y1[i],x[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irpm() に従う。
 @code{.c}
 irvec_pm_irvec(n, y0, y1, x);
 @endcode
 @see irpm()
 @endif
 */
void irvec_pm_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ irpm(y0[i],y1[i],x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `iradd_pm_rr(z0[i],z1[i],x0[i],x1[i],y[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iradd_pm_rr().
 @code{.c}
 irvec_add_pm_irvec(n, z0, z1, x0, x1, y);
 @endcode
 @see iradd_pm_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `iradd_pm_rr(z0[i],z1[i],x0[i],x1[i],y[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iradd_pm_rr() に従う。
 @code{.c}
 irvec_add_pm_irvec(n, z0, z1, x0, x1, y);
 @endcode
 @see iradd_pm_rr()
 @endif
 */
void irvec_add_pm_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ iradd_pm_rr(z0[i],z1[i],x0[i],x1[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irmid_r(y[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmid_r().
 @code{.c}
 irvec_get_rvec(n, y, x0, x1);
 @endcode
 @see irmid_r()
 @else
 @brief `0 <= i < n` の各添字で `irmid_r(y[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmid_r() に従う。
 @code{.c}
 irvec_get_rvec(n, y, x0, x1);
 @endcode
 @see irmid_r()
 @endif
 */
void irvec_get_rvec(int n, rmulti **y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irmid_r(y[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Convert midpoint to a complex value with zero imaginary part.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 irvec_get_cvec(n, y, x0, x1);
 @endcode
 @see irmid_r(), rset_d()
 @else
 @brief 中点を虚部ゼロの複素数に変換。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irvec_get_cvec(n, y, x0, x1);
 @endcode
 @see irmid_r(), rset_d()
 @endif
 */
void irvec_get_cvec(int n, cmulti **y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irmid_r(C_R(y[i]),x0[i],x1[i]); rset_d(C_I(y[i]),0); }
}

/**
 @if en
 @brief Midpoint and radius. For `0 <= i < n`, evaluate `irmr(mid[i],rad[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] mid Writable result storage.
 @param[out] rad Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmr().
 @code{.c}
 irvec_mr_irvec(n, mid, rad, x0, x1);
 @endcode
 @see irmr()
 @else
 @brief 中点と半径。`0 <= i < n` の各添字で `irmr(mid[i],rad[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] mid 書き込み可能な結果格納先。
 @param[out] rad 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmr() に従う。
 @code{.c}
 irvec_mr_irvec(n, mid, rad, x0, x1);
 @endcode
 @see irmr()
 @endif
 */
void irvec_mr_irvec(int n, rmulti **mid, rmulti **rad, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irmr(mid[i],rad[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Radius. For `0 <= i < n`, evaluate `irrad_r(rad[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] rad Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irrad_r().
 @code{.c}
 rvec_rad_irvec(n, rad, x0, x1);
 @endcode
 @see irrad_r()
 @else
 @brief 半径。`0 <= i < n` の各添字で `irrad_r(rad[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] rad 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irrad_r() に従う。
 @code{.c}
 rvec_rad_irvec(n, rad, x0, x1);
 @endcode
 @see irrad_r()
 @endif
 */
void rvec_rad_irvec(int n, rmulti **rad, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irrad_r(rad[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Midpoint. For `0 <= i < n`, evaluate `irmid_r(mid[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] mid Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmid_r().
 @code{.c}
 rvec_mid_irvec(n, mid, x0, x1);
 @endcode
 @see irmid_r()
 @else
 @brief 中点。`0 <= i < n` の各添字で `irmid_r(mid[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] mid 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmid_r() に従う。
 @code{.c}
 rvec_mid_irvec(n, mid, x0, x1);
 @endcode
 @see irmid_r()
 @endif
 */
void rvec_mid_irvec(int n, rmulti **mid, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irmid_r(mid[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irmag_r(mag[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] mag Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmag_r().
 @code{.c}
 rvec_mag_irvec(n, mag, x0, x1);
 @endcode
 @see irmag_r()
 @else
 @brief `0 <= i < n` の各添字で `irmag_r(mag[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] mag 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmag_r() に従う。
 @code{.c}
 rvec_mag_irvec(n, mag, x0, x1);
 @endcode
 @see irmag_r()
 @endif
 */
void rvec_mag_irvec(int n, rmulti **mag, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irmag_r(mag[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irmig_r(mig[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] mig Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmig_r().
 @code{.c}
 rvec_mig_irvec(n, mig, x0, x1);
 @endcode
 @see irmig_r()
 @else
 @brief `0 <= i < n` の各添字で `irmig_r(mig[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] mig 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmig_r() に従う。
 @code{.c}
 rvec_mig_irvec(n, mig, x0, x1);
 @endcode
 @see irmig_r()
 @endif
 */
void rvec_mig_irvec(int n, rmulti **mig, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irmig_r(mig[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `irsqrt_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irsqrt_r().
 @code{.c}
 irvec_sqrt_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irsqrt_r()
 @else
 @brief 平方根。`0 <= i < n` の各添字で `irsqrt_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irsqrt_r() に従う。
 @code{.c}
 irvec_sqrt_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irsqrt_r()
 @endif
 */
void irvec_sqrt_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irsqrt_r(y0[i],y1[i],x0[i],x1[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=iris_nan(x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iris_nan().
 @code{.c}
 isnan_irvec(n, y, x0, x1);
 @endcode
 @see iris_nan()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=iris_nan(x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iris_nan() に従う。
 @code{.c}
 isnan_irvec(n, y, x0, x1);
 @endcode
 @see iris_nan()
 @endif
 */
void isnan_irvec(int n, int *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=iris_nan(x0[i],x1[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=iris_inf(x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iris_inf().
 @code{.c}
 isinf_irvec(n, y, x0, x1);
 @endcode
 @see iris_inf()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=iris_inf(x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iris_inf() に従う。
 @code{.c}
 isinf_irvec(n, y, x0, x1);
 @endcode
 @see iris_inf()
 @endif
 */
void isinf_irvec(int n, int *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=iris_inf(x0[i],x1[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=iris_number(x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iris_number().
 @code{.c}
 isfinite_irvec(n, y, x0, x1);
 @endcode
 @see iris_number()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=iris_number(x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iris_number() に従う。
 @code{.c}
 isfinite_irvec(n, y, x0, x1);
 @endcode
 @see iris_number()
 @endif
 */
void isfinite_irvec(int n, int *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=iris_number(x0[i],x1[i]); }
  return;
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `iradd_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iradd_rr().
 @code{.c}
 irvec_add_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `iradd_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iradd_rr() に従う。
 @code{.c}
 irvec_add_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rr()
 @endif
 */
void irvec_add_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ iradd_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `iradd_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iradd_rd().
 @code{.c}
 irvec_add_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `iradd_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iradd_rd() に従う。
 @code{.c}
 irvec_add_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rd()
 @endif
 */
void irvec_add_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ iradd_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `iradd_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iradd_dr().
 @code{.c}
 irvec_add_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_dr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `iradd_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iradd_dr() に従う。
 @code{.c}
 irvec_add_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_dr()
 @endif
 */
void irvec_add_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1)
{
    int i;
    for(i=0; i<n; i++){ iradd_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `iradd_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iradd_rr().
 @code{.c}
 irvec_add_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `iradd_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iradd_rr() に従う。
 @code{.c}
 irvec_add_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rr()
 @endif
 */
void irvec_add_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ iradd_rr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `iradd_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iradd_rd().
 @code{.c}
 irvec_add_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `iradd_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iradd_rd() に従う。
 @code{.c}
 irvec_add_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rd()
 @endif
 */
void irvec_add_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ iradd_rd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `iradd_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iradd_dr().
 @code{.c}
 irvec_add_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_dr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `iradd_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iradd_dr() に従う。
 @code{.c}
 irvec_add_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_dr()
 @endif
 */
void irvec_add_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ iradd_dr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `iradd_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iradd_rr().
 @code{.c}
 irvec_add_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `iradd_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iradd_rr() に従う。
 @code{.c}
 irvec_add_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rr()
 @endif
 */
void irvec_add_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ iradd_rr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `iradd_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iradd_rd().
 @code{.c}
 irvec_add_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `iradd_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iradd_rd() に従う。
 @code{.c}
 irvec_add_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_rd()
 @endif
 */
void irvec_add_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ iradd_rd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `iradd_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow iradd_dr().
 @code{.c}
 irvec_add_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_dr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `iradd_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは iradd_dr() に従う。
 @code{.c}
 irvec_add_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see iradd_dr()
 @endif
 */
void irvec_add_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ iradd_dr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `irsub_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irsub_rr().
 @code{.c}
 irvec_sub_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `irsub_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irsub_rr() に従う。
 @code{.c}
 irvec_sub_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr()
 @endif
 */
void irvec_sub_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irsub_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `irsub_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irsub_rd().
 @code{.c}
 irvec_sub_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `irsub_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irsub_rd() に従う。
 @code{.c}
 irvec_sub_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rd()
 @endif
 */
void irvec_sub_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ irsub_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `irsub_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irsub_dr().
 @code{.c}
 irvec_sub_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_dr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `irsub_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irsub_dr() に従う。
 @code{.c}
 irvec_sub_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_dr()
 @endif
 */
void irvec_sub_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irsub_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `irsub_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irsub_rr().
 @code{.c}
 irvec_sub_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `irsub_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irsub_rr() に従う。
 @code{.c}
 irvec_sub_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr()
 @endif
 */
void irvec_sub_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ irsub_rr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `irsub_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irsub_rd().
 @code{.c}
 irvec_sub_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `irsub_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irsub_rd() に従う。
 @code{.c}
 irvec_sub_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rd()
 @endif
 */
void irvec_sub_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ irsub_rd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `irsub_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irsub_dr().
 @code{.c}
 irvec_sub_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_dr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `irsub_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irsub_dr() に従う。
 @code{.c}
 irvec_sub_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_dr()
 @endif
 */
void irvec_sub_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ irsub_dr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `irsub_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irsub_rr().
 @code{.c}
 irvec_sub_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `irsub_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irsub_rr() に従う。
 @code{.c}
 irvec_sub_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rr()
 @endif
 */
void irvec_sub_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irsub_rr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `irsub_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irsub_rd().
 @code{.c}
 irvec_sub_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `irsub_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irsub_rd() に従う。
 @code{.c}
 irvec_sub_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_rd()
 @endif
 */
void irvec_sub_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ irsub_rd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `irsub_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irsub_dr().
 @code{.c}
 irvec_sub_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_dr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `irsub_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irsub_dr() に従う。
 @code{.c}
 irvec_sub_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irsub_dr()
 @endif
 */
void irvec_sub_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irsub_dr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `irmul_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmul_rr().
 @code{.c}
 irvec_mul_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_rr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `irmul_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmul_rr() に従う。
 @code{.c}
 irvec_mul_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_rr()
 @endif
 */
void irvec_mul_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irmul_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `irmul_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmul_rd().
 @code{.c}
 irvec_mul_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_rd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `irmul_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmul_rd() に従う。
 @code{.c}
 irvec_mul_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_rd()
 @endif
 */
void irvec_mul_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ irmul_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `irmul_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmul_dr().
 @code{.c}
 irvec_mul_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_dr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `irmul_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmul_dr() に従う。
 @code{.c}
 irvec_mul_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_dr()
 @endif
 */
void irvec_mul_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irmul_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `irmul_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmul_rr().
 @code{.c}
 irvec_mul_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_rr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `irmul_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmul_rr() に従う。
 @code{.c}
 irvec_mul_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_rr()
 @endif
 */
void irvec_mul_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ irmul_rr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `irmul_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmul_rd().
 @code{.c}
 irvec_mul_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_rd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `irmul_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmul_rd() に従う。
 @code{.c}
 irvec_mul_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_rd()
 @endif
 */
void irvec_mul_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ irmul_rd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `irmul_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmul_dr().
 @code{.c}
 irvec_mul_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_dr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `irmul_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmul_dr() に従う。
 @code{.c}
 irvec_mul_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_dr()
 @endif
 */
void irvec_mul_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ irmul_dr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `irmul_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmul_rr().
 @code{.c}
 irvec_mul_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_rr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `irmul_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmul_rr() に従う。
 @code{.c}
 irvec_mul_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_rr()
 @endif
 */
void irvec_mul_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irmul_rr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `irmul_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmul_rd().
 @code{.c}
 irvec_mul_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_rd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `irmul_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmul_rd() に従う。
 @code{.c}
 irvec_mul_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_rd()
 @endif
 */
void irvec_mul_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ irmul_rd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `irmul_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmul_dr().
 @code{.c}
 irvec_mul_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_dr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `irmul_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmul_dr() に従う。
 @code{.c}
 irvec_mul_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmul_dr()
 @endif
 */
void irvec_mul_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irmul_dr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `irdiv_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irdiv_rr().
 @code{.c}
 irvec_div_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `irdiv_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irdiv_rr() に従う。
 @code{.c}
 irvec_div_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rr()
 @endif
 */
void irvec_div_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irdiv_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `irdiv_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irdiv_rd().
 @code{.c}
 irvec_div_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `irdiv_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irdiv_rd() に従う。
 @code{.c}
 irvec_div_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rd()
 @endif
 */
void irvec_div_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ irdiv_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `irdiv_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irdiv_dr().
 @code{.c}
 irvec_div_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_dr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `irdiv_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irdiv_dr() に従う。
 @code{.c}
 irvec_div_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_dr()
 @endif
 */
void irvec_div_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irdiv_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `irdiv_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irdiv_rr().
 @code{.c}
 irvec_div_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `irdiv_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irdiv_rr() に従う。
 @code{.c}
 irvec_div_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rr()
 @endif
 */
void irvec_div_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ irdiv_rr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `irdiv_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irdiv_rd().
 @code{.c}
 irvec_div_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `irdiv_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irdiv_rd() に従う。
 @code{.c}
 irvec_div_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rd()
 @endif
 */
void irvec_div_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ irdiv_rd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `irdiv_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irdiv_dr().
 @code{.c}
 irvec_div_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_dr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `irdiv_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irdiv_dr() に従う。
 @code{.c}
 irvec_div_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_dr()
 @endif
 */
void irvec_div_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ irdiv_dr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `irdiv_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irdiv_rr().
 @code{.c}
 irvec_div_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `irdiv_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irdiv_rr() に従う。
 @code{.c}
 irvec_div_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rr()
 @endif
 */
void irvec_div_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irdiv_rr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `irdiv_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irdiv_rd().
 @code{.c}
 irvec_div_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `irdiv_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irdiv_rd() に従う。
 @code{.c}
 irvec_div_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_rd()
 @endif
 */
void irvec_div_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ irdiv_rd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `irdiv_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Shared across iterations.
 @param[in] x1 Shared across iterations.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irdiv_dr().
 @code{.c}
 irvec_div_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_dr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `irdiv_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 全反復で共通の入力。
 @param[in] x1 全反復で共通の入力。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irdiv_dr() に従う。
 @code{.c}
 irvec_div_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irdiv_dr()
 @endif
 */
void irvec_div_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irdiv_dr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irmax2_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmax2_rr().
 @code{.c}
 irvec_max2_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmax2_rr()
 @else
 @brief `0 <= i < n` の各添字で `irmax2_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmax2_rr() に従う。
 @code{.c}
 irvec_max2_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmax2_rr()
 @endif
 */
void irvec_max2_irvec_irvec   (int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1){ int i;  for(i=0; i<n; i++){ irmax2_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `irmax2_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmax2_rr().
 @code{.c}
 irvec_max2_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmax2_rr()
 @else
 @brief `0 <= i < n` の各添字で `irmax2_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmax2_rr() に従う。
 @code{.c}
 irvec_max2_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmax2_rr()
 @endif
 */
void irvec_max2_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti  *y0, rmulti  *y1){ int i;  for(i=0; i<n; i++){ irmax2_rr(z0[i],z1[i],x0[i],x1[i],y0,   y1); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `irmin2_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmin2_rr().
 @code{.c}
 irvec_min2_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmin2_rr()
 @else
 @brief `0 <= i < n` の各添字で `irmin2_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmin2_rr() に従う。
 @code{.c}
 irvec_min2_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmin2_rr()
 @endif
 */
void irvec_min2_irvec_irvec   (int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1){ int i;  for(i=0; i<n; i++){ irmin2_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `irmin2_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irmin2_rr().
 @code{.c}
 irvec_min2_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmin2_rr()
 @else
 @brief `0 <= i < n` の各添字で `irmin2_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irmin2_rr() に従う。
 @code{.c}
 irvec_min2_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irmin2_rr()
 @endif
 */
void irvec_min2_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti  *y0, rmulti  *y1){ int i;  for(i=0; i<n; i++){ irmin2_rr(z0[i],z1[i],x0[i],x1[i],y0,   y1); }}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=irget_prec(x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irget_prec().
 @code{.c}
 irvec_get_prec(n, p, x0, x1);
 @endcode
 @see irget_prec()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=irget_prec(x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irget_prec() に従う。
 @code{.c}
 irvec_get_prec(n, p, x0, x1);
 @endcode
 @see irget_prec()
 @endif
 */
void irvec_get_prec(int n, int *p, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ p[i]=irget_prec(x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=irget_sgn(x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irget_sgn().
 @code{.c}
 irvec_get_sgn(n, p, x0, x1);
 @endcode
 @see irget_sgn()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=irget_sgn(x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irget_sgn() に従う。
 @code{.c}
 irvec_get_sgn(n, p, x0, x1);
 @endcode
 @see irget_sgn()
 @endif
 */
void irvec_get_sgn(int n, int *p, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ p[i]=irget_sgn(x0[i],x1[i]); }
}

/**
 @if en
 @brief Store the binary exponent of each interval midpoint.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irget_exp().
 @code{.c}
 irvec_get_exp(n, p, x0, x1);
 @endcode
 @see irget_exp()
 @else
 @brief 各区間の中点の二進指数を格納。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irget_exp() に従う。
 @code{.c}
 irvec_get_exp(n, p, x0, x1);
 @endcode
 @see irget_exp()
 @endif
 */
void irvec_get_exp(int n, int *p, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ p[i]=irget_exp(x0[i],x1[i]); }
}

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
 irsum_pow2_abs_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_d(), iradd_mul_rr()
 @else
 @brief 絶対値の二乗和。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irsum_pow2_abs_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_d(), iradd_mul_rr()
 @endif
 */
void irsum_pow2_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int i;
  irset_d(y0,y1,0,0);
  for(i=0; i<n; i++){ iradd_mul_rr(y0,y1,x0[i],x1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Absolute value. For `0 <= i < n`, evaluate `irabs_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Writable result storage.
 @param[out] y1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irabs_r().
 @code{.c}
 irvec_abs_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irabs_r()
 @else
 @brief 絶対値。`0 <= i < n` の各添字で `irabs_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 書き込み可能な結果格納先。
 @param[out] y1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irabs_r() に従う。
 @code{.c}
 irvec_abs_irvec(n, y0, y1, x0, x1);
 @endcode
 @see irabs_r()
 @endif
 */
void irvec_abs_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ irabs_r(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `irabs_sub_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z0 Writable result storage.
 @param[out] z1 Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow irabs_sub_rr().
 @code{.c}
 irvec_abs_sub_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irabs_sub_rr()
 @else
 @brief `0 <= i < n` の各添字で `irabs_sub_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z0 書き込み可能な結果格納先。
 @param[out] z1 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは irabs_sub_rr() に従う。
 @code{.c}
 irvec_abs_sub_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see irabs_sub_rr()
 @endif
 */
void irvec_abs_sub_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ irabs_sub_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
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
 irmax_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_r(), gt_irr()
 @else
 @brief 最大要素。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmax_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_r(), gt_irr()
 @endif
 */
void irmax_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int i;
  irset_r(y0,y1,x0[0],x1[0]);      // y=x[0]
  for(i=1; i<n; i++){
    if(gt_irr(x0[i],x1[i],y0,y1)){ // x[i]>y
      irset_r(y0,y1,x0[i],x1[i]);  // y=x[i]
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
 irmax_up_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_r(), gt_rr()
 @else
 @brief 最大値の上端。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmax_up_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_r(), gt_rr()
 @endif
 */
void irmax_up_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int i;
  irset_r(y0,y1,x0[0],x1[0]);      // y0=x0[0], y1=x1[0]
  for(i=1; i<n; i++){
    if(gt_rr(x1[i],y1)){            // x1[i]>y1
      irset_r(y0,y1,x0[i],x1[i]);  // y0=x0[i], y1=x1[i]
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
 irmax_down_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_r(), gt_rr()
 @else
 @brief 最大値の下端。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmax_down_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_r(), gt_rr()
 @endif
 */
void irmax_down_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int i;
  irset_r(y0,y1,x0[0],x1[0]);      // y0=x0[0], y1=x1[0]
  for(i=1; i<n; i++){
    if(gt_rr(x0[i],y0)){            // x0[i]>y0
      irset_r(y0,y1,x0[i],x1[i]);  // y0=x0[i], y1=x1[i]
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
 irmin_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_r(), lt_irr()
 @else
 @brief 最小要素。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmin_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_r(), lt_irr()
 @endif
 */
void irmin_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int i;
  irset_r(y0,y1,x0[0],x1[0]);      // y=x[0]
  for(i=1; i<n; i++){
    if(lt_irr(x0[i],x1[i],y0,y1)){ // x[i]<y
      irset_r(y0,y1,x0[i],x1[i]);  // y=x[i]
    }
  }
}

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
 irmin_up_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_r(), lt_rr()
 @else
 @brief 最小値の上端。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmin_up_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_r(), lt_rr()
 @endif
 */
void irmin_up_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int i;
  irset_r(y0,y1,x0[0],x1[0]);     // y0=x0[0], y1=x1[0]
  for(i=1; i<n; i++){
    if(lt_rr(x1[i],y1)){           // x0[i]<y0
      irset_r(y0,y1,x0[i],x1[i]); // y0=x0[i], y1=x1[i]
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
 irmin_down_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_r(), lt_rr()
 @else
 @brief 最小値の下端。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmin_down_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_r(), lt_rr()
 @endif
 */
void irmin_down_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int i;
  irset_r(y0,y1,x0[0],x1[0]);     // y0=x0[0], y1=x1[0]
  for(i=1; i<n; i++){
    if(lt_rr(x0[i],y0)){           // x0[i]<y0
      irset_r(y0,y1,x0[i],x1[i]); // y0=x0[i], y1=x1[i]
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
 irmax_up_abs_irvec(y0, y1, n, x0, x1);
 @endcode
 @see rget_prec(), rvec_allocate_prec(), irvec_abs_irvec(), irmax_up_irvec()
 @else
 @brief 絶対値の最大値の上限。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmax_up_abs_irvec(y0, y1, n, x0, x1);
 @endcode
 @see rget_prec(), rvec_allocate_prec(), irvec_abs_irvec(), irmax_up_irvec()
 @endif
 */
void irmax_up_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int prec;
  rmulti **ax0=NULL,**ax1=NULL;
  prec=MAX2(rget_prec(y0),rget_prec(y1));
  ax0=rvec_allocate_prec(n,prec);
  ax1=rvec_allocate_prec(n,prec);
  irvec_abs_irvec(n,ax0,ax1,x0,x1);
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
 irmin_down_abs_irvec(y0, y1, n, x0, x1);
 @endcode
 @see rget_prec(), rvec_allocate_prec(), irvec_abs_irvec(), irmin_down_irvec()
 @else
 @brief 絶対値の最小値の下限。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irmin_down_abs_irvec(y0, y1, n, x0, x1);
 @endcode
 @see rget_prec(), rvec_allocate_prec(), irvec_abs_irvec(), irmin_down_irvec()
 @endif
 */
void irmin_down_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int prec;
  rmulti **ax0=NULL,**ax1=NULL;
  prec=MAX2(rget_prec(y0),rget_prec(y1));
  ax0=rvec_allocate_prec(n,prec);
  ax1=rvec_allocate_prec(n,prec);
  irvec_abs_irvec(n,ax0,ax1,x0,x1);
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
 irsum_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_d(), iradd_rr()
 @else
 @brief 要素の総和。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 irsum_irvec(y0, y1, n, x0, x1);
 @endcode
 @see irset_d(), iradd_rr()
 @endif
 */
void irsum_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int i;
  irset_d(y0,y1,0,0);
  for(i=0; i<n; i++){ iradd_rr(y0,y1,y0,y1,x0[i],x1[i]); }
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
 irvec_mul_irmat_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see irset_d(), iradd_mul_rr(), irvec_copy_irvec()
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
 irvec_mul_irmat_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see irset_d(), iradd_mul_rr(), irvec_copy_irvec()
 @endif
 */
void irvec_mul_irmat_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1)
{
  int i,j;
  rmulti **z0=NULL,**z1=NULL;
  RVA(z0,y0,m); RVA(z1,y1,m);
  for(i=0; i<m; i++){
    irset_d(z0[i],z1[i],0,0);
    for(j=0; j<n; j++){
      iradd_mul_rr(z0[i],z1[i],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[j],x1[j]);
    }
  }
  irvec_copy_irvec(m,y0,y1,z0,z1);
  RVF(z0,m); RVF(z1,m);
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
 irvec_add_lintr(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see irset_r(), iradd_mul_rr(), irvec_copy_irvec()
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
 irvec_add_lintr(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see irset_r(), iradd_mul_rr(), irvec_copy_irvec()
 @endif
 */
void irvec_add_lintr(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1)
{
  int i,j;
  rmulti **z0=NULL,**z1=NULL;
  RVA(z0,y0,m); RVA(z1,y1,m);
  for(i=0; i<m; i++){
    irset_r(z0[i],z1[i],y0[i],y1[i]);
    for(j=0; j<n; j++){
      iradd_mul_rr(z0[i],z1[i],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[j],x1[j]);
    }
  }
  irvec_copy_irvec(m,y0,y1,z0,z1);
  RVF(z0,m); RVF(z1,m);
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
 irvec_sub_lintr(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see irset_r(), irsub_mul_rr(), irvec_copy_irvec()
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
 irvec_sub_lintr(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see irset_r(), irsub_mul_rr(), irvec_copy_irvec()
 @endif
 */
void irvec_sub_lintr(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1)
{
  int i,j;
  rmulti **z0=NULL,**z1=NULL;
  RVA(z0,y0,m); RVA(z1,y1,m);
  for(i=0; i<m; i++){
    irset_r(z0[i],z1[i],y0[i],y1[i]);
    for(j=0; j<n; j++){
      irsub_mul_rr(z0[i],z1[i],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[j],x1[j]);
    }
  }
  irvec_copy_irvec(m,y0,y1,z0,z1);
  RVF(z0,m); RVF(z1,m);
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
 irvec_lintr_t(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see irset_d(), iradd_mul_rr(), irvec_copy_irvec()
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
 irvec_lintr_t(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see irset_d(), iradd_mul_rr(), irvec_copy_irvec()
 @endif
 */
void irvec_lintr_t(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1)
{
  int i,j;
  rmulti **z0=NULL,**z1=NULL;
  RVA(z0,y0,n); RVA(z1,y1,n);
  for(j=0; j<n; j++){
    irset_d(z0[j],z1[j],0,0);
    for(i=0; i<m; i++){
      iradd_mul_rr(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  irvec_copy_irvec(n,y0,y1,z0,z1);
  RVF(z0,n); RVF(z1,n);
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
 irvec_add_lintr_t(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see irset_r(), iradd_mul_rr(), irvec_copy_irvec()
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
 irvec_add_lintr_t(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see irset_r(), iradd_mul_rr(), irvec_copy_irvec()
 @endif
 */
void irvec_add_lintr_t(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1)
{
  int i,j;
  rmulti **z0=NULL,**z1=NULL;
  RVA(z0,y0,n); RVA(z1,y1,n);
  for(j=0; j<n; j++){
    irset_r(z0[j],z1[j],y0[j],y1[j]);
    for(i=0; i<m; i++){
      iradd_mul_rr(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  irvec_copy_irvec(n,y0,y1,z0,z1);
  RVF(z0,n); RVF(z1,n);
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
 irvec_sub_lintr_t(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see irset_r(), irsub_mul_rr(), irvec_copy_irvec()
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
 irvec_sub_lintr_t(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see irset_r(), irsub_mul_rr(), irvec_copy_irvec()
 @endif
 */
void irvec_sub_lintr_t(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1)
{
  int i,j;
  rmulti **z0=NULL,**z1=NULL;
  RVA(z0,y0,n); RVA(z1,y1,n);
  for(j=0; j<n; j++){
    irset_r(z0[j],z1[j],y0[j],y1[j]);
    for(i=0; i<m; i++){
      irsub_mul_rr(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  irvec_copy_irvec(n,y0,y1,z0,z1);
  RVF(z0,n); RVF(z1,n);
}

/** @} */

///////////////////////////////////////////////////////////////////////
/**
 @name 比較関数
 */

/** @{ */

/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_irr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_irr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_irr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_irr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_irr()
 @endif
 */
void eq_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=eq_irr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_ird(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_ird() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_ird(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_ird() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_ird()
 @endif
 */
void eq_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=eq_ird(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_idr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_idr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_idr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_idr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_idr()
 @endif
 */
void eq_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=eq_idr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_irz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_irz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_irz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_irz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_irz()
 @endif
 */
void eq_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=eq_irz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_izr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_izr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_izr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_izr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_izr()
 @endif
 */
void eq_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=eq_izr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_irr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_irr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_irr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_irr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_irr()
 @endif
 */
void ne_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ne_irr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_ird(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_ird() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_ird(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_ird() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_ird()
 @endif
 */
void ne_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=ne_ird(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_idr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_idr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_idr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_idr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_idr()
 @endif
 */
void ne_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ne_idr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_irz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_irz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_irz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_irz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_irz()
 @endif
 */
void ne_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=ne_irz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_izr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_izr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_izr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_izr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_izr()
 @endif
 */
void ne_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ne_izr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_irr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_irr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_irr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_irr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_irr()
 @endif
 */
void gt_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=gt_irr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_ird(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_ird() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_ird(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_ird() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_ird()
 @endif
 */
void gt_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=gt_ird(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_idr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_idr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_idr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_idr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_idr()
 @endif
 */
void gt_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=gt_idr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_irz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_irz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_irz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_irz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_irz()
 @endif
 */
void gt_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=gt_irz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_izr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_izr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_izr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_izr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_izr()
 @endif
 */
void gt_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=gt_izr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_irr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_irr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_irr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_irr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_irr()
 @endif
 */
void ge_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ge_irr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_ird(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_ird() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_ird(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_ird() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_ird()
 @endif
 */
void ge_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=ge_ird(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_idr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_idr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_idr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_idr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_idr()
 @endif
 */
void ge_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ge_idr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_irz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_irz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_irz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_irz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_irz()
 @endif
 */
void ge_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=ge_irz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_izr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_izr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_izr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_izr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_izr()
 @endif
 */
void ge_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=ge_izr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_irr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_irr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_irr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_irr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_irr()
 @endif
 */
void lt_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=lt_irr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_ird(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_ird() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_ird(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_ird() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_ird()
 @endif
 */
void lt_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=lt_ird(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_idr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_idr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_idr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_idr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_idr()
 @endif
 */
void lt_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=lt_idr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_irz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_irz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_irz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_irz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_irz()
 @endif
 */
void lt_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=lt_irz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_izr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_izr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_izr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_izr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_izr()
 @endif
 */
void lt_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=lt_izr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_irr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_irr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_irr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_irr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_irr()
 @endif
 */
void le_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=le_irr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_ird(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_ird() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_ird(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_ird() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_ird()
 @endif
 */
void le_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=le_ird(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_idr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_idr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_idr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_idr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_idr()
 @endif
 */
void le_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=le_idr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_irz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_irz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_irz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_irz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_irz()
 @endif
 */
void le_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=le_irz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_izr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Input array indexed in the expression.
 @param[in] y1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_izr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_izr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 式中の添字で参照する入力配列。
 @param[in] y1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_izr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see le_izr()
 @endif
 */
void le_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=le_izr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_irr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_irr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_irr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_irr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_irr()
 @endif
 */
void eq_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=eq_irr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_ird(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_ird() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_ird(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_ird() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_ird()
 @endif
 */
void eq_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=eq_ird(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_idr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_idr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_idr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_idr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_idr()
 @endif
 */
void eq_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=eq_idr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_irz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_irz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_irz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_irz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_irz()
 @endif
 */
void eq_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=eq_irz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=eq_izr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. eq_izr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 eq_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=eq_izr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは eq_izr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 eq_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see eq_izr()
 @endif
 */
void eq_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=eq_izr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_irr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_irr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_irr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_irr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_irr()
 @endif
 */
void ne_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ne_irr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_ird(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_ird() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_ird(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_ird() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_ird()
 @endif
 */
void ne_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=ne_ird(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_idr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_idr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_idr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_idr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_idr()
 @endif
 */
void ne_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ne_idr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_irz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_irz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_irz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_irz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_irz()
 @endif
 */
void ne_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=ne_irz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ne_izr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ne_izr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ne_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ne_izr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ne_izr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ne_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ne_izr()
 @endif
 */
void ne_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ne_izr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_irr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_irr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_irr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_irr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_irr()
 @endif
 */
void gt_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=gt_irr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_ird(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_ird() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_ird(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_ird() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_ird()
 @endif
 */
void gt_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=gt_ird(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_idr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_idr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_idr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_idr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_idr()
 @endif
 */
void gt_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=gt_idr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_irz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_irz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_irz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_irz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_irz()
 @endif
 */
void gt_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=gt_irz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=gt_izr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. gt_izr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 gt_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=gt_izr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは gt_izr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 gt_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see gt_izr()
 @endif
 */
void gt_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=gt_izr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_irr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_irr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_irr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_irr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_irr()
 @endif
 */
void ge_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ge_irr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_ird(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_ird() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_ird(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_ird() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_ird()
 @endif
 */
void ge_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=ge_ird(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_idr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_idr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_idr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_idr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_idr()
 @endif
 */
void ge_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ge_idr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_irz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_irz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_irz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_irz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_irz()
 @endif
 */
void ge_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=ge_irz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=ge_izr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. ge_izr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 ge_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=ge_izr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは ge_izr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 ge_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see ge_izr()
 @endif
 */
void ge_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=ge_izr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_irr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_irr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_irr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_irr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_irr()
 @endif
 */
void lt_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=lt_irr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_ird(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_ird() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_ird(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_ird() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_ird()
 @endif
 */
void lt_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=lt_ird(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_idr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_idr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_idr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_idr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_idr()
 @endif
 */
void lt_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=lt_idr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_irz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_irz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_irz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_irz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_irz()
 @endif
 */
void lt_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=lt_irz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=lt_izr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. lt_izr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 lt_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=lt_izr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは lt_izr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 lt_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see lt_izr()
 @endif
 */
void lt_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=lt_izr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_irr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_irr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_irr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_irr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_irr()
 @endif
 */
void le_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=le_irr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_ird(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_ird() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_ird(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_ird() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_ird()
 @endif
 */
void le_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=le_ird(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_idr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_idr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_idr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_idr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_idr()
 @endif
 */
void le_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=le_idr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_irz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_irz() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_irz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_irz() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_irz()
 @endif
 */
void le_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=le_irz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=le_izr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @param[in] y0 Shared across iterations.
 @param[in] y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. le_izr() defines comparison and NaN handling. The mask is exact.
 @note Comparison uses interval midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 le_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=le_izr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @param[in] y0 全反復で共通の入力。
 @param[in] y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは le_izr() に従う。判定値の丸めなし。
 @note 区間の中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 le_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see le_izr()
 @endif
 */
void le_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=le_izr(x0[i],x1[i],y0,y1); }}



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
 int result = irvec_has_nan_finite(n, x0, x1, y0, y1);
 @endcode
 @see iris_nan(), iris_finite()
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
 int result = irvec_has_nan_finite(n, x0, x1, y0, y1);
 @endcode
 @see iris_nan(), iris_finite()
 @endif
 */
int irvec_has_nan_finite(int n, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ if(iris_nan(x0[i],x1[i]) && iris_finite(y0[i],y1[i])){ return 1; } }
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
 int result = irvec_has_nan_finite_finite(n, x0, x1, y0, y1, z0, z1);
 @endcode
 @see iris_nan(), iris_finite()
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
 int result = irvec_has_nan_finite_finite(n, x0, x1, y0, y1, z0, z1);
 @endcode
 @see iris_nan(), iris_finite()
 @endif
 */
int irvec_has_nan_finite_finite(int n, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1, rmulti **z0, rmulti **z1)
{
  int i;
  for(i=0; i<n; i++){ if(iris_nan(x0[i],x1[i]) && iris_finite(y0[i],y1[i]) && iris_finite(z0[i],z1[i])){ return 1; } }
  return 0;
}

/** @} */



///////////////////////////////////////////////////////////////////////
/**
 @name
 */

/** @{ */

/**
 @brief
 */

/** @} */


//EOF
