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

#include "libis_storage.h"

/**
 @file irvec.c
 @if en
 @brief Vector operations for multiple-precision real intervals.
 @see @ref irmulti.c, @ref irmat.c
 @else
 @brief 多倍長精度の実区間を用いたベクトル演算。
 @see @ref irmulti.c, @ref irmat.c
 @endif
 */

#define RA2p(X,P0,P1) ((X)=libis_rallocate_prec(MAX2(P0,P1)))
#define RA(X,Y)      ((X)=libis_rallocate_prec(libis_rget_prec(Y)))
#define RA2(X,Y0,Y1) ((X)=libis_rallocate_prec(MAX2(libis_rget_prec(Y0),libis_rget_prec(Y1))))
#define RAP(X,Z,N)   ((X)=libis_rallocate_prec(libis_rvec_get_prec_max(N,Z)))
#define RF(X)        ((X)=libis_rmfree(X))
#define RVA(X,Y,N)   { X=libis_rvec_allocate_prec(N,libis_rvec_get_prec_max(N,Y)); }
#define RVF(X,N)     { X=libis_rvec_free(N,X); }


/** @name irmulti型ベクトルの値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irset_d(y0[i],y1[i],0,0)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irset_d().
 @code{.c}
 libis_irvec_set_zeros(n, y0, y1);
 @endcode
 @see libis_irset_d()
 @else
 @brief `0 <= i < n` の各添字で `libis_irset_d(y0[i],y1[i],0,0)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irset_d() に従う。
 @code{.c}
 libis_irvec_set_zeros(n, y0, y1);
 @endcode
 @see libis_irset_d()
 @endif
 */
void libis_irvec_set_zeros(int n, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irset_d(y0[i],y1[i],0,0); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irset_s(y0[i],y1[i],x[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x NUL-terminated strings to parse.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irset_s().
 @code{.c}
 libis_irvec_set_svec(n, y0, y1, x);
 @endcode
 @see libis_irset_s()
 @else
 @brief `0 <= i < n` の各添字で `libis_irset_s(y0[i],y1[i],x[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x 読み取る NUL 終端文字列の配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irset_s() に従う。
 @code{.c}
 libis_irvec_set_svec(n, y0, y1, x);
 @endcode
 @see libis_irset_s()
 @endif
 */
void libis_irvec_set_svec(int n, rmulti **y0, rmulti **y1, char **x)
{
  int i;
  for(i=0; i<n; i++){ libis_irset_s(y0[i],y1[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irset_d(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irset_d().
 @code{.c}
 libis_irvec_set_ivec_ivec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @else
 @brief `0 <= i < n` の各添字で `libis_irset_d(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irset_d() に従う。
 @code{.c}
 libis_irvec_set_ivec_ivec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @endif
 */
void libis_irvec_set_ivec_ivec(int n, rmulti **y0, rmulti **y1, int *x0, int *x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irset_d(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irset_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irset_r().
 @code{.c}
 libis_irvec_set_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irset_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irset_r() に従う。
 @code{.c}
 libis_irvec_set_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_r()
 @endif
 */
void libis_irvec_set_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irset_r(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irmid_r(y[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y Interval midpoints.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmid_r().
 @code{.c}
 libis_rvec_set_irvec(n, y, x0, x1);
 @endcode
 @see libis_irmid_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irmid_r(y[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y 各区間の中点。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmid_r() に従う。
 @code{.c}
 libis_rvec_set_irvec(n, y, x0, x1);
 @endcode
 @see libis_irmid_r()
 @endif
 */
void libis_rvec_set_irvec(int n, rmulti **y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmid_r(y[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Store midpoints as complex values with zero imaginary part.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cvec_set_irvec(n, y, x0, x1);
 @endcode
 @see libis_irmid_r(), libis_rset_d()
 @else
 @brief 中点を虚部ゼロの複素数として格納する。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cvec_set_irvec(n, y, x0, x1);
 @endcode
 @see libis_irmid_r(), libis_rset_d()
 @endif
 */
void libis_cvec_set_irvec(int n, cmulti **y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmid_r(C_R(y[i]),x0[i],x1[i]); libis_rset_d(C_I(y[i]),0); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irset_d(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irset_d().
 @code{.c}
 libis_irvec_set_idvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @else
 @brief `0 <= i < n` の各添字で `libis_irset_d(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irset_d() に従う。
 @code{.c}
 libis_irvec_set_idvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @endif
 */
void libis_irvec_set_idvec(int n, rmulti **y0, rmulti **y1, double *x0, double *x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irset_d(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irset_d(y0[i],y1[i],Z_R(x0[i]),Z_R(x1[i]))`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irset_d().
 @code{.c}
 libis_irvec_set_izvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @else
 @brief `0 <= i < n` の各添字で `libis_irset_d(y0[i],y1[i],Z_R(x0[i]),Z_R(x1[i]))` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irset_d() に従う。
 @code{.c}
 libis_irvec_set_izvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_d()
 @endif
 */
void libis_irvec_set_izvec(int n, rmulti **y0, rmulti **y1, dcomplex *x0, dcomplex *x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irset_d(y0[i],y1[i],Z_R(x0[i]),Z_R(x1[i])); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irset_r(y0[i],y1[i],C_R(x0[i]),C_R(x1[i]))`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irset_r().
 @code{.c}
 libis_irvec_set_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irset_r(y0[i],y1[i],C_R(x0[i]),C_R(x1[i]))` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irset_r() に従う。
 @code{.c}
 libis_irvec_set_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_r()
 @endif
 */
void libis_irvec_set_icvec(int n, rmulti **y0, rmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irset_r(y0[i],y1[i],C_R(x0[i]),C_R(x1[i])); }
}

// y=x
/**
 @if en
 @brief Compute the midpoint in MPFR before conversion to double.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rget_d().
 @code{.c}
 libis_dvec_set_irvec(n, y, x0, x1);
 @endcode
 @see libis_rget_d()
 @else
 @brief 多倍長で中点を計算し、倍精度実数に変換。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rget_d() に従う。
 @code{.c}
 libis_dvec_set_irvec(n, y, x0, x1);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_dvec_set_irvec(int n, double *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0;i<n;i++){
    y[i]=libis_double_from_mid(x0[i],x1[i]);
  }
}

// y=x
/**
 @if en
 @brief Compute the midpoint in MPFR before conversion to double complex.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_zvec_set_irvec(n, y, x0, x1);
 @endcode
 @see libis_rget_d()
 @else
 @brief 多倍長で中点を計算し、倍精度複素数に変換。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_zvec_set_irvec(n, y, x0, x1);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_zvec_set_irvec(int n, dcomplex *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0;i<n;i++){
    Z_R(y[i])=libis_double_from_mid(x0[i],x1[i]);
    Z_I(y[i])=0;
  }
}

///////////////////////////////////////////////////////////////////////

/** @* */
/** @} */
/** @name irmulti型ベクトルの型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief Truncate the interval midpoint toward zero. Clamp to int range and map NaN to zero.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Supply n initialized endpoint pairs and a separate output array. Both addition and division use MPFR_RNDZ. No return value.
 @code{.c}
 libis_irvec_get_ivec(n, y, x0, x1);
 @endcode
 @else
 @brief 区間の中点をゼロ方向に丸める。int の範囲を超えれば端値、NaN は零。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 初期化済みの端点 n 組と独立した出力配列を用意する。加算・除算とも MPFR_RNDZ を使う。戻り値なし。
 @code{.c}
 libis_irvec_get_ivec(n, y, x0, x1);
 @endcode
 @endif
 */
void libis_irvec_get_ivec(int n, int *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0;i<n;i++){ y[i]=libis_int_from_mid(x0[i],x1[i]); }
}

/**
 @if en
 @brief Compute the midpoint in MPFR before conversion to double.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_rget_d().
 @code{.c}
 libis_irvec_get_dvec(n, y, x0, x1);
 @endcode
 @see libis_rget_d()
 @else
 @brief 多倍長で中点を計算し、倍精度実数に変換。
 @param[in] n i の反復数（非負）。
 @param[out] y 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_rget_d() に従う。
 @code{.c}
 libis_irvec_get_dvec(n, y, x0, x1);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_irvec_get_dvec(int n, double *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0;i<n;i++){
    y[i]=libis_double_from_mid(x0[i],x1[i]);
  }
}

/**
 @if en
 @brief Format entries as strings.
 @param[in] n Dimension n.
 @param[in,out] y Initial data and updated result.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @param[in] format e displays midpoint and radius per component, f and g display endpoints. Other codes select g. Rounded text need not enclose the input.
 @param[in] digits Negative counts select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 libis_irvec_get_svec(n, y, x0, x1, format, digits);
 @endcode
 @see libis_rvec_get_prec_max(), libis_irmr(), libis_char_renew()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] n 寸法 n。
 @param[in,out] y 初期値と更新後の値。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @param[in] format e は各成分の中点と半径、f と g は端点を表示する。その他は g。丸め後の表示は入力の包含を保証しない。
 @param[in] digits 負の場合は 6。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 libis_irvec_get_svec(n, y, x0, x1, format, digits);
 @endcode
 @see libis_rvec_get_prec_max(), libis_irmr(), libis_char_renew()
 @endif
 */
void libis_irvec_get_svec(int n, char **y, rmulti **x0, rmulti **x1, char format, int digits)
{
  if(n<=0) return;
  if(format!='e' && format!='f' && format!='g') format='g';
  if(digits<0) digits=6;
  rmulti *mid=NULL,*rad=NULL;
  char f[1024],buf[1<<13];
  int i,p0,p1;
  if(format=='e'){ LIBIS_MPFR_FORMAT(f,"%%.%dRe|%%.1Re",digits); }
  else           { LIBIS_MPFR_FORMAT(f,"[%%.%dR%c, %%.%dR%c]",digits,format,digits,format);  }
  if(format=='e'){
    p0=libis_rvec_get_prec_max(n, x0);
    p1=libis_rvec_get_prec_max(n, x1);
    RA2p(mid,p0,p1); RA2p(rad,p0,p1);
    for(i=0; i<n; i++){
      libis_irmr(mid,rad,x0[i],x1[i]);
      LIBIS_MPFR_FORMAT(buf,f,mid,rad);
      y[i]=libis_char_renew(y[i],buf,NULL);
    }
    RF(mid); RF(rad);
  }else{
    for(i=0; i<n; i++){
      LIBIS_MPFR_FORMAT(buf,f,x0[i],x1[i]);
      y[i]=libis_char_renew(y[i],buf,NULL);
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
 @param[in] format e displays midpoint and radius per component, f and g display endpoints. Other codes select g. Rounded text need not enclose the input.
 @param[in] digits Negative counts select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irvec_print(n, x0, x1, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_irvec_get_svec(), libis_svec_print(), libis_svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @param[in] name 表示名。
 @param[in] format e は各成分の中点と半径、f と g は端点を表示する。その他は g。丸め後の表示は入力の包含を保証しない。
 @param[in] digits 負の場合は 6。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irvec_print(n, x0, x1, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_irvec_get_svec(), libis_svec_print(), libis_svec_free()
 @endif
 */
void libis_irvec_print(int n, rmulti **x0, rmulti **x1, char *name, char format, int digits)
{
  char **s=NULL;
  if(x0==NULL || x1==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=libis_svec_allocate(n);
  libis_irvec_get_svec(n,s,x0,x1,format,digits);
  libis_svec_print(n,s,name);
  s=libis_svec_free(n,s);
}


/** @} */
/** @name irmulti型ベクトルの型変換に関する関数 */
/** @{ */

/** @} */
/** @name irmulti型ベクトルに関する関数子 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `libis_irset_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irset_r().
 @code{.c}
 libis_irvec_copy_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_r()
 @else
 @brief コピー。`0 <= i < n` の各添字で `libis_irset_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irset_r() に従う。
 @code{.c}
 libis_irvec_copy_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_r()
 @endif
 */
void libis_irvec_copy_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irset_r(y0[i],y1[i],x0[i],x1[i]); }
}


/**
 @if en
 @brief Compute midpoints and radii.
 @param[in] n Dimension n.
 @param[out] xc Result storage for xc.
 @param[out] xr Result storage for xr.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use separate initialized arrays of n elements. Each component follows libis_irmr(), with radius rounded up to cover both endpoints. No return value.
 @code{.c}
 libis_irvec_mid_rad_irvec(n, xc, xr, x0, x1);
 @endcode
 @see libis_irmr()
 @else
 @brief 区間の中点と半径を計算。
 @param[in] n 寸法 n。
 @param[out] xc 結果 xc の格納先。
 @param[out] xr 結果 xr の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 長さ n の初期化済み配列を別々に用意する。各成分は libis_irmr() に従い、両端を含むよう半径を上に丸める。戻り値なし。
 @code{.c}
 libis_irvec_mid_rad_irvec(n, xc, xr, x0, x1);
 @endcode
 @see libis_irmr()
 @endif
 */
void libis_irvec_mid_rad_irvec(int n, rmulti **xc, rmulti **xr, rmulti **x0, rmulti **x1)
{
  for(int i=0;i<n;i++){ libis_irmr(xc[i],xr[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irintfloor_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irintfloor_r().
 @code{.c}
 libis_irvec_intfloor_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irintfloor_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irintfloor_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irintfloor_r() に従う。
 @code{.c}
 libis_irvec_intfloor_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irintfloor_r()
 @endif
 */
void libis_irvec_intfloor_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1){ int i; for(i=0; i<n; i++){ libis_irintfloor_r(y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irintceil_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irintceil_r().
 @code{.c}
 libis_irvec_intceil_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irintceil_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irintceil_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irintceil_r() に従う。
 @code{.c}
 libis_irvec_intceil_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irintceil_r()
 @endif
 */
void libis_irvec_intceil_irvec (int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1){ int i; for(i=0; i<n; i++){ libis_irintceil_r (y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irintround_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irintround_r().
 @code{.c}
 libis_irvec_intround_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irintround_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irintround_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irintround_r() に従う。
 @code{.c}
 libis_irvec_intround_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irintround_r()
 @endif
 */
void libis_irvec_intround_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1){ int i; for(i=0; i<n; i++){ libis_irintround_r(y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irinttrunc_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irinttrunc_r().
 @code{.c}
 libis_irvec_inttrunc_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irinttrunc_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irinttrunc_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irinttrunc_r() に従う。
 @code{.c}
 libis_irvec_inttrunc_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irinttrunc_r()
 @endif
 */
void libis_irvec_inttrunc_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1){ int i; for(i=0; i<n; i++){ libis_irinttrunc_r(y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irtrunc10_r(y0[i],y1[i],x0[i],x1[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irtrunc10_r().
 @code{.c}
 libis_irvec_trunc10_irvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_irtrunc10_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irtrunc10_r(y0[i],y1[i],x0[i],x1[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irtrunc10_r() に従う。
 @code{.c}
 libis_irvec_trunc10_irvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_irtrunc10_r()
 @endif
 */
void libis_irvec_trunc10_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, int digits){ int i; for(i=0; i<n; i++){ libis_irtrunc10_r(y0[i],y1[i],x0[i],x1[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irtrunc2_r(y0[i],y1[i],x0[i],x1[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irtrunc2_r().
 @code{.c}
 libis_irvec_trunc2_irvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_irtrunc2_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irtrunc2_r(y0[i],y1[i],x0[i],x1[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irtrunc2_r() に従う。
 @code{.c}
 libis_irvec_trunc2_irvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_irtrunc2_r()
 @endif
 */
void libis_irvec_trunc2_irvec (int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, int digits){ int i; for(i=0; i<n; i++){ libis_irtrunc2_r (y0[i],y1[i],x0[i],x1[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irtrunc10_r(y0[i],y1[i],x0[i],x1[i],count)` with `count` obtained from digits[i] as described below.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] digits Counts truncated toward zero and clamped to int range. NaN gives zero.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irtrunc10_r().
 @code{.c}
 libis_irvec_trunc10_irvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_irtrunc10_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irtrunc10_r(y0[i],y1[i],x0[i],x1[i],count)` を実行する。count は下記の規則で digits[i] を整数化した値。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @param[in] digits 桁数はゼロ方向に丸めて int の範囲に制限。NaN は零。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irtrunc10_r() に従う。
 @code{.c}
 libis_irvec_trunc10_irvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_irtrunc10_r()
 @endif
 */
void libis_irvec_trunc10_irvec_dvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, double *digits){ int i; for(i=0; i<n; i++){ libis_irtrunc10_r(y0[i],y1[i],x0[i],x1[i],libis_int_from_double(digits[i])); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irtrunc2_r(y0[i],y1[i],x0[i],x1[i],count)` with `count` obtained from digits[i] as described below.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] digits Counts truncated toward zero and clamped to int range. NaN gives zero.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irtrunc2_r().
 @code{.c}
 libis_irvec_trunc2_irvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_irtrunc2_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irtrunc2_r(y0[i],y1[i],x0[i],x1[i],count)` を実行する。count は下記の規則で digits[i] を整数化した値。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @param[in] digits 桁数はゼロ方向に丸めて int の範囲に制限。NaN は零。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irtrunc2_r() に従う。
 @code{.c}
 libis_irvec_trunc2_irvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_irtrunc2_r()
 @endif
 */
void libis_irvec_trunc2_irvec_dvec (int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1, double *digits){ int i; for(i=0; i<n; i++){ libis_irtrunc2_r (y0[i],y1[i],x0[i],x1[i],libis_int_from_double(digits[i])); }}

/**
 @if en
 @brief Negation. For `0 <= i < n`, evaluate `libis_irneg_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irneg_r().
 @code{.c}
 libis_irvec_neg_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irneg_r()
 @else
 @brief 符号反転。`0 <= i < n` の各添字で `libis_irneg_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irneg_r() に従う。
 @code{.c}
 libis_irvec_neg_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irneg_r()
 @endif
 */
void libis_irvec_neg_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irneg_r(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irpm(y0[i],y1[i],x[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irpm().
 @code{.c}
 libis_irvec_pm_rvec(n, y0, y1, x);
 @endcode
 @see libis_irpm()
 @else
 @brief `0 <= i < n` の各添字で `libis_irpm(y0[i],y1[i],x[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irpm() に従う。
 @code{.c}
 libis_irvec_pm_rvec(n, y0, y1, x);
 @endcode
 @see libis_irpm()
 @endif
 */
void libis_irvec_pm_rvec(int n, rmulti **y0, rmulti **y1, rmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_irpm(y0[i],y1[i],x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_iradd_pm_rr(z0[i],z1[i],x0[i],x1[i],y[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iradd_pm_rr().
 @code{.c}
 libis_irvec_add_pm_rvec(n, z0, z1, x0, x1, y);
 @endcode
 @see libis_iradd_pm_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_iradd_pm_rr(z0[i],z1[i],x0[i],x1[i],y[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iradd_pm_rr() に従う。
 @code{.c}
 libis_irvec_add_pm_rvec(n, z0, z1, x0, x1, y);
 @endcode
 @see libis_iradd_pm_rr()
 @endif
 */
void libis_irvec_add_pm_rvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_iradd_pm_rr(z0[i],z1[i],x0[i],x1[i],y[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irmid_r(y[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y Interval midpoints.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmid_r().
 @code{.c}
 libis_irvec_get_rvec(n, y, x0, x1);
 @endcode
 @see libis_irmid_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irmid_r(y[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y 各区間の中点。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmid_r() に従う。
 @code{.c}
 libis_irvec_get_rvec(n, y, x0, x1);
 @endcode
 @see libis_irmid_r()
 @endif
 */
void libis_irvec_get_rvec(int n, rmulti **y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmid_r(y[i],x0[i],x1[i]); }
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
 libis_irvec_get_cvec(n, y, x0, x1);
 @endcode
 @see libis_irmid_r(), libis_rset_d()
 @else
 @brief 中点を虚部ゼロの複素数に変換。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irvec_get_cvec(n, y, x0, x1);
 @endcode
 @see libis_irmid_r(), libis_rset_d()
 @endif
 */
void libis_irvec_get_cvec(int n, cmulti **y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmid_r(C_R(y[i]),x0[i],x1[i]); libis_rset_d(C_I(y[i]),0); }
}

/**
 @if en
 @brief Midpoint and radius. For `0 <= i < n`, evaluate `libis_irmr(mid[i],rad[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] mid Midpoints.
 @param[out] rad Radii.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmr().
 @code{.c}
 libis_irvec_mr_irvec(n, mid, rad, x0, x1);
 @endcode
 @see libis_irmr()
 @else
 @brief 中点と半径。`0 <= i < n` の各添字で `libis_irmr(mid[i],rad[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] mid 各区間の中点。
 @param[out] rad 各区間の半径。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmr() に従う。
 @code{.c}
 libis_irvec_mr_irvec(n, mid, rad, x0, x1);
 @endcode
 @see libis_irmr()
 @endif
 */
void libis_irvec_mr_irvec(int n, rmulti **mid, rmulti **rad, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmr(mid[i],rad[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Radius. For `0 <= i < n`, evaluate `libis_irrad_r(rad[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] rad Radii.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irrad_r().
 @code{.c}
 libis_rvec_rad_irvec(n, rad, x0, x1);
 @endcode
 @see libis_irrad_r()
 @else
 @brief 半径。`0 <= i < n` の各添字で `libis_irrad_r(rad[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] rad 各区間の半径。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irrad_r() に従う。
 @code{.c}
 libis_rvec_rad_irvec(n, rad, x0, x1);
 @endcode
 @see libis_irrad_r()
 @endif
 */
void libis_rvec_rad_irvec(int n, rmulti **rad, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irrad_r(rad[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Midpoint. For `0 <= i < n`, evaluate `libis_irmid_r(mid[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] mid Midpoints.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmid_r().
 @code{.c}
 libis_rvec_mid_irvec(n, mid, x0, x1);
 @endcode
 @see libis_irmid_r()
 @else
 @brief 中点。`0 <= i < n` の各添字で `libis_irmid_r(mid[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] mid 各区間の中点。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmid_r() に従う。
 @code{.c}
 libis_rvec_mid_irvec(n, mid, x0, x1);
 @endcode
 @see libis_irmid_r()
 @endif
 */
void libis_rvec_mid_irvec(int n, rmulti **mid, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmid_r(mid[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irmag_r(mag[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] mag Upper bounds on magnitudes.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmag_r().
 @code{.c}
 libis_rvec_mag_irvec(n, mag, x0, x1);
 @endcode
 @see libis_irmag_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irmag_r(mag[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] mag 各区間の絶対値の上限。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmag_r() に従う。
 @code{.c}
 libis_rvec_mag_irvec(n, mag, x0, x1);
 @endcode
 @see libis_irmag_r()
 @endif
 */
void libis_rvec_mag_irvec(int n, rmulti **mag, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmag_r(mag[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irmig_r(mig[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] mig Lower bounds on magnitudes.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmig_r().
 @code{.c}
 libis_rvec_mig_irvec(n, mig, x0, x1);
 @endcode
 @see libis_irmig_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irmig_r(mig[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] mig 各区間の絶対値の下限。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmig_r() に従う。
 @code{.c}
 libis_rvec_mig_irvec(n, mig, x0, x1);
 @endcode
 @see libis_irmig_r()
 @endif
 */
void libis_rvec_mig_irvec(int n, rmulti **mig, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmig_r(mig[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Square root. For `0 <= i < n`, evaluate `libis_irsqrt_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irsqrt_r().
 @code{.c}
 libis_irvec_sqrt_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irsqrt_r()
 @else
 @brief 平方根。`0 <= i < n` の各添字で `libis_irsqrt_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irsqrt_r() に従う。
 @code{.c}
 libis_irvec_sqrt_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irsqrt_r()
 @endif
 */
void libis_irvec_sqrt_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irsqrt_r(y0[i],y1[i],x0[i],x1[i]); }
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_iris_nan(x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y Integer predicate results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iris_nan().
 @code{.c}
 libis_isnan_irvec(n, y, x0, x1);
 @endcode
 @see libis_iris_nan()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_iris_nan(x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y 各要素の判定結果。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iris_nan() に従う。
 @code{.c}
 libis_isnan_irvec(n, y, x0, x1);
 @endcode
 @see libis_iris_nan()
 @endif
 */
void libis_isnan_irvec(int n, int *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_iris_nan(x0[i],x1[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_iris_inf(x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y Integer predicate results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iris_inf().
 @code{.c}
 libis_isinf_irvec(n, y, x0, x1);
 @endcode
 @see libis_iris_inf()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_iris_inf(x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y 各要素の判定結果。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iris_inf() に従う。
 @code{.c}
 libis_isinf_irvec(n, y, x0, x1);
 @endcode
 @see libis_iris_inf()
 @endif
 */
void libis_isinf_irvec(int n, int *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_iris_inf(x0[i],x1[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_iris_number(x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y Integer predicate results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iris_number().
 @code{.c}
 libis_isfinite_irvec(n, y, x0, x1);
 @endcode
 @see libis_iris_number()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_iris_number(x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y 各要素の判定結果。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iris_number() に従う。
 @code{.c}
 libis_isfinite_irvec(n, y, x0, x1);
 @endcode
 @see libis_iris_number()
 @endif
 */
void libis_isfinite_irvec(int n, int *y, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_iris_number(x0[i],x1[i]); }
  return;
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_iradd_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iradd_rr().
 @code{.c}
 libis_irvec_add_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_iradd_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iradd_rr() に従う。
 @code{.c}
 libis_irvec_add_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rr()
 @endif
 */
void libis_irvec_add_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_iradd_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_iradd_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iradd_rd().
 @code{.c}
 libis_irvec_add_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_iradd_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iradd_rd() に従う。
 @code{.c}
 libis_irvec_add_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rd()
 @endif
 */
void libis_irvec_add_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_iradd_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_iradd_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iradd_dr().
 @code{.c}
 libis_irvec_add_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_dr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_iradd_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iradd_dr() に従う。
 @code{.c}
 libis_irvec_add_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_dr()
 @endif
 */
void libis_irvec_add_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1)
{
    int i;
    for(i=0; i<n; i++){ libis_iradd_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_iradd_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iradd_rr().
 @code{.c}
 libis_irvec_add_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_iradd_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iradd_rr() に従う。
 @code{.c}
 libis_irvec_add_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rr()
 @endif
 */
void libis_irvec_add_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_iradd_rr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_iradd_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iradd_rd().
 @code{.c}
 libis_irvec_add_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_iradd_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iradd_rd() に従う。
 @code{.c}
 libis_irvec_add_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rd()
 @endif
 */
void libis_irvec_add_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ libis_iradd_rd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_iradd_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iradd_dr().
 @code{.c}
 libis_irvec_add_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_dr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_iradd_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iradd_dr() に従う。
 @code{.c}
 libis_irvec_add_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_dr()
 @endif
 */
void libis_irvec_add_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_iradd_dr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_iradd_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iradd_rr().
 @code{.c}
 libis_irvec_add_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_iradd_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iradd_rr() に従う。
 @code{.c}
 libis_irvec_add_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rr()
 @endif
 */
void libis_irvec_add_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_iradd_rr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_iradd_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iradd_rd().
 @code{.c}
 libis_irvec_add_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_iradd_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iradd_rd() に従う。
 @code{.c}
 libis_irvec_add_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_rd()
 @endif
 */
void libis_irvec_add_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_iradd_rd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_iradd_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_iradd_dr().
 @code{.c}
 libis_irvec_add_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_dr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_iradd_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_iradd_dr() に従う。
 @code{.c}
 libis_irvec_add_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_iradd_dr()
 @endif
 */
void libis_irvec_add_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_iradd_dr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_irsub_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irsub_rr().
 @code{.c}
 libis_irvec_sub_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_irsub_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irsub_rr() に従う。
 @code{.c}
 libis_irvec_sub_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr()
 @endif
 */
void libis_irvec_sub_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irsub_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_irsub_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irsub_rd().
 @code{.c}
 libis_irvec_sub_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_irsub_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irsub_rd() に従う。
 @code{.c}
 libis_irvec_sub_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rd()
 @endif
 */
void libis_irvec_sub_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irsub_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_irsub_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irsub_dr().
 @code{.c}
 libis_irvec_sub_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_dr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_irsub_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irsub_dr() に従う。
 @code{.c}
 libis_irvec_sub_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_dr()
 @endif
 */
void libis_irvec_sub_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irsub_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_irsub_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irsub_rr().
 @code{.c}
 libis_irvec_sub_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_irsub_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irsub_rr() に従う。
 @code{.c}
 libis_irvec_sub_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr()
 @endif
 */
void libis_irvec_sub_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irsub_rr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_irsub_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irsub_rd().
 @code{.c}
 libis_irvec_sub_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_irsub_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irsub_rd() に従う。
 @code{.c}
 libis_irvec_sub_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rd()
 @endif
 */
void libis_irvec_sub_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irsub_rd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_irsub_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irsub_dr().
 @code{.c}
 libis_irvec_sub_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_dr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_irsub_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irsub_dr() に従う。
 @code{.c}
 libis_irvec_sub_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_dr()
 @endif
 */
void libis_irvec_sub_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irsub_dr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_irsub_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irsub_rr().
 @code{.c}
 libis_irvec_sub_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_irsub_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irsub_rr() に従う。
 @code{.c}
 libis_irvec_sub_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rr()
 @endif
 */
void libis_irvec_sub_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irsub_rr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_irsub_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irsub_rd().
 @code{.c}
 libis_irvec_sub_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_irsub_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irsub_rd() に従う。
 @code{.c}
 libis_irvec_sub_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_rd()
 @endif
 */
void libis_irvec_sub_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irsub_rd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_irsub_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irsub_dr().
 @code{.c}
 libis_irvec_sub_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_dr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_irsub_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irsub_dr() に従う。
 @code{.c}
 libis_irvec_sub_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irsub_dr()
 @endif
 */
void libis_irvec_sub_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irsub_dr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_irmul_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmul_rr().
 @code{.c}
 libis_irvec_mul_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_rr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_irmul_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmul_rr() に従う。
 @code{.c}
 libis_irvec_mul_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_rr()
 @endif
 */
void libis_irvec_mul_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmul_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_irmul_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmul_rd().
 @code{.c}
 libis_irvec_mul_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_rd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_irmul_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmul_rd() に従う。
 @code{.c}
 libis_irvec_mul_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_rd()
 @endif
 */
void libis_irvec_mul_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmul_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_irmul_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmul_dr().
 @code{.c}
 libis_irvec_mul_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_dr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_irmul_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmul_dr() に従う。
 @code{.c}
 libis_irvec_mul_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_dr()
 @endif
 */
void libis_irvec_mul_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmul_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_irmul_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmul_rr().
 @code{.c}
 libis_irvec_mul_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_rr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_irmul_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmul_rr() に従う。
 @code{.c}
 libis_irvec_mul_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_rr()
 @endif
 */
void libis_irvec_mul_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmul_rr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_irmul_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmul_rd().
 @code{.c}
 libis_irvec_mul_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_rd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_irmul_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmul_rd() に従う。
 @code{.c}
 libis_irvec_mul_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_rd()
 @endif
 */
void libis_irvec_mul_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmul_rd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_irmul_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmul_dr().
 @code{.c}
 libis_irvec_mul_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_dr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_irmul_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmul_dr() に従う。
 @code{.c}
 libis_irvec_mul_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_dr()
 @endif
 */
void libis_irvec_mul_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmul_dr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_irmul_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmul_rr().
 @code{.c}
 libis_irvec_mul_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_rr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_irmul_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmul_rr() に従う。
 @code{.c}
 libis_irvec_mul_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_rr()
 @endif
 */
void libis_irvec_mul_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmul_rr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_irmul_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmul_rd().
 @code{.c}
 libis_irvec_mul_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_rd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_irmul_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmul_rd() に従う。
 @code{.c}
 libis_irvec_mul_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_rd()
 @endif
 */
void libis_irvec_mul_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmul_rd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_irmul_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmul_dr().
 @code{.c}
 libis_irvec_mul_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_dr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_irmul_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmul_dr() に従う。
 @code{.c}
 libis_irvec_mul_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmul_dr()
 @endif
 */
void libis_irvec_mul_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmul_dr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_irdiv_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irdiv_rr().
 @code{.c}
 libis_irvec_div_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_irdiv_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irdiv_rr() に従う。
 @code{.c}
 libis_irvec_div_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rr()
 @endif
 */
void libis_irvec_div_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irdiv_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_irdiv_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irdiv_rd().
 @code{.c}
 libis_irvec_div_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_irdiv_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irdiv_rd() に従う。
 @code{.c}
 libis_irvec_div_irvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rd()
 @endif
 */
void libis_irvec_div_irvec_idvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irdiv_rd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_irdiv_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irdiv_dr().
 @code{.c}
 libis_irvec_div_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_dr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_irdiv_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irdiv_dr() に従う。
 @code{.c}
 libis_irvec_div_idvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_dr()
 @endif
 */
void libis_irvec_div_idvec_irvec(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irdiv_dr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_irdiv_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irdiv_rr().
 @code{.c}
 libis_irvec_div_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_irdiv_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irdiv_rr() に従う。
 @code{.c}
 libis_irvec_div_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rr()
 @endif
 */
void libis_irvec_div_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irdiv_rr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_irdiv_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irdiv_rd().
 @code{.c}
 libis_irvec_div_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_irdiv_rd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irdiv_rd() に従う。
 @code{.c}
 libis_irvec_div_irvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rd()
 @endif
 */
void libis_irvec_div_irvec_idscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irdiv_rd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_irdiv_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irdiv_dr().
 @code{.c}
 libis_irvec_div_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_dr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_irdiv_dr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irdiv_dr() に従う。
 @code{.c}
 libis_irvec_div_idvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_dr()
 @endif
 */
void libis_irvec_div_idvec_irscalar(int n, rmulti **z0, rmulti **z1, double *x0, double *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irdiv_dr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_irdiv_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irdiv_rr().
 @code{.c}
 libis_irvec_div_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_irdiv_rr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irdiv_rr() に従う。
 @code{.c}
 libis_irvec_div_irscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rr()
 @endif
 */
void libis_irvec_div_irscalar_irvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irdiv_rr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_irdiv_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irdiv_rd().
 @code{.c}
 libis_irvec_div_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_irdiv_rd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irdiv_rd() に従う。
 @code{.c}
 libis_irvec_div_irscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_rd()
 @endif
 */
void libis_irvec_div_irscalar_idvec(int n, rmulti **z0, rmulti **z1, rmulti *x0, rmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irdiv_rd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_irdiv_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irdiv_dr().
 @code{.c}
 libis_irvec_div_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_dr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_irdiv_dr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irdiv_dr() に従う。
 @code{.c}
 libis_irvec_div_idscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irdiv_dr()
 @endif
 */
void libis_irvec_div_idscalar_irvec(int n, rmulti **z0, rmulti **z1, double x0, double x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irdiv_dr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irmax2_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmax2_rr().
 @code{.c}
 libis_irvec_max2_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmax2_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_irmax2_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmax2_rr() に従う。
 @code{.c}
 libis_irvec_max2_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmax2_rr()
 @endif
 */
void libis_irvec_max2_irvec_irvec   (int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1){ int i;  for(i=0; i<n; i++){ libis_irmax2_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irmax2_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmax2_rr().
 @code{.c}
 libis_irvec_max2_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmax2_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_irmax2_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmax2_rr() に従う。
 @code{.c}
 libis_irvec_max2_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmax2_rr()
 @endif
 */
void libis_irvec_max2_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti  *y0, rmulti  *y1){ int i;  for(i=0; i<n; i++){ libis_irmax2_rr(z0[i],z1[i],x0[i],x1[i],y0,   y1); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irmin2_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmin2_rr().
 @code{.c}
 libis_irvec_min2_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmin2_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_irmin2_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmin2_rr() に従う。
 @code{.c}
 libis_irvec_min2_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmin2_rr()
 @endif
 */
void libis_irvec_min2_irvec_irvec   (int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1){ int i;  for(i=0; i<n; i++){ libis_irmin2_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irmin2_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmin2_rr().
 @code{.c}
 libis_irvec_min2_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmin2_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_irmin2_rr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmin2_rr() に従う。
 @code{.c}
 libis_irvec_min2_irvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irmin2_rr()
 @endif
 */
void libis_irvec_min2_irvec_irscalar(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti  *y0, rmulti  *y1){ int i;  for(i=0; i<n; i++){ libis_irmin2_rr(z0[i],z1[i],x0[i],x1[i],y0,   y1); }}

/////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=libis_irget_prec(x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] p Precisions in bits.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irget_prec().
 @code{.c}
 libis_irvec_get_prec(n, p, x0, x1);
 @endcode
 @see libis_irget_prec()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=libis_irget_prec(x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] p 各要素の精度（ビット数）。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irget_prec() に従う。
 @code{.c}
 libis_irvec_get_prec(n, p, x0, x1);
 @endcode
 @see libis_irget_prec()
 @endif
 */
void libis_irvec_get_prec(int n, int *p, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ p[i]=libis_irget_prec(x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=libis_irget_mid_sgn(x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] p Signs of the real midpoints.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irget_mid_sgn().
 @code{.c}
 libis_irvec_get_mid_sgn(n, p, x0, x1);
 @endcode
 @see libis_irget_mid_sgn()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=libis_irget_mid_sgn(x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] p 中点の実部の符号。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irget_mid_sgn() に従う。
 @code{.c}
 libis_irvec_get_mid_sgn(n, p, x0, x1);
 @endcode
 @see libis_irget_mid_sgn()
 @endif
 */
void libis_irvec_get_mid_sgn(int n, int *p, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ p[i]=libis_irget_mid_sgn(x0[i],x1[i]); }
}

/**
 @if en
 @brief Store the binary exponent of each interval midpoint.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] p Writable result storage.
 @param[in] x0 Input array indexed in the expression.
 @param[in] x1 Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irget_mid_exp().
 @code{.c}
 libis_irvec_get_mid_exp(n, p, x0, x1);
 @endcode
 @see libis_irget_mid_exp()
 @else
 @brief 各区間の中点の二進指数を格納。
 @param[in] n i の反復数（非負）。
 @param[out] p 書き込み可能な結果格納先。
 @param[in] x0 式中の添字で参照する入力配列。
 @param[in] x1 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irget_mid_exp() に従う。
 @code{.c}
 libis_irvec_get_mid_exp(n, p, x0, x1);
 @endcode
 @see libis_irget_mid_exp()
 @endif
 */
void libis_irvec_get_mid_exp(int n, int *p, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ p[i]=libis_irget_mid_exp(x0[i],x1[i]); }
}

/**
 @if en
 @brief Sum interval squares, using zero as the lower bound of squares spanning zero.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Dimension n.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irsum_pow2_abs_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_d(), libis_irpow_ri(), libis_iradd_rr()
 @else
 @brief 区間の二乗和を求める。零を含む区間は二乗の下限を零とする。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irsum_pow2_abs_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_d(), libis_irpow_ri(), libis_iradd_rr()
 @endif
 */
void libis_irsum_pow2_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  rmulti *lo=libis_rallocate_prec(libis_rget_prec(y0));
  rmulti *hi=libis_rallocate_prec(libis_rget_prec(y1));
  libis_irset_d(y0,y1,0,0);
  for(int i=0;i<n;i++){
    libis_irpow_ri(lo,hi,x0[i],x1[i],2);
    libis_iradd_rr(y0,y1,y0,y1,lo,hi);
  }
  libis_rmfree(lo);
  libis_rmfree(hi);
}

/**
 @if en
 @brief Absolute value. For `0 <= i < n`, evaluate `libis_irabs_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irabs_r().
 @code{.c}
 libis_irvec_abs_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irabs_r()
 @else
 @brief 絶対値。`0 <= i < n` の各添字で `libis_irabs_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irabs_r() に従う。
 @code{.c}
 libis_irvec_abs_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irabs_r()
 @endif
 */
void libis_irvec_abs_irvec(int n, rmulti **y0, rmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irabs_r(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irabs_sub_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irabs_sub_rr().
 @code{.c}
 libis_irvec_abs_sub_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irabs_sub_rr()
 @else
 @brief `0 <= i < n` の各添字で `libis_irabs_sub_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irabs_sub_rr() に従う。
 @code{.c}
 libis_irvec_abs_sub_irvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irabs_sub_rr()
 @endif
 */
void libis_irvec_abs_sub_irvec_irvec(int n, rmulti **z0, rmulti **z1, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irabs_sub_rr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Select the first interval with the largest computed midpoint before rounding its endpoints for output.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irmax_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_r(), libis_gt_irr()
 @else
 @brief 計算した中点が最大の最初の区間を選び、その後で出力精度に丸める。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmax_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_r(), libis_gt_irr()
 @endif
 */
void libis_irmax_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int best=0;
  for(int i=1;i<n;i++){
    if(libis_gt_irr(x0[i],x1[i],x0[best],x1[best])) best=i;
  }
  libis_irset_r(y0,y1,x0[best],x1[best]);
}

/**
 @if en
 @brief For n > 0 select the first interval with the largest upper endpoint before output rounding.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irmax_up_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_r(), libis_gt_rr()
 @else
 @brief n > 0 とし、出力丸めの前に上端が最大の最初の区間を選ぶ。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmax_up_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_r(), libis_gt_rr()
 @endif
 */
void libis_irmax_up_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int best=0;
  for(int i=1;i<n;i++){
    if(libis_gt_rr(x1[i],x1[best])) best=i;
  }
  libis_irset_r(y0,y1,x0[best],x1[best]);
}

/**
 @if en
 @brief For n > 0 select the first interval with the largest lower endpoint before output rounding.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irmax_down_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_r(), libis_gt_rr()
 @else
 @brief n > 0 とし、出力丸めの前に下端が最大の最初の区間を選ぶ。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmax_down_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_r(), libis_gt_rr()
 @endif
 */
void libis_irmax_down_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int best=0;
  for(int i=1;i<n;i++){
    if(libis_gt_rr(x0[i],x0[best])) best=i;
  }
  libis_irset_r(y0,y1,x0[best],x1[best]);
}

/**
 @if en
 @brief Select the first interval with the smallest computed midpoint before rounding its endpoints for output.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irmin_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_r(), libis_lt_irr()
 @else
 @brief 計算した中点が最小の最初の区間を選び、その後で出力精度に丸める。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmin_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_r(), libis_lt_irr()
 @endif
 */
void libis_irmin_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int best=0;
  for(int i=1;i<n;i++){
    if(libis_lt_irr(x0[i],x1[i],x0[best],x1[best])) best=i;
  }
  libis_irset_r(y0,y1,x0[best],x1[best]);
}

/**
 @if en
 @brief For n > 0 select the first interval with the smallest upper endpoint before output rounding.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irmin_up_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_r(), libis_lt_rr()
 @else
 @brief n > 0 とし、出力丸めの前に上端が最小の最初の区間を選ぶ。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmin_up_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_r(), libis_lt_rr()
 @endif
 */
void libis_irmin_up_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int best=0;
  for(int i=1;i<n;i++){
    if(libis_lt_rr(x1[i],x1[best])) best=i;
  }
  libis_irset_r(y0,y1,x0[best],x1[best]);
}

/**
 @if en
 @brief For n > 0 select the first interval with the smallest lower endpoint before output rounding.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irmin_down_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_r(), libis_lt_rr()
 @else
 @brief n > 0 とし、出力丸めの前に下端が最小の最初の区間を選ぶ。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmin_down_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_r(), libis_lt_rr()
 @endif
 */
void libis_irmin_down_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int best=0;
  for(int i=1;i<n;i++){
    if(libis_lt_rr(x0[i],x0[best])) best=i;
  }
  libis_irset_r(y0,y1,x0[best],x1[best]);
}

/**
 @if en
 @brief Return both endpoints of the first magnitude interval with the largest upper endpoint.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irmax_up_abs_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_rget_prec(), libis_rvec_allocate_prec(), libis_irvec_abs_irvec(), libis_irmax_up_irvec()
 @else
 @brief 絶対値を表す区間のうち、上端が最大の最初の区間の両端を格納する。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmax_up_abs_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_rget_prec(), libis_rvec_allocate_prec(), libis_irvec_abs_irvec(), libis_irmax_up_irvec()
 @endif
 */
void libis_irmax_up_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int prec;
  rmulti **ax0=NULL,**ax1=NULL;
  prec=MAX2(libis_rget_prec(y0),libis_rget_prec(y1));
  ax0=libis_rvec_allocate_prec(n,prec);
  ax1=libis_rvec_allocate_prec(n,prec);
  libis_irvec_abs_irvec(n,ax0,ax1,x0,x1);
  libis_irmax_up_irvec(y0,y1,n,ax0,ax1);
  RVF(ax0,n); RVF(ax1,n);
}

/**
 @if en
 @brief Return both endpoints of the first magnitude interval with the smallest lower endpoint.
 @param[out] y0 Lower result bounds.
 @param[out] y1 Upper result bounds.
 @param[in] n Positive element count.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irmin_down_abs_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_rget_prec(), libis_rvec_allocate_prec(), libis_irvec_abs_irvec(), libis_irmin_down_irvec()
 @else
 @brief 絶対値を表す区間のうち、下端が最小の最初の区間の両端を格納する。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmin_down_abs_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_rget_prec(), libis_rvec_allocate_prec(), libis_irvec_abs_irvec(), libis_irmin_down_irvec()
 @endif
 */
void libis_irmin_down_abs_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int prec;
  rmulti **ax0=NULL,**ax1=NULL;
  prec=MAX2(libis_rget_prec(y0),libis_rget_prec(y1));
  ax0=libis_rvec_allocate_prec(n,prec);
  ax1=libis_rvec_allocate_prec(n,prec);
  libis_irvec_abs_irvec(n,ax0,ax1,x0,x1);
  libis_irmin_down_irvec(y0,y1,n,ax0,ax1);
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
 libis_irsum_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_d(), libis_iradd_rr()
 @else
 @brief 要素の総和。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irsum_irvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_d(), libis_iradd_rr()
 @endif
 */
void libis_irsum_irvec(rmulti *y0, rmulti *y1, int n, rmulti **x0, rmulti **x1)
{
  int i;
  libis_irset_d(y0,y1,0,0);
  for(i=0; i<n; i++){ libis_iradd_rr(y0,y1,y0,y1,x0[i],x1[i]); }
}

/**
 @if en
 @brief Matrix-vector operation `y = A x`.
 @param[in] m Row count of A. The lengths of x and y are n, m respectively.
 @param[in] n Column count of A.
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
 libis_irvec_mul_irmat_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_irset_d(), libis_iradd_mul_rr(), libis_irvec_copy_irvec()
 @else
 @brief 行列ベクトル演算 `y = A x`。
 @param[in] m A の行数。x と y の長さはそれぞれ n, m。
 @param[in] n A の列数。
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
 libis_irvec_mul_irmat_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_irset_d(), libis_iradd_mul_rr(), libis_irvec_copy_irvec()
 @endif
 */
void libis_irvec_mul_irmat_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1)
{
  int i,j;
  rmulti **z0=NULL,**z1=NULL;
  RVA(z0,y0,m); RVA(z1,y1,m);
  for(i=0; i<m; i++){
    libis_irset_d(z0[i],z1[i],0,0);
    for(j=0; j<n; j++){
      libis_iradd_mul_rr(z0[i],z1[i],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[j],x1[j]);
    }
  }
  libis_irvec_copy_irvec(m,y0,y1,z0,z1);
  RVF(z0,m); RVF(z1,m);
}

/**
 @if en
 @brief Matrix-vector operation `y += A x`.
 @param[in] m Row count of A. The lengths of x and y are n, m respectively.
 @param[in] n Column count of A.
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
 libis_irvec_add_mul_irmat_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_iradd_mul_rr(), libis_irvec_copy_irvec()
 @else
 @brief 行列ベクトル演算 `y += A x`。
 @param[in] m A の行数。x と y の長さはそれぞれ n, m。
 @param[in] n A の列数。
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
 libis_irvec_add_mul_irmat_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_iradd_mul_rr(), libis_irvec_copy_irvec()
 @endif
 */
void libis_irvec_add_mul_irmat_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1)
{
  int i,j;
  rmulti **z0=NULL,**z1=NULL;
  RVA(z0,y0,m); RVA(z1,y1,m);
  for(i=0; i<m; i++){
    libis_irset_r(z0[i],z1[i],y0[i],y1[i]);
    for(j=0; j<n; j++){
      libis_iradd_mul_rr(z0[i],z1[i],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[j],x1[j]);
    }
  }
  libis_irvec_copy_irvec(m,y0,y1,z0,z1);
  RVF(z0,m); RVF(z1,m);
}

/**
 @if en
 @brief Matrix-vector operation `y -= A x`.
 @param[in] m Row count of A. The lengths of x and y are n, m respectively.
 @param[in] n Column count of A.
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
 libis_irvec_sub_mul_irmat_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_irsub_mul_rr(), libis_irvec_copy_irvec()
 @else
 @brief 行列ベクトル演算 `y -= A x`。
 @param[in] m A の行数。x と y の長さはそれぞれ n, m。
 @param[in] n A の列数。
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
 libis_irvec_sub_mul_irmat_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_irsub_mul_rr(), libis_irvec_copy_irvec()
 @endif
 */
void libis_irvec_sub_mul_irmat_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1)
{
  int i,j;
  rmulti **z0=NULL,**z1=NULL;
  RVA(z0,y0,m); RVA(z1,y1,m);
  for(i=0; i<m; i++){
    libis_irset_r(z0[i],z1[i],y0[i],y1[i]);
    for(j=0; j<n; j++){
      libis_irsub_mul_rr(z0[i],z1[i],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[j],x1[j]);
    }
  }
  libis_irvec_copy_irvec(m,y0,y1,z0,z1);
  RVF(z0,m); RVF(z1,m);
}

/**
 @if en
 @brief Matrix-vector operation `y = A^T x`.
 @param[in] m Row count of A. The lengths of x and y are m, n respectively.
 @param[in] n Column count of A.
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
 libis_irvec_mul_irmat_t_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_irset_d(), libis_iradd_mul_rr(), libis_irvec_copy_irvec()
 @else
 @brief 行列ベクトル演算 `y = A^T x`。
 @param[in] m A の行数。x と y の長さはそれぞれ m, n。
 @param[in] n A の列数。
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
 libis_irvec_mul_irmat_t_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_irset_d(), libis_iradd_mul_rr(), libis_irvec_copy_irvec()
 @endif
 */
void libis_irvec_mul_irmat_t_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1)
{
  int i,j;
  rmulti **z0=NULL,**z1=NULL;
  RVA(z0,y0,n); RVA(z1,y1,n);
  for(j=0; j<n; j++){
    libis_irset_d(z0[j],z1[j],0,0);
    for(i=0; i<m; i++){
      libis_iradd_mul_rr(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  libis_irvec_copy_irvec(n,y0,y1,z0,z1);
  RVF(z0,n); RVF(z1,n);
}

/**
 @if en
 @brief Matrix-vector operation `y += A^T x`.
 @param[in] m Row count of A. The lengths of x and y are m, n respectively.
 @param[in] n Column count of A.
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
 libis_irvec_add_mul_irmat_t_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_iradd_mul_rr(), libis_irvec_copy_irvec()
 @else
 @brief 行列ベクトル演算 `y += A^T x`。
 @param[in] m A の行数。x と y の長さはそれぞれ m, n。
 @param[in] n A の列数。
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
 libis_irvec_add_mul_irmat_t_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_iradd_mul_rr(), libis_irvec_copy_irvec()
 @endif
 */
void libis_irvec_add_mul_irmat_t_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1)
{
  int i,j;
  rmulti **z0=NULL,**z1=NULL;
  RVA(z0,y0,n); RVA(z1,y1,n);
  for(j=0; j<n; j++){
    libis_irset_r(z0[j],z1[j],y0[j],y1[j]);
    for(i=0; i<m; i++){
      libis_iradd_mul_rr(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  libis_irvec_copy_irvec(n,y0,y1,z0,z1);
  RVF(z0,n); RVF(z1,n);
}

/**
 @if en
 @brief Matrix-vector operation `y -= A^T x`.
 @param[in] m Row count of A. The lengths of x and y are m, n respectively.
 @param[in] n Column count of A.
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
 libis_irvec_sub_mul_irmat_t_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_irsub_mul_rr(), libis_irvec_copy_irvec()
 @else
 @brief 行列ベクトル演算 `y -= A^T x`。
 @param[in] m A の行数。x と y の長さはそれぞれ m, n。
 @param[in] n A の列数。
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
 libis_irvec_sub_mul_irmat_t_irvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_irset_r(), libis_irsub_mul_rr(), libis_irvec_copy_irvec()
 @endif
 */
void libis_irvec_sub_mul_irmat_t_irvec(int m, int n, rmulti **y0, rmulti **y1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **x0, rmulti **x1)
{
  int i,j;
  rmulti **z0=NULL,**z1=NULL;
  RVA(z0,y0,n); RVA(z1,y1,n);
  for(j=0; j<n; j++){
    libis_irset_r(z0[j],z1[j],y0[j],y1[j]);
    for(i=0; i<m; i++){
      libis_irsub_mul_rr(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  libis_irvec_copy_irvec(n,y0,y1,z0,z1);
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
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_irr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_irr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_eq_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_irr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_irr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_eq_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_irr()
 @endif
 */
void libis_eq_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_irr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_ird(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_ird() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_eq_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_ird(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_ird() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_eq_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_ird()
 @endif
 */
void libis_eq_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_ird(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_idr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_idr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_eq_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_idr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_idr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_eq_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_idr()
 @endif
 */
void libis_eq_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_idr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_irz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_irz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_irz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_irz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_irz()
 @endif
 */
void libis_eq_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_irz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_izr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_izr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_izr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_izr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_izr()
 @endif
 */
void libis_eq_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_izr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_irr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_irr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ne_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_irr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_irr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ne_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_irr()
 @endif
 */
void libis_ne_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_irr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_ird(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_ird() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ne_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_ird(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_ird() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ne_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_ird()
 @endif
 */
void libis_ne_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_ird(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_idr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_idr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ne_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_idr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_idr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ne_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_idr()
 @endif
 */
void libis_ne_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_idr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_irz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_irz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_irz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_irz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_irz()
 @endif
 */
void libis_ne_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_irz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_izr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_izr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_izr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_izr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_izr()
 @endif
 */
void libis_ne_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_izr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_irr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_irr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_gt_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_irr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_irr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_gt_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_irr()
 @endif
 */
void libis_gt_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_irr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_ird(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_ird() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_gt_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_ird(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_ird() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_gt_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_ird()
 @endif
 */
void libis_gt_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_ird(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_idr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_idr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_gt_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_idr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_idr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_gt_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_idr()
 @endif
 */
void libis_gt_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_idr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_irz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_irz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_irz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_irz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_irz()
 @endif
 */
void libis_gt_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_irz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_izr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_izr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_izr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_izr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_izr()
 @endif
 */
void libis_gt_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_izr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_irr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_irr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ge_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_irr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_irr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ge_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irr()
 @endif
 */
void libis_ge_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_irr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_ird(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_ird() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ge_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_ird(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_ird() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ge_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_ird()
 @endif
 */
void libis_ge_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_ird(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_idr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_idr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ge_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_idr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_idr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ge_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_idr()
 @endif
 */
void libis_ge_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_idr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_irz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_irz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_irz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_irz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irz()
 @endif
 */
void libis_ge_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_irz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_izr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_izr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_izr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_izr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_izr()
 @endif
 */
void libis_ge_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_izr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_irr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_irr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_lt_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_irr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_irr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_lt_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_irr()
 @endif
 */
void libis_lt_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_irr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_ird(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_ird() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_lt_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_ird(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_ird() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_lt_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_ird()
 @endif
 */
void libis_lt_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_ird(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_idr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_idr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_lt_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_idr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_idr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_lt_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_idr()
 @endif
 */
void libis_lt_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_idr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_irz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_irz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_irz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_irz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_irz()
 @endif
 */
void libis_lt_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_irz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_izr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_izr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_izr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_izr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_izr()
 @endif
 */
void libis_lt_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_izr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_irr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_irr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_le_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_irr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_irr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_le_irvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_irr()
 @endif
 */
void libis_le_irvec_irvec(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_irr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_ird(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_ird() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_le_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_ird(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_ird() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_le_irvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_ird()
 @endif
 */
void libis_le_irvec_idvec(int n, int *z, rmulti  **x0, rmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_ird(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_idr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_idr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_le_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_idr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_idr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_le_idvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_idr()
 @endif
 */
void libis_le_idvec_irvec(int n, int *z, double   *x0, double   *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_idr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_irz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_irz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_irz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_irz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_irvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_irz()
 @endif
 */
void libis_le_irvec_izvec(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_irz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_izr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_izr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_izr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_izr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_izvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_izr()
 @endif
 */
void libis_le_izvec_irvec(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_izr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_irr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_irr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_eq_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_irr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_irr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_eq_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_irr()
 @endif
 */
void libis_eq_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_irr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_ird(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_ird() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_eq_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_ird(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_ird() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_eq_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_ird()
 @endif
 */
void libis_eq_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_ird(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_idr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_idr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_eq_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_idr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_idr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_eq_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_idr()
 @endif
 */
void libis_eq_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_idr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_irz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_irz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_irz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_irz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_irz()
 @endif
 */
void libis_eq_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_irz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_izr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_izr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_izr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_izr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_izr()
 @endif
 */
void libis_eq_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_izr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_irr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_irr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ne_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_irr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_irr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ne_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_irr()
 @endif
 */
void libis_ne_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_irr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_ird(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_ird() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ne_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_ird(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_ird() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ne_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_ird()
 @endif
 */
void libis_ne_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_ird(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_idr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_idr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ne_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_idr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_idr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ne_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_idr()
 @endif
 */
void libis_ne_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_idr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_irz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_irz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_irz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_irz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_irz()
 @endif
 */
void libis_ne_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_irz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_izr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_izr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_izr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_izr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_izr()
 @endif
 */
void libis_ne_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_izr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_irr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_irr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_gt_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_irr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_irr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_gt_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_irr()
 @endif
 */
void libis_gt_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_irr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_ird(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_ird() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_gt_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_ird(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_ird() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_gt_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_ird()
 @endif
 */
void libis_gt_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_ird(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_idr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_idr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_gt_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_idr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_idr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_gt_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_idr()
 @endif
 */
void libis_gt_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_idr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_irz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_irz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_irz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_irz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_irz()
 @endif
 */
void libis_gt_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_irz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_izr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_izr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_izr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_izr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_izr()
 @endif
 */
void libis_gt_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_izr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_irr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_irr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ge_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_irr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_irr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ge_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irr()
 @endif
 */
void libis_ge_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_irr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_ird(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_ird() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ge_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_ird(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_ird() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ge_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_ird()
 @endif
 */
void libis_ge_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_ird(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_idr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_idr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_ge_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_idr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_idr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_ge_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_idr()
 @endif
 */
void libis_ge_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_idr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_irz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_irz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_irz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_irz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irz()
 @endif
 */
void libis_ge_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_irz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_izr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_izr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_izr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_izr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_izr()
 @endif
 */
void libis_ge_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_izr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_irr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_irr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_lt_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_irr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_irr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_lt_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_irr()
 @endif
 */
void libis_lt_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_irr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_ird(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_ird() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_lt_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_ird(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_ird() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_lt_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_ird()
 @endif
 */
void libis_lt_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_ird(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_idr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_idr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_lt_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_idr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_idr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_lt_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_idr()
 @endif
 */
void libis_lt_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_idr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_irz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_irz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_irz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_irz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_irz()
 @endif
 */
void libis_lt_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_irz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_izr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_izr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_izr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_izr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_izr()
 @endif
 */
void libis_lt_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_izr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_irr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_irr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_le_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_irr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_irr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_irr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_le_irvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_irr()
 @endif
 */
void libis_le_irvec_irscalar(int n, int *z, rmulti  **x0, rmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_irr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_ird(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_ird() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_le_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_ird()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_ird(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_ird() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_le_irvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_ird()
 @endif
 */
void libis_le_irvec_idscalar(int n, int *z, rmulti  **x0, rmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_ird(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_idr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_idr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints.
 @code{.c}
 libis_le_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_idr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_idr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_idr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。
 @code{.c}
 libis_le_idvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_idr()
 @endif
 */
void libis_le_idvec_irscalar(int n, int *z, double   *x0, double   *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_idr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_irz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_irz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_irz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_irz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_irz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_irvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_irz()
 @endif
 */
void libis_le_irvec_izscalar(int n, int *z, rmulti  **x0, rmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_irz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_izr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_izr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_izr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_izr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_izr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_izvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_izr()
 @endif
 */
void libis_le_izvec_irscalar(int n, int *z, dcomplex *x0, dcomplex *x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_izr(x0[i],x1[i],y0,y1); }}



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
 @return 1 if any index meets the condition, otherwise 0.
 @details Supply n initialized entries for each bound.
 @code{.c}
 int result = libis_irvec_has_nan_finite(n, x0, x1, y0, y1);
 @endcode
 @see libis_iris_nan(), libis_iris_finite()
 @else
 @brief x が NaN で y が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @param[in] y0 下端。
 @param[in] y1 上端。
 @return 条件を満たす添字があれば 1、なければ 0。
 @details 各端点の配列に n 個の初期化済み要素を用意する。
 @code{.c}
 int result = libis_irvec_has_nan_finite(n, x0, x1, y0, y1);
 @endcode
 @see libis_iris_nan(), libis_iris_finite()
 @endif
 */
int libis_irvec_has_nan_finite(int n, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ if(libis_iris_nan(x0[i],x1[i]) && libis_iris_finite(y0[i],y1[i])){ return 1; } }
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
 @return 1 if any index meets the condition, otherwise 0.
 @details Supply n initialized entries for each bound.
 @code{.c}
 int result = libis_irvec_has_nan_finite_finite(n, x0, x1, y0, y1, z0, z1);
 @endcode
 @see libis_iris_nan(), libis_iris_finite()
 @else
 @brief x が NaN で y と z が有限となる組を検出。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @param[in] y0 下端。
 @param[in] y1 上端。
 @param[in] z0 入力 z0。
 @param[in] z1 入力 z1。
 @return 条件を満たす添字があれば 1、なければ 0。
 @details 各端点の配列に n 個の初期化済み要素を用意する。
 @code{.c}
 int result = libis_irvec_has_nan_finite_finite(n, x0, x1, y0, y1, z0, z1);
 @endcode
 @see libis_iris_nan(), libis_iris_finite()
 @endif
 */
int libis_irvec_has_nan_finite_finite(int n, rmulti **x0, rmulti **x1, rmulti **y0, rmulti **y1, rmulti **z0, rmulti **z1)
{
  int i;
  for(i=0; i<n; i++){ if(libis_iris_nan(x0[i],x1[i]) && libis_iris_finite(y0[i],y1[i]) && libis_iris_finite(z0[i],z1[i])){ return 1; } }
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
