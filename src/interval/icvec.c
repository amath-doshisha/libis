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

#include "libis_storage.h"

/**
 @file icvec.c
 @if en
 @brief Vector operations for multiple-precision complex intervals.
 @see @ref icmulti.c, @ref icmat.c
 @else
 @brief 多倍長精度の複素区間を用いたベクトル演算。
 @see @ref icmulti.c, @ref icmat.c
 @endif
 */

#define RA(X,P)    ((X)=libis_rallocate_prec(P))
#define RF(X)      ((X)=libis_rmfree(X))
#define CA(X,P)    ((X)=libis_callocate_prec(P))
#define CA2p(X,P0,P1) ((X)=libis_callocate_prec(MAX2(P0,P1)))
#define CF(X)      ((X)=libis_cmfree(X))
#define CVA(X,N,P) { X=libis_cvec_allocate_prec(N,P); }
#define CVF(X,N)   { X=libis_cvec_free(N,X); }
#define RVA(X,Y,N) { X=libis_rvec_allocate_prec(N,libis_rvec_get_prec_max(N,Y)); }
#define RVF(X,N)   { X=libis_rvec_free(N,X); }

/** @name icmulti型ベクトルの値の設定に関する関数 */
/** @{ */


/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icset_s(y0[i],y1[i],x[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x NUL-terminated strings to parse.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_s().
 @code{.c}
 libis_icvec_set_svec(n, y0, y1, x);
 @endcode
 @see libis_icset_s()
 @else
 @brief `0 <= i < n` の各添字で `libis_icset_s(y0[i],y1[i],x[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x 読み取る NUL 終端文字列の配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_s() に従う。
 @code{.c}
 libis_icvec_set_svec(n, y0, y1, x);
 @endcode
 @see libis_icset_s()
 @endif
 */
void libis_icvec_set_svec(int n, cmulti **y0, cmulti **y1, char **x)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_s(y0[i],y1[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icset_d(y0[i],y1[i],x[i],x[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x Integers defining point intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_d().
 @code{.c}
 libis_icvec_set_ivec(n, y0, y1, x);
 @endcode
 @see libis_icset_d()
 @else
 @brief `0 <= i < n` の各添字で `libis_icset_d(y0[i],y1[i],x[i],x[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x 一点区間を定める整数の配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_d() に従う。
 @code{.c}
 libis_icvec_set_ivec(n, y0, y1, x);
 @endcode
 @see libis_icset_d()
 @endif
 */
void libis_icvec_set_ivec(int n, cmulti **y0, cmulti **y1, int *x)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_d(y0[i],y1[i],x[i],x[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icset_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_c().
 @code{.c}
 libis_icvec_set_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_icset_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_c() に従う。
 @code{.c}
 libis_icvec_set_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_c()
 @endif
 */
void libis_icvec_set_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_c(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icset_d(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_d().
 @code{.c}
 libis_icvec_set_idvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_d()
 @else
 @brief `0 <= i < n` の各添字で `libis_icset_d(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_d() に従う。
 @code{.c}
 libis_icvec_set_idvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_d()
 @endif
 */
void libis_icvec_set_idvec(int n, cmulti **y0, cmulti **y1, double *x0, double *x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_d(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icset_z(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_z().
 @code{.c}
 libis_icvec_set_izvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_z()
 @else
 @brief `0 <= i < n` の各添字で `libis_icset_z(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_z() に従う。
 @code{.c}
 libis_icvec_set_izvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_z()
 @endif
 */
void libis_icvec_set_izvec(int n, cmulti **y0, cmulti **y1, dcomplex *x0, dcomplex *x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_z(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icset_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_r().
 @code{.c}
 libis_icvec_set_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_icset_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_r() に従う。
 @code{.c}
 libis_icvec_set_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_r()
 @endif
 */
void libis_icvec_set_irvec(int n, cmulti **y0, cmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_r(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irmid_r(y[i],C_R(x0[i]),C_R(x1[i]))`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y Midpoints of the real parts.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmid_r().
 @code{.c}
 libis_rvec_set_icvec(n, y, x0, x1);
 @endcode
 @see libis_irmid_r()
 @else
 @brief `0 <= i < n` の各添字で `libis_irmid_r(y[i],C_R(x0[i]),C_R(x1[i]))` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y 実部の中点。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmid_r() に従う。
 @code{.c}
 libis_rvec_set_icvec(n, y, x0, x1);
 @endcode
 @see libis_irmid_r()
 @endif
 */
void libis_rvec_set_icvec(int n, rmulti **y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmid_r(y[i],C_R(x0[i]),C_R(x1[i])); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icmid_c(y[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y Interval midpoints.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmid_c().
 @code{.c}
 libis_cvec_set_icvec(n, y, x0, x1);
 @endcode
 @see libis_icmid_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_icmid_c(y[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y 各区間の中点。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmid_c() に従う。
 @code{.c}
 libis_cvec_set_icvec(n, y, x0, x1);
 @endcode
 @see libis_icmid_c()
 @endif
 */
void libis_cvec_set_icvec(int n, cmulti **y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmid_c(y[i],x0[i],x1[i]); }
}


/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icset_dz(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_dz().
 @code{.c}
 libis_icvec_set_dvec_zvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_dz()
 @else
 @brief `0 <= i < n` の各添字で `libis_icset_dz(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_dz() に従う。
 @code{.c}
 libis_icvec_set_dvec_zvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_dz()
 @endif
 */
void libis_icvec_set_dvec_zvec(int n, cmulti **y0, cmulti **y1, double *x0, dcomplex *x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_dz(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icset_zd(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_zd().
 @code{.c}
 libis_icvec_set_zvec_dvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_zd()
 @else
 @brief `0 <= i < n` の各添字で `libis_icset_zd(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_zd() に従う。
 @code{.c}
 libis_icvec_set_zvec_dvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_zd()
 @endif
 */
void libis_icvec_set_zvec_dvec(int n, cmulti **y0, cmulti **y1, dcomplex *x0, double *x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_zd(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icset_cr(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_cr().
 @code{.c}
 libis_icvec_set_cvec_rvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_cr()
 @else
 @brief `0 <= i < n` の各添字で `libis_icset_cr(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_cr() に従う。
 @code{.c}
 libis_icvec_set_cvec_rvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_cr()
 @endif
 */
void libis_icvec_set_cvec_rvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_cr(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icset_rc(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_rc().
 @code{.c}
 libis_icvec_set_rvec_cvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_rc()
 @else
 @brief `0 <= i < n` の各添字で `libis_icset_rc(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_rc() に従う。
 @code{.c}
 libis_icvec_set_rvec_cvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_rc()
 @endif
 */
void libis_icvec_set_rvec_cvec(int n, cmulti **y0, cmulti **y1, rmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_rc(y0[i],y1[i],x0[i],x1[i]); }
}

// y=x
/**
 @if en
 @brief Compute the midpoint in MPFR before conversion to double. Use only the real part.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_dvec_set_icvec(n, y, x0, x1);
 @endcode
 @see libis_rget_d()
 @else
 @brief 多倍長で中点を計算し、倍精度実数に変換。実部のみ使用。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_dvec_set_icvec(n, y, x0, x1);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_dvec_set_icvec(int n, double *y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0;i<n;i++){
    y[i]=libis_double_from_mid(C_R(x0[i]),C_R(x1[i]));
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
 libis_zvec_set_icvec(n, y, x0, x1);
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
 libis_zvec_set_icvec(n, y, x0, x1);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_zvec_set_icvec(int n, dcomplex *y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0;i<n;i++){
    Z_R(y[i])=libis_double_from_mid(C_R(x0[i]),C_R(x1[i]));
    Z_I(y[i])=libis_double_from_mid(C_I(x0[i]),C_I(x1[i]));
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
 @param[in] format e displays midpoint and radius per component, f and g display endpoints. Other codes select g. Rounded text need not enclose the input.
 @param[in] digits Negative counts select 6.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icvec_print(n, x0, x1, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_icvec_get_svec(), libis_svec_print(), libis_svec_free()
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
 libis_icvec_print(n, x0, x1, name, format, digits);
 @endcode
 @see libis_svec_allocate(), libis_icvec_get_svec(), libis_svec_print(), libis_svec_free()
 @endif
 */
void libis_icvec_print(int n, cmulti **x0, cmulti **x1, char *name, char format, int digits)
{
  char **s=NULL;
  if(x0==NULL || x1==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=libis_svec_allocate(n);
  libis_icvec_get_svec(n,s,x0,x1,format,digits);
  libis_svec_print(n,s,name);
  s=libis_svec_free(n,s);
}

/** @} */
/** @name icmulti型ベクトルの型変換に関する関数 */
/** @{ */

/**
 @if en
 @brief Truncate the real part toward zero, using the midpoint for intervals. Clamp to int range and map NaN to zero.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Supply n initialized endpoint pairs and a separate output array. Both addition and division use MPFR_RNDZ. No return value.
 @code{.c}
 libis_icvec_get_ivec(n, y, x0, x1);
 @endcode
 @else
 @brief 区間は中点を用い、実部をゼロ方向に丸める。int の範囲を超えれば端値、NaN は零。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 初期化済みの端点 n 組と独立した出力配列を用意する。加算・除算とも MPFR_RNDZ を使う。戻り値なし。
 @code{.c}
 libis_icvec_get_ivec(n, y, x0, x1);
 @endcode
 @endif
 */
void libis_icvec_get_ivec(int n, int *y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0;i<n;i++){ y[i]=libis_int_from_mid(C_R(x0[i]),C_R(x1[i])); }
}

/**
 @if en
 @brief Compute the midpoint in MPFR before conversion to double complex.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_icvec_get_zvec(n, y, x0, x1);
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
 libis_icvec_get_zvec(n, y, x0, x1);
 @endcode
 @see libis_rget_d()
 @endif
 */
void libis_icvec_get_zvec(int n, dcomplex *y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0;i<n;i++){
    Z_R(y[i])=libis_double_from_mid(C_R(x0[i]),C_R(x1[i]));
    Z_I(y[i])=libis_double_from_mid(C_I(x0[i]),C_I(x1[i]));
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
 libis_icvec_get_svec(n, y, x0, x1, format, digits);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icmr(), libis_char_renew()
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
 libis_icvec_get_svec(n, y, x0, x1, format, digits);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icmr(), libis_char_renew()
 @endif
 */
void libis_icvec_get_svec(int n, char **y, cmulti **x0, cmulti **x1, char format, int digits)
{
  if(n<=0) return;
  if(format!='e' && format!='f' && format!='g') format='g';
  if(digits<0) digits=6;
  cmulti *mid=NULL,*rad=NULL;
  char f[1024],buf[1<<13];
  int i,p0,p1;
  if(format=='e'){ LIBIS_FORMAT(f,"(%%+.%dRe|%%.1Re, %%+.%dRe|%%.1Re)",digits,digits); }
  else           { LIBIS_FORMAT(f,"[%%-.%dR%c%%+.%dR%ci, %%-.%dR%c%%+.%dR%ci]",digits,format,digits,format,digits,format,digits,format); }
  if(format=='e'){
    p0=libis_cvec_get_prec_max(n, x0);
    p1=libis_cvec_get_prec_max(n, x1);
    CA2p(mid,p0,p1); CA2p(rad,p0,p1);
    for(i=0; i<n; i++){
      libis_icmr(mid,rad,x0[i],x1[i]);
      LIBIS_MPFR_FORMAT(buf,f,C_R(mid),C_R(rad),C_I(mid),C_I(rad));
      y[i]=libis_char_renew(y[i],buf,NULL);
    }
    CF(mid); CF(rad);
  }else{
    for(i=0; i<n; i++){
      LIBIS_MPFR_FORMAT(buf,f,C_R(x0[i]),C_I(x0[i]),C_R(x1[i]),C_I(x1[i]));
      y[i]=libis_char_renew(y[i],buf,NULL);
    }
  }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icmid_c(y[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y Interval midpoints.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmid_c().
 @code{.c}
 libis_icvec_get_cvec(n, y, x0, x1);
 @endcode
 @see libis_icmid_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_icmid_c(y[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y 各区間の中点。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmid_c() に従う。
 @code{.c}
 libis_icvec_get_cvec(n, y, x0, x1);
 @endcode
 @see libis_icmid_c()
 @endif
 */
void libis_icvec_get_cvec(int n, cmulti **y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmid_c(y[i],x0[i],x1[i]); }
}


/** @} */
/** @name icmulti型ベクトルに関する関数子 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `libis_icset_cr(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_cr().
 @code{.c}
 libis_icvec_copy_cvec_rvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_cr()
 @else
 @brief コピー。`0 <= i < n` の各添字で `libis_icset_cr(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_cr() に従う。
 @code{.c}
 libis_icvec_copy_cvec_rvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_cr()
 @endif
 */
void libis_icvec_copy_cvec_rvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_cr(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `libis_icset_rc(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_rc().
 @code{.c}
 libis_icvec_copy_rvec_cvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_rc()
 @else
 @brief コピー。`0 <= i < n` の各添字で `libis_icset_rc(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_rc() に従う。
 @code{.c}
 libis_icvec_copy_rvec_cvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_rc()
 @endif
 */
void libis_icvec_copy_rvec_cvec(int n, cmulti **y0, cmulti **y1, rmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_rc(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `libis_icset_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_c().
 @code{.c}
 libis_icvec_copy_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_c()
 @else
 @brief コピー。`0 <= i < n` の各添字で `libis_icset_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_c() に従う。
 @code{.c}
 libis_icvec_copy_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_c()
 @endif
 */
void libis_icvec_copy_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_c(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Copy. For `0 <= i < n`, evaluate `libis_icset_r(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_r().
 @code{.c}
 libis_icvec_copy_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_r()
 @else
 @brief コピー。`0 <= i < n` の各添字で `libis_icset_r(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_r() に従う。
 @code{.c}
 libis_icvec_copy_irvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icset_r()
 @endif
 */
void libis_icvec_copy_irvec(int n, cmulti **y0, cmulti **y1, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_r(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icset_rrrr(y0[i],y1[i],x0_r[i],x0_i[i],x1_r[i],x1_i[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0_r Real parts of the lower endpoints.
 @param[in] x0_i Imaginary parts of the lower endpoints.
 @param[in] x1_r Real parts of the upper endpoints.
 @param[in] x1_i Imaginary parts of the upper endpoints.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icset_rrrr().
 @code{.c}
 libis_icvec_set_irvec_irvec(n, y0, y1, x0_r, x0_i, x1_r, x1_i);
 @endcode
 @see libis_icset_rrrr()
 @else
 @brief `0 <= i < n` の各添字で `libis_icset_rrrr(y0[i],y1[i],x0_r[i],x0_i[i],x1_r[i],x1_i[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0_r 下端の実部。
 @param[in] x0_i 下端の虚部。
 @param[in] x1_r 上端の実部。
 @param[in] x1_i 上端の虚部。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icset_rrrr() に従う。
 @code{.c}
 libis_icvec_set_irvec_irvec(n, y0, y1, x0_r, x0_i, x1_r, x1_i);
 @endcode
 @see libis_icset_rrrr()
 @endif
 */
void libis_icvec_set_irvec_irvec(int n, cmulti **y0, cmulti **y1, rmulti **x0_r, rmulti **x0_i, rmulti **x1_r, rmulti **x1_i)
{
  int i;
  for(i=0; i<n; i++){ libis_icset_rrrr(y0[i],y1[i],x0_r[i],x0_i[i],x1_r[i],x1_i[i]); }
}

/**
 @if en
 @brief Compute midpoints and radii.
 @param[in] n Dimension n.
 @param[out] xc Result storage for xc.
 @param[out] xr Result storage for xr.
 @param[in] x0 Lower bounds.
 @param[in] x1 Upper bounds.
 @details Use separate initialized arrays of n elements. Each component follows libis_icmr(), with radius rounded up to cover both endpoints. No return value.
 @code{.c}
 libis_icvec_mid_rad_icvec(n, xc, xr, x0, x1);
 @endcode
 @see libis_icmr()
 @else
 @brief 区間の中点と半径を計算。
 @param[in] n 寸法 n。
 @param[out] xc 結果 xc の格納先。
 @param[out] xr 結果 xr の格納先。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 長さ n の初期化済み配列を別々に用意する。各成分は libis_icmr() に従い、両端を含むよう半径を上に丸める。戻り値なし。
 @code{.c}
 libis_icvec_mid_rad_icvec(n, xc, xr, x0, x1);
 @endcode
 @see libis_icmr()
 @endif
 */
void libis_icvec_mid_rad_icvec(int n, cmulti **xc, cmulti **xr, cmulti **x0, cmulti **x1)
{
  for(int i=0;i<n;i++){ libis_icmr(xc[i],xr[i],x0[i],x1[i]); }
}


/**
 @if en
 @brief Real part. For `0 <= i < n`, evaluate `libis_irset_r(y0[i],y1[i],C_R(x0[i]),C_R(x1[i]))`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irset_r().
 @code{.c}
 libis_irvec_real_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_r()
 @else
 @brief 実部。`0 <= i < n` の各添字で `libis_irset_r(y0[i],y1[i],C_R(x0[i]),C_R(x1[i]))` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irset_r() に従う。
 @code{.c}
 libis_irvec_real_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_r()
 @endif
 */
void libis_irvec_real_icvec(int n, rmulti **y0, rmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irset_r(y0[i],y1[i],C_R(x0[i]),C_R(x1[i])); }
}

/**
 @if en
 @brief Imaginary part. For `0 <= i < n`, evaluate `libis_irset_r(y0[i],y1[i],C_I(x0[i]),C_I(x1[i]))`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irset_r().
 @code{.c}
 libis_irvec_imag_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_r()
 @else
 @brief 虚部。`0 <= i < n` の各添字で `libis_irset_r(y0[i],y1[i],C_I(x0[i]),C_I(x1[i]))` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irset_r() に従う。
 @code{.c}
 libis_irvec_imag_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irset_r()
 @endif
 */
void libis_irvec_imag_icvec(int n, rmulti **y0, rmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irset_r(y0[i],y1[i],C_I(x0[i]),C_I(x1[i])); }
}

/**
 @if en
 @brief Complex conjugation. For `0 <= i < n`, evaluate `libis_icconj_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icconj_c().
 @code{.c}
 libis_icvec_conj_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icconj_c()
 @else
 @brief 複素共役。`0 <= i < n` の各添字で `libis_icconj_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icconj_c() に従う。
 @code{.c}
 libis_icvec_conj_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icconj_c()
 @endif
 */
void libis_icvec_conj_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icconj_c(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icintfloor_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icintfloor_c().
 @note Apply the operation separately to the real and imaginary components.
 @code{.c}
 libis_icvec_intfloor_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icintfloor_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_icintfloor_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icintfloor_c() に従う。
 @note 各要素の実部と虚部にそれぞれ演算を適用する。
 @code{.c}
 libis_icvec_intfloor_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icintfloor_c()
 @endif
 */
void libis_icvec_intfloor_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1){ int i; for(i=0; i<n; i++){ libis_icintfloor_c(y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icintceil_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icintceil_c().
 @note Apply the operation separately to the real and imaginary components.
 @code{.c}
 libis_icvec_intceil_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icintceil_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_icintceil_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icintceil_c() に従う。
 @note 各要素の実部と虚部にそれぞれ演算を適用する。
 @code{.c}
 libis_icvec_intceil_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icintceil_c()
 @endif
 */
void libis_icvec_intceil_icvec (int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1){ int i; for(i=0; i<n; i++){ libis_icintceil_c (y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icintround_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icintround_c().
 @note Apply the operation separately to the real and imaginary components.
 @code{.c}
 libis_icvec_intround_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icintround_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_icintround_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icintround_c() に従う。
 @note 各要素の実部と虚部にそれぞれ演算を適用する。
 @code{.c}
 libis_icvec_intround_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icintround_c()
 @endif
 */
void libis_icvec_intround_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1){ int i; for(i=0; i<n; i++){ libis_icintround_c(y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icinttrunc_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icinttrunc_c().
 @note Apply the operation separately to the real and imaginary components.
 @code{.c}
 libis_icvec_inttrunc_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icinttrunc_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_icinttrunc_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icinttrunc_c() に従う。
 @note 各要素の実部と虚部にそれぞれ演算を適用する。
 @code{.c}
 libis_icvec_inttrunc_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icinttrunc_c()
 @endif
 */
void libis_icvec_inttrunc_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1){ int i; for(i=0; i<n; i++){ libis_icinttrunc_c(y0[i],y1[i],x0[i],x1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_ictrunc10_c(y0[i],y1[i],x0[i],x1[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ictrunc10_c().
 @note Apply the operation separately to the real and imaginary components.
 @code{.c}
 libis_icvec_trunc10_icvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_ictrunc10_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_ictrunc10_c(y0[i],y1[i],x0[i],x1[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ictrunc10_c() に従う。
 @note 各要素の実部と虚部にそれぞれ演算を適用する。
 @code{.c}
 libis_icvec_trunc10_icvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_ictrunc10_c()
 @endif
 */
void libis_icvec_trunc10_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1, int digits){ int i; for(i=0; i<n; i++){ libis_ictrunc10_c(y0[i],y1[i],x0[i],x1[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_ictrunc2_c(y0[i],y1[i],x0[i],x1[i],digits)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] digits Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ictrunc2_c().
 @note Apply the operation separately to the real and imaginary components.
 @code{.c}
 libis_icvec_trunc2_icvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_ictrunc2_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_ictrunc2_c(y0[i],y1[i],x0[i],x1[i],digits)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @param[in] digits 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ictrunc2_c() に従う。
 @note 各要素の実部と虚部にそれぞれ演算を適用する。
 @code{.c}
 libis_icvec_trunc2_icvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_ictrunc2_c()
 @endif
 */
void libis_icvec_trunc2_icvec (int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1, int digits){ int i; for(i=0; i<n; i++){ libis_ictrunc2_c (y0[i],y1[i],x0[i],x1[i],digits); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_ictrunc10_c(y0[i],y1[i],x0[i],x1[i],count)` with `count` obtained from digits[i] as described below.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] digits Counts truncated toward zero and clamped to int range. NaN gives zero.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ictrunc10_c().
 @note Apply the operation separately to the real and imaginary components.
 @code{.c}
 libis_icvec_trunc10_icvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_ictrunc10_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_ictrunc10_c(y0[i],y1[i],x0[i],x1[i],count)` を実行する。count は下記の規則で digits[i] を整数化した値。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @param[in] digits 桁数はゼロ方向に丸めて int の範囲に制限。NaN は零。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ictrunc10_c() に従う。
 @note 各要素の実部と虚部にそれぞれ演算を適用する。
 @code{.c}
 libis_icvec_trunc10_icvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_ictrunc10_c()
 @endif
 */
void libis_icvec_trunc10_icvec_dvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1, double *digits){ int i; for(i=0; i<n; i++){ libis_ictrunc10_c(y0[i],y1[i],x0[i],x1[i],libis_int_from_double(digits[i])); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_ictrunc2_c(y0[i],y1[i],x0[i],x1[i],count)` with `count` obtained from digits[i] as described below.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] y0 Lower endpoints of the results.
 @param[out] y1 Upper endpoints of the results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] digits Counts truncated toward zero and clamped to int range. NaN gives zero.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_ictrunc2_c().
 @note Apply the operation separately to the real and imaginary components.
 @code{.c}
 libis_icvec_trunc2_icvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_ictrunc2_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_ictrunc2_c(y0[i],y1[i],x0[i],x1[i],count)` を実行する。count は下記の規則で digits[i] を整数化した値。
 @param[in] n i の反復数（非負）。
 @param[out] y0 結果の各区間の下端。
 @param[out] y1 結果の各区間の上端。
 @param[in] x0 入力の各区間の下端。
 @param[in] x1 入力の各区間の上端。
 @param[in] digits 桁数はゼロ方向に丸めて int の範囲に制限。NaN は零。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_ictrunc2_c() に従う。
 @note 各要素の実部と虚部にそれぞれ演算を適用する。
 @code{.c}
 libis_icvec_trunc2_icvec_dvec(n, y0, y1, x0, x1, digits);
 @endcode
 @see libis_ictrunc2_c()
 @endif
 */
void libis_icvec_trunc2_icvec_dvec (int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1, double *digits){ int i; for(i=0; i<n; i++){ libis_ictrunc2_c (y0[i],y1[i],x0[i],x1[i],libis_int_from_double(digits[i])); }}

/**
 @if en
 @brief Negation. For `0 <= i < n`, evaluate `libis_icneg_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icneg_c().
 @code{.c}
 libis_icvec_neg_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icneg_c()
 @else
 @brief 符号反転。`0 <= i < n` の各添字で `libis_icneg_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icneg_c() に従う。
 @code{.c}
 libis_icvec_neg_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_icneg_c()
 @endif
 */
void libis_icvec_neg_icvec(int n, cmulti **y0, cmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icneg_c(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icpm(y0[i],y1[i],x[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icpm().
 @code{.c}
 libis_icvec_pm_cvec(n, y0, y1, x);
 @endcode
 @see libis_icpm()
 @else
 @brief `0 <= i < n` の各添字で `libis_icpm(y0[i],y1[i],x[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icpm() に従う。
 @code{.c}
 libis_icvec_pm_cvec(n, y0, y1, x);
 @endcode
 @see libis_icpm()
 @endif
 */
void libis_icvec_pm_cvec(int n, cmulti **y0, cmulti **y1, cmulti **x)
{
  int i;
  for(i=0; i<n; i++){ libis_icpm(y0[i],y1[i],x[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_pm_cc(z0[i],z1[i],x0[i],x1[i],y[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_pm_cc().
 @code{.c}
 libis_icvec_add_pm_cvec(n, z0, z1, x0, x1, y);
 @endcode
 @see libis_icadd_pm_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_pm_cc(z0[i],z1[i],x0[i],x1[i],y[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_pm_cc() に従う。
 @code{.c}
 libis_icvec_add_pm_cvec(n, z0, z1, x0, x1, y);
 @endcode
 @see libis_icadd_pm_cc()
 @endif
 */
void libis_icvec_add_pm_cvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_pm_cc(z0[i],z1[i],x0[i],x1[i],y[i]); }
}


/**
 @if en
 @brief Radius. For `0 <= i < n`, evaluate `libis_icrad_c(rad[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] rad Radii.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icrad_c().
 @code{.c}
 libis_cvec_rad_icvec(n, rad, x0, x1);
 @endcode
 @see libis_icrad_c()
 @else
 @brief 半径。`0 <= i < n` の各添字で `libis_icrad_c(rad[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] rad 各区間の半径。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icrad_c() に従う。
 @code{.c}
 libis_cvec_rad_icvec(n, rad, x0, x1);
 @endcode
 @see libis_icrad_c()
 @endif
 */
void libis_cvec_rad_icvec(int n, cmulti **rad, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icrad_c(rad[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Midpoint. For `0 <= i < n`, evaluate `libis_icmid_c(mid[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] mid Midpoints.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmid_c().
 @code{.c}
 libis_cvec_mid_icvec(n, mid, x0, x1);
 @endcode
 @see libis_icmid_c()
 @else
 @brief 中点。`0 <= i < n` の各添字で `libis_icmid_c(mid[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] mid 各区間の中点。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmid_c() に従う。
 @code{.c}
 libis_cvec_mid_icvec(n, mid, x0, x1);
 @endcode
 @see libis_icmid_c()
 @endif
 */
void libis_cvec_mid_icvec(int n, cmulti **mid, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmid_c(mid[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irmag_c(mag[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] mag Upper bounds on magnitudes.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmag_c().
 @code{.c}
 libis_rvec_mag_icvec(n, mag, x0, x1);
 @endcode
 @see libis_irmag_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_irmag_c(mag[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] mag 各区間の絶対値の上限。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmag_c() に従う。
 @code{.c}
 libis_rvec_mag_icvec(n, mag, x0, x1);
 @endcode
 @see libis_irmag_c()
 @endif
 */
void libis_rvec_mag_icvec(int n, rmulti **mag, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmag_c(mag[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irmig_c(mig[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] mig Lower bounds on magnitudes.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irmig_c().
 @code{.c}
 libis_rvec_mig_icvec(n, mig, x0, x1);
 @endcode
 @see libis_irmig_c()
 @else
 @brief `0 <= i < n` の各添字で `libis_irmig_c(mig[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] mig 各区間の絶対値の下限。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irmig_c() に従う。
 @code{.c}
 libis_rvec_mig_icvec(n, mig, x0, x1);
 @endcode
 @see libis_irmig_c()
 @endif
 */
void libis_rvec_mig_icvec(int n, rmulti **mig, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irmig_c(mig[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief Midpoint and radius. For `0 <= i < n`, evaluate `libis_icmr(mid[i],rad[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] mid Midpoints.
 @param[out] rad Radii.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmr().
 @code{.c}
 libis_icvec_mr_icvec(n, mid, rad, x0, x1);
 @endcode
 @see libis_icmr()
 @else
 @brief 中点と半径。`0 <= i < n` の各添字で `libis_icmr(mid[i],rad[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] mid 各区間の中点。
 @param[out] rad 各区間の半径。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmr() に従う。
 @code{.c}
 libis_icvec_mr_icvec(n, mid, rad, x0, x1);
 @endcode
 @see libis_icmr()
 @endif
 */
void libis_icvec_mr_icvec(int n, cmulti **mid, cmulti **rad, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmr(mid[i],rad[i],x0[i],x1[i]); }
}


///////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=libis_icget_prec(x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] p Precisions in bits.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icget_prec().
 @code{.c}
 libis_icvec_get_prec(n, p, x0, x1);
 @endcode
 @see libis_icget_prec()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=libis_icget_prec(x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] p 各要素の精度（ビット数）。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icget_prec() に従う。
 @code{.c}
 libis_icvec_get_prec(n, p, x0, x1);
 @endcode
 @see libis_icget_prec()
 @endif
 */
void libis_icvec_get_prec(int n, int *p, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ p[i]=libis_icget_prec(x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=libis_icget_mid_real_sgn(x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] p Signs of the real midpoints.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icget_mid_real_sgn().
 @code{.c}
 libis_icvec_get_mid_real_sgn(n, p, x0, x1);
 @endcode
 @see libis_icget_mid_real_sgn()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=libis_icget_mid_real_sgn(x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] p 中点の実部の符号。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icget_mid_real_sgn() に従う。
 @code{.c}
 libis_icvec_get_mid_real_sgn(n, p, x0, x1);
 @endcode
 @see libis_icget_mid_real_sgn()
 @endif
 */
void libis_icvec_get_mid_real_sgn(int n, int *p, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ p[i]=libis_icget_mid_real_sgn(x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `p[i]=libis_icget_mid_exp(x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] p Exponents returned for the midpoints.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icget_mid_exp().
 @code{.c}
 libis_icvec_get_mid_exp(n, p, x0, x1);
 @endcode
 @see libis_icget_mid_exp()
 @else
 @brief `0 <= i < n` の各添字で `p[i]=libis_icget_mid_exp(x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] p 中点について求めた指数。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icget_mid_exp() に従う。
 @code{.c}
 libis_icvec_get_mid_exp(n, p, x0, x1);
 @endcode
 @see libis_icget_mid_exp()
 @endif
 */
void libis_icvec_get_mid_exp(int n, int *p, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ p[i]=libis_icget_mid_exp(x0[i],x1[i]); }
}


///////////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_icis_nan(x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y Integer predicate results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icis_nan().
 @code{.c}
 libis_isnan_icvec(n, y, x0, x1);
 @endcode
 @see libis_icis_nan()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_icis_nan(x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y 各要素の判定結果。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icis_nan() に従う。
 @code{.c}
 libis_isnan_icvec(n, y, x0, x1);
 @endcode
 @see libis_icis_nan()
 @endif
 */
void libis_isnan_icvec(int n, int *y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_icis_nan(x0[i],x1[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_icis_inf(x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y Integer predicate results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icis_inf().
 @code{.c}
 libis_isinf_icvec(n, y, x0, x1);
 @endcode
 @see libis_icis_inf()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_icis_inf(x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y 各要素の判定結果。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icis_inf() に従う。
 @code{.c}
 libis_isinf_icvec(n, y, x0, x1);
 @endcode
 @see libis_icis_inf()
 @endif
 */
void libis_isinf_icvec(int n, int *y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_icis_inf(x0[i],x1[i]); }
  return;
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `y[i]=libis_icis_number(x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y Integer predicate results.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icis_number().
 @code{.c}
 libis_isfinite_icvec(n, y, x0, x1);
 @endcode
 @see libis_icis_number()
 @else
 @brief `0 <= i < n` の各添字で `y[i]=libis_icis_number(x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y 各要素の判定結果。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icis_number() に従う。
 @code{.c}
 libis_isfinite_icvec(n, y, x0, x1);
 @endcode
 @see libis_icis_number()
 @endif
 */
void libis_isfinite_icvec(int n, int *y, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ y[i]=libis_icis_number(x0[i],x1[i]); }
  return;
}



////////////////////////////////////////////////

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_cc().
 @code{.c}
 libis_icvec_add_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_cc() に従う。
 @code{.c}
 libis_icvec_add_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cc()
 @endif
 */
void libis_icvec_add_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_cr().
 @code{.c}
 libis_icvec_add_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_cr() に従う。
 @code{.c}
 libis_icvec_add_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cr()
 @endif
 */
void libis_icvec_add_icvec_irvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_rc().
 @code{.c}
 libis_icvec_add_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_rc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_rc() に従う。
 @code{.c}
 libis_icvec_add_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_rc()
 @endif
 */
void libis_icvec_add_irvec_icvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_cz().
 @code{.c}
 libis_icvec_add_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_cz() に従う。
 @code{.c}
 libis_icvec_add_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cz()
 @endif
 */
void libis_icvec_add_icvec_izvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_zc().
 @code{.c}
 libis_icvec_add_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_zc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_zc() に従う。
 @code{.c}
 libis_icvec_add_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_zc()
 @endif
 */
void libis_icvec_add_izvec_icvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_cd().
 @code{.c}
 libis_icvec_add_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_cd() に従う。
 @code{.c}
 libis_icvec_add_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cd()
 @endif
 */
void libis_icvec_add_icvec_idvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_dc().
 @code{.c}
 libis_icvec_add_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_dc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_dc() に従う。
 @code{.c}
 libis_icvec_add_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_dc()
 @endif
 */
void libis_icvec_add_idvec_icvec(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_rz().
 @code{.c}
 libis_icvec_add_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_rz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_rz() に従う。
 @code{.c}
 libis_icvec_add_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_rz()
 @endif
 */
void libis_icvec_add_irvec_izvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_zr().
 @code{.c}
 libis_icvec_add_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_zr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_zr() に従う。
 @code{.c}
 libis_icvec_add_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_zr()
 @endif
 */
void libis_icvec_add_izvec_irvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_cc().
 @code{.c}
 libis_icvec_add_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_cc() に従う。
 @code{.c}
 libis_icvec_add_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cc()
 @endif
 */
void libis_icvec_add_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_cc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_cr().
 @code{.c}
 libis_icvec_add_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_cr() に従う。
 @code{.c}
 libis_icvec_add_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cr()
 @endif
 */
void libis_icvec_add_icvec_irscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_cr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_rc().
 @code{.c}
 libis_icvec_add_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_rc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_rc() に従う。
 @code{.c}
 libis_icvec_add_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_rc()
 @endif
 */
void libis_icvec_add_irvec_icscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_rc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_cz().
 @code{.c}
 libis_icvec_add_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_cz() に従う。
 @code{.c}
 libis_icvec_add_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cz()
 @endif
 */
void libis_icvec_add_icvec_izscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_cz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_zc().
 @code{.c}
 libis_icvec_add_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_zc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_zc() に従う。
 @code{.c}
 libis_icvec_add_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_zc()
 @endif
 */
void libis_icvec_add_izvec_icscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_zc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_cd().
 @code{.c}
 libis_icvec_add_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_cd() に従う。
 @code{.c}
 libis_icvec_add_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cd()
 @endif
 */
void libis_icvec_add_icvec_idscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_cd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_dc().
 @code{.c}
 libis_icvec_add_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_dc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_dc() に従う。
 @code{.c}
 libis_icvec_add_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_dc()
 @endif
 */
void libis_icvec_add_idvec_icscalar(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_dc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_rz().
 @code{.c}
 libis_icvec_add_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_rz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_rz() に従う。
 @code{.c}
 libis_icvec_add_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_rz()
 @endif
 */
void libis_icvec_add_irvec_izscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_rz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_zr().
 @code{.c}
 libis_icvec_add_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_zr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_zr() に従う。
 @code{.c}
 libis_icvec_add_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_zr()
 @endif
 */
void libis_icvec_add_izvec_irscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_zr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_cc().
 @code{.c}
 libis_icvec_add_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_cc() に従う。
 @code{.c}
 libis_icvec_add_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cc()
 @endif
 */
void libis_icvec_add_icscalar_icvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_cc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_cr().
 @code{.c}
 libis_icvec_add_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_cr() に従う。
 @code{.c}
 libis_icvec_add_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cr()
 @endif
 */
void libis_icvec_add_icscalar_irvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_cr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_rc().
 @code{.c}
 libis_icvec_add_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_rc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_rc() に従う。
 @code{.c}
 libis_icvec_add_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_rc()
 @endif
 */
void libis_icvec_add_irscalar_icvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_rc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_cz().
 @code{.c}
 libis_icvec_add_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_cz() に従う。
 @code{.c}
 libis_icvec_add_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cz()
 @endif
 */
void libis_icvec_add_icscalar_izvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_cz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_zc().
 @code{.c}
 libis_icvec_add_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_zc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_zc() に従う。
 @code{.c}
 libis_icvec_add_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_zc()
 @endif
 */
void libis_icvec_add_izscalar_icvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_zc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_cd().
 @code{.c}
 libis_icvec_add_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cd()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_cd() に従う。
 @code{.c}
 libis_icvec_add_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_cd()
 @endif
 */
void libis_icvec_add_icscalar_idvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_cd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_dc().
 @code{.c}
 libis_icvec_add_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_dc()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_dc() に従う。
 @code{.c}
 libis_icvec_add_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_dc()
 @endif
 */
void libis_icvec_add_idscalar_icvec(int n, cmulti **z0, cmulti **z1, double x0, double x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_dc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_rz().
 @code{.c}
 libis_icvec_add_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_rz()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_rz() に従う。
 @code{.c}
 libis_icvec_add_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_rz()
 @endif
 */
void libis_icvec_add_irscalar_izvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_rz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Addition. For `0 <= i < n`, evaluate `libis_icadd_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icadd_zr().
 @code{.c}
 libis_icvec_add_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_zr()
 @else
 @brief 加算。`0 <= i < n` の各添字で `libis_icadd_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icadd_zr() に従う。
 @code{.c}
 libis_icvec_add_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icadd_zr()
 @endif
 */
void libis_icvec_add_izscalar_irvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icadd_zr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_cc().
 @code{.c}
 libis_icvec_sub_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_cc() に従う。
 @code{.c}
 libis_icvec_sub_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cc()
 @endif
 */
void libis_icvec_sub_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_cr().
 @code{.c}
 libis_icvec_sub_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_cr() に従う。
 @code{.c}
 libis_icvec_sub_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cr()
 @endif
 */
void libis_icvec_sub_icvec_irvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_rc().
 @code{.c}
 libis_icvec_sub_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_rc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_rc() に従う。
 @code{.c}
 libis_icvec_sub_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_rc()
 @endif
 */
void libis_icvec_sub_irvec_icvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_cz().
 @code{.c}
 libis_icvec_sub_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_cz() に従う。
 @code{.c}
 libis_icvec_sub_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cz()
 @endif
 */
void libis_icvec_sub_icvec_izvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_zc().
 @code{.c}
 libis_icvec_sub_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_zc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_zc() に従う。
 @code{.c}
 libis_icvec_sub_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_zc()
 @endif
 */
void libis_icvec_sub_izvec_icvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_cd().
 @code{.c}
 libis_icvec_sub_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_cd() に従う。
 @code{.c}
 libis_icvec_sub_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cd()
 @endif
 */
void libis_icvec_sub_icvec_idvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_dc().
 @code{.c}
 libis_icvec_sub_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_dc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_dc() に従う。
 @code{.c}
 libis_icvec_sub_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_dc()
 @endif
 */
void libis_icvec_sub_idvec_icvec(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_rz().
 @code{.c}
 libis_icvec_sub_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_rz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_rz() に従う。
 @code{.c}
 libis_icvec_sub_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_rz()
 @endif
 */
void libis_icvec_sub_irvec_izvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_zr().
 @code{.c}
 libis_icvec_sub_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_zr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_zr() に従う。
 @code{.c}
 libis_icvec_sub_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_zr()
 @endif
 */
void libis_icvec_sub_izvec_irvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_cc().
 @code{.c}
 libis_icvec_sub_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_cc() に従う。
 @code{.c}
 libis_icvec_sub_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cc()
 @endif
 */
void libis_icvec_sub_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_cc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_cr().
 @code{.c}
 libis_icvec_sub_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_cr() に従う。
 @code{.c}
 libis_icvec_sub_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cr()
 @endif
 */
void libis_icvec_sub_icvec_irscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_cr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_rc().
 @code{.c}
 libis_icvec_sub_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_rc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_rc() に従う。
 @code{.c}
 libis_icvec_sub_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_rc()
 @endif
 */
void libis_icvec_sub_irvec_icscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_rc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_cz().
 @code{.c}
 libis_icvec_sub_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_cz() に従う。
 @code{.c}
 libis_icvec_sub_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cz()
 @endif
 */
void libis_icvec_sub_icvec_izscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_cz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_zc().
 @code{.c}
 libis_icvec_sub_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_zc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_zc() に従う。
 @code{.c}
 libis_icvec_sub_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_zc()
 @endif
 */
void libis_icvec_sub_izvec_icscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_zc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_cd().
 @code{.c}
 libis_icvec_sub_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_cd() に従う。
 @code{.c}
 libis_icvec_sub_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cd()
 @endif
 */
void libis_icvec_sub_icvec_idscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_cd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_dc().
 @code{.c}
 libis_icvec_sub_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_dc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_dc() に従う。
 @code{.c}
 libis_icvec_sub_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_dc()
 @endif
 */
void libis_icvec_sub_idvec_icscalar(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_dc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_rz().
 @code{.c}
 libis_icvec_sub_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_rz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_rz() に従う。
 @code{.c}
 libis_icvec_sub_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_rz()
 @endif
 */
void libis_icvec_sub_irvec_izscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_rz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_zr().
 @code{.c}
 libis_icvec_sub_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_zr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_zr() に従う。
 @code{.c}
 libis_icvec_sub_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_zr()
 @endif
 */
void libis_icvec_sub_izvec_irscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_zr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_cc().
 @code{.c}
 libis_icvec_sub_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_cc() に従う。
 @code{.c}
 libis_icvec_sub_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cc()
 @endif
 */
void libis_icvec_sub_icscalar_icvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_cc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_cr().
 @code{.c}
 libis_icvec_sub_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_cr() に従う。
 @code{.c}
 libis_icvec_sub_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cr()
 @endif
 */
void libis_icvec_sub_icscalar_irvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_cr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_rc().
 @code{.c}
 libis_icvec_sub_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_rc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_rc() に従う。
 @code{.c}
 libis_icvec_sub_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_rc()
 @endif
 */
void libis_icvec_sub_irscalar_icvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_rc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_cz().
 @code{.c}
 libis_icvec_sub_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_cz() に従う。
 @code{.c}
 libis_icvec_sub_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cz()
 @endif
 */
void libis_icvec_sub_icscalar_izvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_cz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_zc().
 @code{.c}
 libis_icvec_sub_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_zc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_zc() に従う。
 @code{.c}
 libis_icvec_sub_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_zc()
 @endif
 */
void libis_icvec_sub_izscalar_icvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_zc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_cd().
 @code{.c}
 libis_icvec_sub_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cd()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_cd() に従う。
 @code{.c}
 libis_icvec_sub_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_cd()
 @endif
 */
void libis_icvec_sub_icscalar_idvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_cd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_dc().
 @code{.c}
 libis_icvec_sub_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_dc()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_dc() に従う。
 @code{.c}
 libis_icvec_sub_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_dc()
 @endif
 */
void libis_icvec_sub_idscalar_icvec(int n, cmulti **z0, cmulti **z1, double x0, double x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_dc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_rz().
 @code{.c}
 libis_icvec_sub_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_rz()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_rz() に従う。
 @code{.c}
 libis_icvec_sub_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_rz()
 @endif
 */
void libis_icvec_sub_irscalar_izvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_rz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Subtraction. For `0 <= i < n`, evaluate `libis_icsub_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icsub_zr().
 @code{.c}
 libis_icvec_sub_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_zr()
 @else
 @brief 減算。`0 <= i < n` の各添字で `libis_icsub_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icsub_zr() に従う。
 @code{.c}
 libis_icvec_sub_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icsub_zr()
 @endif
 */
void libis_icvec_sub_izscalar_irvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icsub_zr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_cc().
 @code{.c}
 libis_icvec_mul_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_cc() に従う。
 @code{.c}
 libis_icvec_mul_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cc()
 @endif
 */
void libis_icvec_mul_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_cr().
 @code{.c}
 libis_icvec_mul_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_cr() に従う。
 @code{.c}
 libis_icvec_mul_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cr()
 @endif
 */
void libis_icvec_mul_icvec_irvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_rc().
 @code{.c}
 libis_icvec_mul_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_rc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_rc() に従う。
 @code{.c}
 libis_icvec_mul_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_rc()
 @endif
 */
void libis_icvec_mul_irvec_icvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_cz().
 @code{.c}
 libis_icvec_mul_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_cz() に従う。
 @code{.c}
 libis_icvec_mul_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cz()
 @endif
 */
void libis_icvec_mul_icvec_izvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_zc().
 @code{.c}
 libis_icvec_mul_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_zc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_zc() に従う。
 @code{.c}
 libis_icvec_mul_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_zc()
 @endif
 */
void libis_icvec_mul_izvec_icvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_cd().
 @code{.c}
 libis_icvec_mul_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_cd() に従う。
 @code{.c}
 libis_icvec_mul_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cd()
 @endif
 */
void libis_icvec_mul_icvec_idvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_dc().
 @code{.c}
 libis_icvec_mul_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_dc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_dc() に従う。
 @code{.c}
 libis_icvec_mul_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_dc()
 @endif
 */
void libis_icvec_mul_idvec_icvec(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_rz().
 @code{.c}
 libis_icvec_mul_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_rz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_rz() に従う。
 @code{.c}
 libis_icvec_mul_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_rz()
 @endif
 */
void libis_icvec_mul_irvec_izvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_zr().
 @code{.c}
 libis_icvec_mul_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_zr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_zr() に従う。
 @code{.c}
 libis_icvec_mul_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_zr()
 @endif
 */
void libis_icvec_mul_izvec_irvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_cc().
 @code{.c}
 libis_icvec_mul_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_cc() に従う。
 @code{.c}
 libis_icvec_mul_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cc()
 @endif
 */
void libis_icvec_mul_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_cc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_cr().
 @code{.c}
 libis_icvec_mul_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_cr() に従う。
 @code{.c}
 libis_icvec_mul_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cr()
 @endif
 */
void libis_icvec_mul_icvec_irscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_cr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_rc().
 @code{.c}
 libis_icvec_mul_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_rc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_rc() に従う。
 @code{.c}
 libis_icvec_mul_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_rc()
 @endif
 */
void libis_icvec_mul_irvec_icscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_rc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_cz().
 @code{.c}
 libis_icvec_mul_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_cz() に従う。
 @code{.c}
 libis_icvec_mul_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cz()
 @endif
 */
void libis_icvec_mul_icvec_izscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_cz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_zc().
 @code{.c}
 libis_icvec_mul_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_zc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_zc() に従う。
 @code{.c}
 libis_icvec_mul_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_zc()
 @endif
 */
void libis_icvec_mul_izvec_icscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_zc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_cd().
 @code{.c}
 libis_icvec_mul_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_cd() に従う。
 @code{.c}
 libis_icvec_mul_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cd()
 @endif
 */
void libis_icvec_mul_icvec_idscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_cd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_dc().
 @code{.c}
 libis_icvec_mul_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_dc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_dc() に従う。
 @code{.c}
 libis_icvec_mul_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_dc()
 @endif
 */
void libis_icvec_mul_idvec_icscalar(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_dc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_rz().
 @code{.c}
 libis_icvec_mul_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_rz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_rz() に従う。
 @code{.c}
 libis_icvec_mul_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_rz()
 @endif
 */
void libis_icvec_mul_irvec_izscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_rz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_zr().
 @code{.c}
 libis_icvec_mul_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_zr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_zr() に従う。
 @code{.c}
 libis_icvec_mul_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_zr()
 @endif
 */
void libis_icvec_mul_izvec_irscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_zr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_cc().
 @code{.c}
 libis_icvec_mul_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_cc() に従う。
 @code{.c}
 libis_icvec_mul_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cc()
 @endif
 */
void libis_icvec_mul_icscalar_icvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_cc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_cr().
 @code{.c}
 libis_icvec_mul_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_cr() に従う。
 @code{.c}
 libis_icvec_mul_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cr()
 @endif
 */
void libis_icvec_mul_icscalar_irvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_cr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_rc().
 @code{.c}
 libis_icvec_mul_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_rc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_rc() に従う。
 @code{.c}
 libis_icvec_mul_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_rc()
 @endif
 */
void libis_icvec_mul_irscalar_icvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_rc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_cz().
 @code{.c}
 libis_icvec_mul_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_cz() に従う。
 @code{.c}
 libis_icvec_mul_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cz()
 @endif
 */
void libis_icvec_mul_icscalar_izvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_cz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_zc().
 @code{.c}
 libis_icvec_mul_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_zc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_zc() に従う。
 @code{.c}
 libis_icvec_mul_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_zc()
 @endif
 */
void libis_icvec_mul_izscalar_icvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_zc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_cd().
 @code{.c}
 libis_icvec_mul_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cd()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_cd() に従う。
 @code{.c}
 libis_icvec_mul_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_cd()
 @endif
 */
void libis_icvec_mul_icscalar_idvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_cd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_dc().
 @code{.c}
 libis_icvec_mul_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_dc()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_dc() に従う。
 @code{.c}
 libis_icvec_mul_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_dc()
 @endif
 */
void libis_icvec_mul_idscalar_icvec(int n, cmulti **z0, cmulti **z1, double x0, double x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_dc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_rz().
 @code{.c}
 libis_icvec_mul_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_rz()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_rz() に従う。
 @code{.c}
 libis_icvec_mul_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_rz()
 @endif
 */
void libis_icvec_mul_irscalar_izvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_rz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Multiplication. For `0 <= i < n`, evaluate `libis_icmul_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmul_zr().
 @code{.c}
 libis_icvec_mul_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_zr()
 @else
 @brief 乗算。`0 <= i < n` の各添字で `libis_icmul_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmul_zr() に従う。
 @code{.c}
 libis_icvec_mul_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmul_zr()
 @endif
 */
void libis_icvec_mul_izscalar_irvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icmul_zr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

///////////////////////////////////////////////////


/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_cc().
 @code{.c}
 libis_icvec_div_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_cc() に従う。
 @code{.c}
 libis_icvec_div_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cc()
 @endif
 */
void libis_icvec_div_icvec_icvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_cr().
 @code{.c}
 libis_icvec_div_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_cr() に従う。
 @code{.c}
 libis_icvec_div_icvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cr()
 @endif
 */
void libis_icvec_div_icvec_irvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_cr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_rc().
 @code{.c}
 libis_icvec_div_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_rc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_rc() に従う。
 @code{.c}
 libis_icvec_div_irvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_rc()
 @endif
 */
void libis_icvec_div_irvec_icvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_rc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_cz().
 @code{.c}
 libis_icvec_div_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_cz() に従う。
 @code{.c}
 libis_icvec_div_icvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cz()
 @endif
 */
void libis_icvec_div_icvec_izvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_cz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_zc().
 @code{.c}
 libis_icvec_div_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_zc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_zc() に従う。
 @code{.c}
 libis_icvec_div_izvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_zc()
 @endif
 */
void libis_icvec_div_izvec_icvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_zc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_cd().
 @code{.c}
 libis_icvec_div_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_cd() に従う。
 @code{.c}
 libis_icvec_div_icvec_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cd()
 @endif
 */
void libis_icvec_div_icvec_idvec(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_cd(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_dc().
 @code{.c}
 libis_icvec_div_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_dc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_dc() に従う。
 @code{.c}
 libis_icvec_div_idvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_dc()
 @endif
 */
void libis_icvec_div_idvec_icvec(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_dc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_rz().
 @code{.c}
 libis_icvec_div_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_rz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_rz() に従う。
 @code{.c}
 libis_icvec_div_irvec_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_rz()
 @endif
 */
void libis_icvec_div_irvec_izvec(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_rz(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_zr().
 @code{.c}
 libis_icvec_div_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_zr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_zr() に従う。
 @code{.c}
 libis_icvec_div_izvec_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_zr()
 @endif
 */
void libis_icvec_div_izvec_irvec(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_zr(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_cc().
 @code{.c}
 libis_icvec_div_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_cc() に従う。
 @code{.c}
 libis_icvec_div_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cc()
 @endif
 */
void libis_icvec_div_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_cc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_cr().
 @code{.c}
 libis_icvec_div_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_cr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_cr() に従う。
 @code{.c}
 libis_icvec_div_icvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cr()
 @endif
 */
void libis_icvec_div_icvec_irscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_cr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_rc().
 @code{.c}
 libis_icvec_div_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_rc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_rc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_rc() に従う。
 @code{.c}
 libis_icvec_div_irvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_rc()
 @endif
 */
void libis_icvec_div_irvec_icscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_rc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_cz().
 @code{.c}
 libis_icvec_div_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_cz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_cz() に従う。
 @code{.c}
 libis_icvec_div_icvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cz()
 @endif
 */
void libis_icvec_div_icvec_izscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_cz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_zc().
 @code{.c}
 libis_icvec_div_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_zc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_zc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_zc() に従う。
 @code{.c}
 libis_icvec_div_izvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_zc()
 @endif
 */
void libis_icvec_div_izvec_icscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_zc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_cd().
 @code{.c}
 libis_icvec_div_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_cd(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_cd() に従う。
 @code{.c}
 libis_icvec_div_icvec_idscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cd()
 @endif
 */
void libis_icvec_div_icvec_idscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, double y0, double y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_cd(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_dc().
 @code{.c}
 libis_icvec_div_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_dc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_dc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_dc() に従う。
 @code{.c}
 libis_icvec_div_idvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_dc()
 @endif
 */
void libis_icvec_div_idvec_icscalar(int n, cmulti **z0, cmulti **z1, double *x0, double *x1, cmulti *y0, cmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_dc(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_rz().
 @code{.c}
 libis_icvec_div_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_rz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_rz(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_rz() に従う。
 @code{.c}
 libis_icvec_div_irvec_izscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_rz()
 @endif
 */
void libis_icvec_div_irvec_izscalar(int n, cmulti **z0, cmulti **z1, rmulti **x0, rmulti **x1, dcomplex y0, dcomplex y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_rz(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_zr().
 @code{.c}
 libis_icvec_div_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_zr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_zr(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_zr() に従う。
 @code{.c}
 libis_icvec_div_izvec_irscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_zr()
 @endif
 */
void libis_icvec_div_izvec_irscalar(int n, cmulti **z0, cmulti **z1, dcomplex *x0, dcomplex *x1, rmulti *y0, rmulti *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_zr(z0[i],z1[i],x0[i],x1[i],y0,y1); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_cc().
 @code{.c}
 libis_icvec_div_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_cc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_cc() に従う。
 @code{.c}
 libis_icvec_div_icscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cc()
 @endif
 */
void libis_icvec_div_icscalar_icvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_cc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_cr().
 @code{.c}
 libis_icvec_div_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_cr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_cr() に従う。
 @code{.c}
 libis_icvec_div_icscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cr()
 @endif
 */
void libis_icvec_div_icscalar_irvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_cr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_rc().
 @code{.c}
 libis_icvec_div_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_rc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_rc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_rc() に従う。
 @code{.c}
 libis_icvec_div_irscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_rc()
 @endif
 */
void libis_icvec_div_irscalar_icvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_rc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_cz().
 @code{.c}
 libis_icvec_div_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_cz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_cz() に従う。
 @code{.c}
 libis_icvec_div_icscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cz()
 @endif
 */
void libis_icvec_div_icscalar_izvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_cz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_zc().
 @code{.c}
 libis_icvec_div_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_zc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_zc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_zc() に従う。
 @code{.c}
 libis_icvec_div_izscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_zc()
 @endif
 */
void libis_icvec_div_izscalar_icvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_zc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_cd().
 @code{.c}
 libis_icvec_div_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cd()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_cd(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_cd() に従う。
 @code{.c}
 libis_icvec_div_icscalar_idvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_cd()
 @endif
 */
void libis_icvec_div_icscalar_idvec(int n, cmulti **z0, cmulti **z1, cmulti *x0, cmulti *x1, double *y0, double *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_cd(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_dc().
 @code{.c}
 libis_icvec_div_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_dc()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_dc(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_dc() に従う。
 @code{.c}
 libis_icvec_div_idscalar_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_dc()
 @endif
 */
void libis_icvec_div_idscalar_icvec(int n, cmulti **z0, cmulti **z1, double x0, double x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_dc(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_rz().
 @code{.c}
 libis_icvec_div_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_rz()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_rz(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_rz() に従う。
 @code{.c}
 libis_icvec_div_irscalar_izvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_rz()
 @endif
 */
void libis_icvec_div_irscalar_izvec(int n, cmulti **z0, cmulti **z1, rmulti *x0, rmulti *x1, dcomplex *y0, dcomplex *y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_rz(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

/**
 @if en
 @brief Division. For `0 <= i < n`, evaluate `libis_icdiv_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoint of the interval shared across all entries.
 @param[in] x1 Upper endpoint of the interval shared across all entries.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icdiv_zr().
 @code{.c}
 libis_icvec_div_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_zr()
 @else
 @brief 除算。`0 <= i < n` の各添字で `libis_icdiv_zr(z0[i],z1[i],x0,x1,y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 全要素で共通の入力区間の下端。
 @param[in] x1 全要素で共通の入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icdiv_zr() に従う。
 @code{.c}
 libis_icvec_div_izscalar_irvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icdiv_zr()
 @endif
 */
void libis_icvec_div_izscalar_irvec(int n, cmulti **z0, cmulti **z1, dcomplex x0, dcomplex x1, rmulti **y0, rmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_icdiv_zr(z0[i],z1[i],x0,x1,y0[i],y1[i]); }
}

///////////////////////////////////////////////////

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icmax2_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmax2_cc().
 @code{.c}
 libis_icvec_max2_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmax2_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_icmax2_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmax2_cc() に従う。
 @code{.c}
 libis_icvec_max2_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmax2_cc()
 @endif
 */
void libis_icvec_max2_icvec_icvec   (int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1){ int i; for(i=0; i<n; i++){ libis_icmax2_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icmax2_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmax2_cc().
 @code{.c}
 libis_icvec_max2_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmax2_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_icmax2_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmax2_cc() に従う。
 @code{.c}
 libis_icvec_max2_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmax2_cc()
 @endif
 */
void libis_icvec_max2_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ libis_icmax2_cc(z0[i],z1[i],x0[i],x1[i],y0,   y1); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icmin2_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmin2_cc().
 @code{.c}
 libis_icvec_min2_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmin2_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_icmin2_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmin2_cc() に従う。
 @code{.c}
 libis_icvec_min2_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmin2_cc()
 @endif
 */
void libis_icvec_min2_icvec_icvec   (int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1){ int i; for(i=0; i<n; i++){ libis_icmin2_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_icmin2_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoint of the interval shared across all entries.
 @param[in] y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_icmin2_cc().
 @code{.c}
 libis_icvec_min2_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmin2_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_icmin2_cc(z0[i],z1[i],x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 全要素で共通の入力区間の下端。
 @param[in] y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_icmin2_cc() に従う。
 @code{.c}
 libis_icvec_min2_icvec_icscalar(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_icmin2_cc()
 @endif
 */
void libis_icvec_min2_icvec_icscalar(int n, cmulti **z0, cmulti **z1, cmulti **x0, cmulti **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ libis_icmin2_cc(z0[i],z1[i],x0[i],x1[i],y0,   y1); }}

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
 libis_irsum_pow2_abs_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_d(), libis_iradd_abs2_c()
 @else
 @brief 絶対値の二乗和。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irsum_pow2_abs_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_irset_d(), libis_iradd_abs2_c()
 @endif
 */
void libis_irsum_pow2_abs_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int i;
  libis_irset_d(y0,y1,0,0);
  for(i=0; i<n; i++){ libis_iradd_abs2_c(y0,y1,x0[i],x1[i]); }
}

/**
 @if en
 @brief Absolute value. For `0 <= i < n`, evaluate `libis_irabs_c(y0[i],y1[i],x0[i],x1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] y0 Lower endpoints of the output intervals.
 @param[out] y1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irabs_c().
 @code{.c}
 libis_irvec_abs_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irabs_c()
 @else
 @brief 絶対値。`0 <= i < n` の各添字で `libis_irabs_c(y0[i],y1[i],x0[i],x1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] y0 出力区間の下端。
 @param[out] y1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irabs_c() に従う。
 @code{.c}
 libis_irvec_abs_icvec(n, y0, y1, x0, x1);
 @endcode
 @see libis_irabs_c()
 @endif
 */
void libis_irvec_abs_icvec(int n, rmulti **y0, rmulti **y1, cmulti **x0, cmulti **x1)
{
  int i;
  for(i=0; i<n; i++){ libis_irabs_c(y0[i],y1[i],x0[i],x1[i]); }
}

/**
 @if en
 @brief For `0 <= i < n`, evaluate `libis_irabs_sub_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Number of entries (nonnegative).
 @param[out] z0 Lower endpoints of the output intervals.
 @param[out] z1 Upper endpoints of the output intervals.
 @param[in] x0 Lower endpoints of the input intervals.
 @param[in] x1 Upper endpoints of the input intervals.
 @param[in] y0 Lower endpoints of the input intervals.
 @param[in] y1 Upper endpoints of the input intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. Precision, rounding and exceptional values follow libis_irabs_sub_cc().
 @code{.c}
 libis_irvec_abs_sub_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irabs_sub_cc()
 @else
 @brief `0 <= i < n` の各添字で `libis_irabs_sub_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n 要素数（非負）。
 @param[out] z0 出力区間の下端。
 @param[out] z1 出力区間の上端。
 @param[in] x0 入力区間の下端。
 @param[in] x1 入力区間の上端。
 @param[in] y0 入力区間の下端。
 @param[in] y1 入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 精度・丸め・特殊値の扱いは libis_irabs_sub_cc() に従う。
 @code{.c}
 libis_irvec_abs_sub_icvec_icvec(n, z0, z1, x0, x1, y0, y1);
 @endcode
 @see libis_irabs_sub_cc()
 @endif
 */
void libis_irvec_abs_sub_icvec_icvec(int n, rmulti **z0, rmulti **z1, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ libis_irabs_sub_cc(z0[i],z1[i],x0[i],x1[i],y0[i],y1[i]); }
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
 libis_icmax_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_c(), libis_gt_icc()
 @else
 @brief 計算した中点が最大の最初の区間を選び、その後で出力精度に丸める。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmax_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_c(), libis_gt_icc()
 @endif
 */
void libis_icmax_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int best=0;
  for(int i=1;i<n;i++){
    if(libis_gt_icc(x0[i],x1[i],x0[best],x1[best])) best=i;
  }
  libis_icset_c(y0,y1,x0[best],x1[best]);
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
 libis_icmax_up_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_c(), libis_gt_cc()
 @else
 @brief n > 0 とし、出力丸めの前に上端が最大の最初の区間を選ぶ。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmax_up_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_c(), libis_gt_cc()
 @endif
 */
void libis_icmax_up_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int best=0;
  for(int i=1;i<n;i++){
    if(libis_gt_cc(x1[i],x1[best])) best=i;
  }
  libis_icset_c(y0,y1,x0[best],x1[best]);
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
 libis_icmax_down_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_c(), libis_gt_cc()
 @else
 @brief n > 0 とし、出力丸めの前に下端が最大の最初の区間を選ぶ。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmax_down_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_c(), libis_gt_cc()
 @endif
 */
void libis_icmax_down_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int best=0;
  for(int i=1;i<n;i++){
    if(libis_gt_cc(x0[i],x0[best])) best=i;
  }
  libis_icset_c(y0,y1,x0[best],x1[best]);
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
 libis_icmin_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_c(), libis_lt_icc()
 @else
 @brief 計算した中点が最小の最初の区間を選び、その後で出力精度に丸める。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmin_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_c(), libis_lt_icc()
 @endif
 */
void libis_icmin_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int best=0;
  for(int i=1;i<n;i++){
    if(libis_lt_icc(x0[i],x1[i],x0[best],x1[best])) best=i;
  }
  libis_icset_c(y0,y1,x0[best],x1[best]);
}

//ここまで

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
 libis_icmin_up_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_c(), libis_lt_cc()
 @else
 @brief n > 0 とし、出力丸めの前に上端が最小の最初の区間を選ぶ。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmin_up_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_c(), libis_lt_cc()
 @endif
 */
void libis_icmin_up_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int best=0;
  for(int i=1;i<n;i++){
    if(libis_lt_cc(x1[i],x1[best])) best=i;
  }
  libis_icset_c(y0,y1,x0[best],x1[best]);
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
 libis_icmin_down_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_c(), libis_lt_cc()
 @else
 @brief n > 0 とし、出力丸めの前に下端が最小の最初の区間を選ぶ。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icmin_down_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_c(), libis_lt_cc()
 @endif
 */
void libis_icmin_down_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int best=0;
  for(int i=1;i<n;i++){
    if(libis_lt_cc(x0[i],x0[best])) best=i;
  }
  libis_icset_c(y0,y1,x0[best],x1[best]);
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
 libis_irmax_up_abs_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_rget_prec(), libis_rvec_allocate_prec(), libis_irvec_abs_icvec(), libis_irmax_up_irvec()
 @else
 @brief 絶対値を表す区間のうち、上端が最大の最初の区間の両端を格納する。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmax_up_abs_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_rget_prec(), libis_rvec_allocate_prec(), libis_irvec_abs_icvec(), libis_irmax_up_irvec()
 @endif
 */
void libis_irmax_up_abs_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int prec;
  rmulti **ax0=NULL,**ax1=NULL;
  prec=MAX2(libis_rget_prec(y0),libis_rget_prec(y1));
  ax0=libis_rvec_allocate_prec(n,prec);
  ax1=libis_rvec_allocate_prec(n,prec);
  libis_irvec_abs_icvec(n,ax0,ax1,x0,x1);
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
 libis_irmin_down_abs_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_rget_prec(), libis_rvec_allocate_prec(), libis_irvec_abs_icvec(), libis_irmin_down_irvec()
 @else
 @brief 絶対値を表す区間のうち、下端が最小の最初の区間の両端を格納する。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 正の要素数。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmin_down_abs_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_rget_prec(), libis_rvec_allocate_prec(), libis_irvec_abs_icvec(), libis_irmin_down_irvec()
 @endif
 */
void libis_irmin_down_abs_icvec(rmulti *y0, rmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int prec;
  rmulti **ax0=NULL,**ax1=NULL;
  prec=MAX2(libis_rget_prec(y0),libis_rget_prec(y1));
  ax0=libis_rvec_allocate_prec(n,prec);
  ax1=libis_rvec_allocate_prec(n,prec);
  libis_irvec_abs_icvec(n,ax0,ax1,x0,x1);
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
 libis_icsum_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_d(), libis_icadd_cc()
 @else
 @brief 要素の総和。
 @param[out] y0 結果の下端。
 @param[out] y1 結果の上端。
 @param[in] n 寸法 n。
 @param[in] x0 下端。
 @param[in] x1 上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_icsum_icvec(y0, y1, n, x0, x1);
 @endcode
 @see libis_icset_d(), libis_icadd_cc()
 @endif
 */
void libis_icsum_icvec(cmulti *y0, cmulti *y1, int n, cmulti **x0, cmulti **x1)
{
  int i;
  libis_icset_d(y0,y1,0,0);
  for(i=0; i<n; i++){ libis_icadd_cc(y0,y1,y0,y1,x0[i],x1[i]); }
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
 libis_icvec_mul_icmat_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_d(), libis_icadd_mul_cc(), libis_icvec_copy_icvec()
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
 libis_icvec_mul_icmat_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_d(), libis_icadd_mul_cc(), libis_icvec_copy_icvec()
 @endif
 */
void libis_icvec_mul_icmat_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(libis_cvec_get_prec_max(m,y0),libis_cvec_get_prec_max(m,y1));
  CVA(z0,m,prec); CVA(z1,m,prec);
  for(i=0; i<m; i++){
    libis_icset_d(z0[i],z1[i],0,0);
    for(j=0; j<n; j++){
      libis_icadd_mul_cc(z0[i],z1[i],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[j],x1[j]);
    }
  }
  libis_icvec_copy_icvec(m,y0,y1,z0,z1);
  CVF(z0,m); CVF(z1,m);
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
 libis_icvec_add_mul_icmat_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_c(), libis_icadd_mul_cc(), libis_icvec_copy_icvec()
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
 libis_icvec_add_mul_icmat_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_c(), libis_icadd_mul_cc(), libis_icvec_copy_icvec()
 @endif
 */
void libis_icvec_add_mul_icmat_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(libis_cvec_get_prec_max(m,y0),libis_cvec_get_prec_max(m,y1));
  CVA(z0,m,prec); CVA(z1,m,prec);
  for(i=0; i<m; i++){
    libis_icset_c(z0[i],z1[i],y0[i],y1[i]);
    for(j=0; j<n; j++){
      libis_icadd_mul_cc(z0[i],z1[i],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[j],x1[j]);
    }
  }
  libis_icvec_copy_icvec(m,y0,y1,z0,z1);
  CVF(z0,m); CVF(z1,m);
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
 libis_icvec_sub_mul_icmat_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_c(), libis_icsub_mul_cc(), libis_icvec_copy_icvec()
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
 libis_icvec_sub_mul_icmat_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_c(), libis_icsub_mul_cc(), libis_icvec_copy_icvec()
 @endif
 */
void libis_icvec_sub_mul_icmat_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(libis_cvec_get_prec_max(m,y0),libis_cvec_get_prec_max(m,y1));
  CVA(z0,m,prec); CVA(z1,m,prec);
  for(i=0; i<m; i++){
    libis_icset_c(z0[i],z1[i],y0[i],y1[i]);
    for(j=0; j<n; j++){
      libis_icsub_mul_cc(z0[i],z1[i],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[j],x1[j]);
    }
  }
  libis_icvec_copy_icvec(m,y0,y1,z0,z1);
  CVF(z0,m); CVF(z1,m);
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
 libis_icvec_mul_icmat_t_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_d(), libis_icadd_mul_cc(), libis_icvec_copy_icvec()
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
 libis_icvec_mul_icmat_t_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_d(), libis_icadd_mul_cc(), libis_icvec_copy_icvec()
 @endif
 */
void libis_icvec_mul_icmat_t_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(libis_cvec_get_prec_max(n,y0),libis_cvec_get_prec_max(n,y1));
  CVA(z0,n,prec); CVA(z1,n,prec);
  for(j=0; j<n; j++){
    libis_icset_d(z0[j],z1[j],0,0);
    for(i=0; i<m; i++){
      libis_icadd_mul_cc(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  libis_icvec_copy_icvec(n,y0,y1,z0,z1);
  CVF(z0,n); CVF(z1,n);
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
 libis_icvec_add_mul_icmat_t_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_c(), libis_icadd_mul_cc(), libis_icvec_copy_icvec()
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
 libis_icvec_add_mul_icmat_t_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_c(), libis_icadd_mul_cc(), libis_icvec_copy_icvec()
 @endif
 */
void libis_icvec_add_mul_icmat_t_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(libis_cvec_get_prec_max(n,y0),libis_cvec_get_prec_max(n,y1));
  CVA(z0,n,prec); CVA(z1,n,prec);
  for(j=0; j<n; j++){
    libis_icset_c(z0[j],z1[j],y0[j],y1[j]);
    for(i=0; i<m; i++){
      libis_icadd_mul_cc(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  libis_icvec_copy_icvec(n,y0,y1,z0,z1);
  CVF(z0,n); CVF(z1,n);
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
 libis_icvec_sub_mul_icmat_t_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_c(), libis_icsub_mul_cc(), libis_icvec_copy_icvec()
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
 libis_icvec_sub_mul_icmat_t_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_c(), libis_icsub_mul_cc(), libis_icvec_copy_icvec()
 @endif
 */
void libis_icvec_sub_mul_icmat_t_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(libis_cvec_get_prec_max(n,y0),libis_cvec_get_prec_max(n,y1));
  CVA(z0,n,prec); CVA(z1,n,prec);
  for(j=0; j<n; j++){
    libis_icset_c(z0[j],z1[j],y0[j],y1[j]);
    for(i=0; i<m; i++){
      libis_icsub_mul_cc(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  libis_icvec_copy_icvec(n,y0,y1,z0,z1);
  CVF(z0,n); CVF(z1,n);
}

/**
 @if en
 @brief Matrix-vector operation `y = A^H x`.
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
 libis_icvec_mul_icmat_ct_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_d(), libis_icadd_dot_cc(), libis_icvec_copy_icvec()
 @else
 @brief 行列ベクトル演算 `y = A^H x`。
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
 libis_icvec_mul_icmat_ct_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_d(), libis_icadd_dot_cc(), libis_icvec_copy_icvec()
 @endif
 */
void libis_icvec_mul_icmat_ct_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(libis_cvec_get_prec_max(n,y0),libis_cvec_get_prec_max(n,y1));
  CVA(z0,n,prec); CVA(z1,n,prec);
  for(j=0; j<n; j++){
    libis_icset_d(z0[j],z1[j],0,0);
    for(i=0; i<m; i++){
      libis_icadd_dot_cc(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  libis_icvec_copy_icvec(n,y0,y1,z0,z1);
  CVF(z0,n); CVF(z1,n);
}

/**
 @if en
 @brief Matrix-vector operation `y += A^H x`.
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
 libis_icvec_add_mul_icmat_ct_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_c(), libis_icadd_dot_cc(), libis_icvec_copy_icvec()
 @else
 @brief 行列ベクトル演算 `y += A^H x`。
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
 libis_icvec_add_mul_icmat_ct_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_c(), libis_icadd_dot_cc(), libis_icvec_copy_icvec()
 @endif
 */
void libis_icvec_add_mul_icmat_ct_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(libis_cvec_get_prec_max(n,y0),libis_cvec_get_prec_max(n,y1));
  CVA(z0,n,prec); CVA(z1,n,prec);
  for(j=0; j<n; j++){
    libis_icset_c(z0[j],z1[j],y0[j],y1[j]);
    for(i=0; i<m; i++){
      libis_icadd_dot_cc(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  libis_icvec_copy_icvec(n,y0,y1,z0,z1);
  CVF(z0,n); CVF(z1,n);
}

/**
 @if en
 @brief Matrix-vector operation `y -= A^H x`.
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
 libis_icvec_sub_mul_icmat_ct_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_c(), libis_icsub_dot_cc(), libis_icvec_copy_icvec()
 @else
 @brief 行列ベクトル演算 `y -= A^H x`。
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
 libis_icvec_sub_mul_icmat_ct_icvec(m, n, y0, y1, A0, LDA0, A1, LDA1, x0, x1);
 @endcode
 @see libis_cvec_get_prec_max(), libis_icset_c(), libis_icsub_dot_cc(), libis_icvec_copy_icvec()
 @endif
 */
void libis_icvec_sub_mul_icmat_ct_icvec(int m, int n, cmulti **y0, cmulti **y1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **x0, cmulti **x1)
{
  int prec,i,j;
  cmulti **z0=NULL,**z1=NULL;
  prec=MAX2(libis_cvec_get_prec_max(n,y0),libis_cvec_get_prec_max(n,y1));
  CVA(z0,n,prec); CVA(z1,n,prec);
  for(j=0; j<n; j++){
    libis_icset_c(z0[j],z1[j],y0[j],y1[j]);
    for(i=0; i<m; i++){
      libis_icsub_dot_cc(z0[j],z1[j],MAT(A0,i,j,LDA0),MAT(A1,i,j,LDA1),x0[i],x1[i]);
    }
  }
  libis_icvec_copy_icvec(n,y0,y1,z0,z1);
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
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_icc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_icc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_icc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_icc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icc()
 @endif
 */
void libis_eq_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_icc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_icr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_icr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_icr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_icr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icr()
 @endif
 */
void libis_eq_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_icr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_irc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_irc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_irc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_irc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_irc()
 @endif
 */
void libis_eq_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_irc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_icz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_icz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_icz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_icz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icz()
 @endif
 */
void libis_eq_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_icz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_izc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_izc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_izc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_izc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_izc()
 @endif
 */
void libis_eq_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_izc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_icd(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_icd() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_icd(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_icd() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icd()
 @endif
 */
void libis_eq_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_icd(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_idc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_idc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_idc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_idc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_idc()
 @endif
 */
void libis_eq_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_idc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_icc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_icc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_icc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_icc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icc()
 @endif
 */
void libis_ne_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_icc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_icr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_icr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_icr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_icr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icr()
 @endif
 */
void libis_ne_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_icr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_irc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_irc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_irc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_irc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_irc()
 @endif
 */
void libis_ne_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_irc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_icz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_icz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_icz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_icz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icz()
 @endif
 */
void libis_ne_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_icz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_izc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_izc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_izc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_izc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_izc()
 @endif
 */
void libis_ne_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_izc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_icd(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_icd() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_icd(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_icd() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icd()
 @endif
 */
void libis_ne_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_icd(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_idc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_idc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_idc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_idc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_idc()
 @endif
 */
void libis_ne_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_idc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_icc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_icc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_icc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_icc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icc()
 @endif
 */
void libis_gt_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_icc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_icr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_icr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_icr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_icr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icr()
 @endif
 */
void libis_gt_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_icr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_irc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_irc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_irc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_irc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_irc()
 @endif
 */
void libis_gt_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_irc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_icz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_icz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_icz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_icz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icz()
 @endif
 */
void libis_gt_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_icz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_izc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_izc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_izc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_izc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_izc()
 @endif
 */
void libis_gt_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_izc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_icd(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_icd() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_icd(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_icd() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icd()
 @endif
 */
void libis_gt_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_icd(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_idc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_idc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_idc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_idc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_idc()
 @endif
 */
void libis_gt_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_idc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_icc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_icc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_icc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_icc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icc()
 @endif
 */
void libis_ge_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_icc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_icr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_icr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_icr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_icr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icr()
 @endif
 */
void libis_ge_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_icr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_irc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_irc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_irc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_irc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irc()
 @endif
 */
void libis_ge_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_irc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_icz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_icz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_icz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_icz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icz()
 @endif
 */
void libis_ge_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_icz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_izc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_izc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_izc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_izc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_izc()
 @endif
 */
void libis_ge_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_izc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_icd(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_icd() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_icd(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_icd() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icd()
 @endif
 */
void libis_ge_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_icd(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_idc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_idc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_idc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_idc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_idc()
 @endif
 */
void libis_ge_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_idc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_icc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_icc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_icc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_icc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icc()
 @endif
 */
void libis_lt_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_icc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_icr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_icr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_icr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_icr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icr()
 @endif
 */
void libis_lt_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_icr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_irc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_irc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_irc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_irc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_irc()
 @endif
 */
void libis_lt_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_irc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_icz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_icz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_icz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_icz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icz()
 @endif
 */
void libis_lt_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_icz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_izc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_izc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_izc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_izc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_izc()
 @endif
 */
void libis_lt_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_izc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_icd(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_icd() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_icd(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_icd() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icd()
 @endif
 */
void libis_lt_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_icd(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_idc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_idc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_idc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_idc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_idc()
 @endif
 */
void libis_lt_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_idc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_icc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_icc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_icc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_icc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_icvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icc()
 @endif
 */
void libis_le_icvec_icvec(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_icc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_icr(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_icr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_icr(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_icr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_icvec_irvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icr()
 @endif
 */
void libis_le_icvec_irvec(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  **y0, rmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_icr(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_irc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_irc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_irc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_irc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_irvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_irc()
 @endif
 */
void libis_le_irvec_icvec(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_irc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_icz(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_icz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_icz(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_icz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_icvec_izvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icz()
 @endif
 */
void libis_le_icvec_izvec(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex *y0, dcomplex *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_icz(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_izc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_izc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_izc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_izc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_izvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_izc()
 @endif
 */
void libis_le_izvec_icvec(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_izc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_icd(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_icd() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_icd(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_icd() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_icvec_idvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icd()
 @endif
 */
void libis_le_icvec_idvec(int n, int *z, cmulti  **x0, cmulti  **x1, double   *y0, double   *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_icd(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_idc(x0[i],x1[i],y0[i],y1[i])`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoints of the right intervals.
 @param[in] y1 Upper endpoints of the right intervals.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_idc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_idc(x0[i],x1[i],y0[i],y1[i])` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 右辺の各区間の下端。
 @param[in] y1 右辺の各区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_idc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_idvec_icvec(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_idc()
 @endif
 */
void libis_le_idvec_icvec(int n, int *z, double   *x0, double   *x1, cmulti  **y0, cmulti  **y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_idc(x0[i],x1[i],y0[i],y1[i]); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_icc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_icc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_icc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_icc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icc()
 @endif
 */
void libis_eq_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_icc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_icr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_icr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_icr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_icr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icr()
 @endif
 */
void libis_eq_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_icr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_irc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_irc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_irc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_irc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_irc()
 @endif
 */
void libis_eq_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_irc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_icz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_icz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_icz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_icz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icz()
 @endif
 */
void libis_eq_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_icz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_izc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_izc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_izc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_izc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_izc()
 @endif
 */
void libis_eq_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_izc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_icd(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_icd() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_icd(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_icd() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_icd()
 @endif
 */
void libis_eq_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_icd(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_eq_idc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_eq_idc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_eq_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_eq_idc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_eq_idc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_eq_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_eq_idc()
 @endif
 */
void libis_eq_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_eq_idc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_icc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_icc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_icc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_icc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icc()
 @endif
 */
void libis_ne_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_icc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_icr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_icr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_icr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_icr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icr()
 @endif
 */
void libis_ne_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_icr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_irc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_irc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_irc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_irc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_irc()
 @endif
 */
void libis_ne_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_irc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_icz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_icz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_icz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_icz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icz()
 @endif
 */
void libis_ne_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_icz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_izc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_izc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_izc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_izc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_izc()
 @endif
 */
void libis_ne_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_izc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_icd(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_icd() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_icd(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_icd() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_icd()
 @endif
 */
void libis_ne_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_icd(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ne_idc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ne_idc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ne_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ne_idc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ne_idc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ne_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ne_idc()
 @endif
 */
void libis_ne_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ne_idc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_icc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_icc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_icc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_icc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icc()
 @endif
 */
void libis_gt_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_icc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_icr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_icr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_icr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_icr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icr()
 @endif
 */
void libis_gt_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_icr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_irc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_irc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_irc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_irc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_irc()
 @endif
 */
void libis_gt_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_irc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_icz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_icz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_icz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_icz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icz()
 @endif
 */
void libis_gt_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_icz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_izc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_izc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_izc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_izc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_izc()
 @endif
 */
void libis_gt_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_izc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_icd(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_icd() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_icd(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_icd() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_icd()
 @endif
 */
void libis_gt_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_icd(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_gt_idc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_gt_idc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_gt_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_gt_idc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_gt_idc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_gt_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_gt_idc()
 @endif
 */
void libis_gt_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_gt_idc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_icc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_icc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_icc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_icc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icc()
 @endif
 */
void libis_ge_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_icc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_icr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_icr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_icr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_icr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icr()
 @endif
 */
void libis_ge_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_icr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_irc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_irc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_irc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_irc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_irc()
 @endif
 */
void libis_ge_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_irc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_icz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_icz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_icz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_icz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icz()
 @endif
 */
void libis_ge_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_icz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_izc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_izc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_izc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_izc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_izc()
 @endif
 */
void libis_ge_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_izc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_icd(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_icd() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_icd(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_icd() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_icd()
 @endif
 */
void libis_ge_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_icd(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_ge_idc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_ge_idc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_ge_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_ge_idc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_ge_idc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_ge_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_ge_idc()
 @endif
 */
void libis_ge_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_ge_idc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_icc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_icc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_icc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_icc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icc()
 @endif
 */
void libis_lt_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_icc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_icr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_icr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_icr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_icr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icr()
 @endif
 */
void libis_lt_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_icr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_irc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_irc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_irc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_irc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_irc()
 @endif
 */
void libis_lt_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_irc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_icz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_icz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_icz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_icz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icz()
 @endif
 */
void libis_lt_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_icz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_izc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_izc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_izc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_izc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_izc()
 @endif
 */
void libis_lt_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_izc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_icd(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_icd() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_icd(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_icd() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_icd()
 @endif
 */
void libis_lt_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_icd(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_lt_idc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_lt_idc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_lt_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_lt_idc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_lt_idc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_lt_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_lt_idc()
 @endif
 */
void libis_lt_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_lt_idc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_icc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_icc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_icc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_icc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_icvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icc()
 @endif
 */
void libis_le_icvec_icscalar(int n, int *z, cmulti  **x0, cmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_icc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_icr(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_icr() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icr()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_icr(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_icr() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_icvec_irscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icr()
 @endif
 */
void libis_le_icvec_irscalar(int n, int *z, cmulti  **x0, cmulti  **x1, rmulti  *y0, rmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_icr(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_irc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_irc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_irc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_irc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_irc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_irvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_irc()
 @endif
 */
void libis_le_irvec_icscalar(int n, int *z, rmulti  **x0, rmulti  **x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_irc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_icz(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_icz() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icz()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_icz(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_icz() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_icvec_izscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icz()
 @endif
 */
void libis_le_icvec_izscalar(int n, int *z, cmulti  **x0, cmulti  **x1, dcomplex y0, dcomplex y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_icz(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_izc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_izc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_izc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_izc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_izc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_izvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_izc()
 @endif
 */
void libis_le_izvec_icscalar(int n, int *z, dcomplex *x0, dcomplex *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_izc(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_icd(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_icd() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icd()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_icd(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_icd() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_icvec_idscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_icd()
 @endif
 */
void libis_le_icvec_idscalar(int n, int *z, cmulti  **x0, cmulti  **x1, double   y0, double   y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_icd(x0[i],x1[i],y0,y1); }}
/**
 @if en
 @brief Comparison mask. For `0 <= i < n`, evaluate `z[i]=libis_le_idc(x0[i],x1[i],y0,y1)`.
 @param[in] n Iteration count for i (nonnegative).
 @param[out] z Integer mask (1 true, 0 false).
 @param[in] x0 Lower endpoints of the left intervals.
 @param[in] x1 Upper endpoints of the left intervals.
 @param[in] y0 Lower endpoint of the common right interval.
 @param[in] y1 Upper endpoint of the common right interval.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. libis_le_idc() defines comparison and NaN handling. The mask is exact.
 @note Compare computed midpoints. Equal midpoints need not imply equal endpoints. Compare real then imaginary parts, or magnitude then argument in polar mode.
 @code{.c}
 libis_le_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_idc()
 @else
 @brief 比較結果の整数配列。`0 <= i < n` の各添字で `z[i]=libis_le_idc(x0[i],x1[i],y0,y1)` を実行する。
 @param[in] n i の反復数（非負）。
 @param[out] z 真なら 1、偽なら 0 を格納する整数配列。
 @param[in] x0 左辺の各区間の下端。
 @param[in] x1 左辺の各区間の上端。
 @param[in] y0 全要素に共通する右辺区間の下端。
 @param[in] y1 全要素に共通する右辺区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 比較と NaN の扱いは libis_le_idc() に従う。判定値の丸めなし。
 @note 計算した中点を比較する。中点が等しくても端点が一致するとは限らない。実部、虚部の順に比較する。極座標モードでは絶対値、偏角の順に比較する。
 @code{.c}
 libis_le_idvec_icscalar(n, z, x0, x1, y0, y1);
 @endcode
 @see libis_le_idc()
 @endif
 */
void libis_le_idvec_icscalar(int n, int *z, double   *x0, double   *x1, cmulti  *y0, cmulti  *y1){ int i; for(i=0; i<n; i++){ z[i]=libis_le_idc(x0[i],x1[i],y0,y1); }}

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
 int result = libis_icvec_has_nan_finite(n, x0, x1, y0, y1);
 @endcode
 @see libis_icis_nan(), libis_icis_finite()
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
 int result = libis_icvec_has_nan_finite(n, x0, x1, y0, y1);
 @endcode
 @see libis_icis_nan(), libis_icis_finite()
 @endif
 */
int libis_icvec_has_nan_finite(int n, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1)
{
  int i;
  for(i=0; i<n; i++){ if(libis_icis_nan(x0[i],x1[i]) && libis_icis_finite(y0[i],y1[i])){ return 1; } }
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
 int result = libis_icvec_has_nan_finite_finite(n, x0, x1, y0, y1, z0, z1);
 @endcode
 @see libis_icis_nan(), libis_icis_finite()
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
 int result = libis_icvec_has_nan_finite_finite(n, x0, x1, y0, y1, z0, z1);
 @endcode
 @see libis_icis_nan(), libis_icis_finite()
 @endif
 */
int libis_icvec_has_nan_finite_finite(int n, cmulti **x0, cmulti **x1, cmulti **y0, cmulti **y1, cmulti **z0, cmulti **z1)
{
  int i;
  for(i=0; i<n; i++){ if(libis_icis_nan(x0[i],x1[i]) && libis_icis_finite(y0[i],y1[i]) && libis_icis_finite(z0[i],z1[i])){ return 1; } }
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
