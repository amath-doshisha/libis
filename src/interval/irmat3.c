/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_rmulti.h"
#include"is_irmulti.h"
#include"is_irmat3.h"
#include"is_irmat.h"

/**
 @file irmat3.c
 @if en
 @brief Three-dimensional array operations for multiple-precision real intervals.
 @see @ref irmulti.c, @ref irvec.c, @ref irmat.c
 @else
 @brief 多倍長精度の実区間を用いた3 次元配列の演算。
 @see @ref irmulti.c, @ref irvec.c, @ref irmat.c
 @endif
 */

/** @name irmulti型の3次元配列値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irset_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] B0 Lower endpoints of the output intervals.
 @param[out] B1 Upper endpoints of the output intervals.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irset_r().
 @code{.c}
 libis_irmat3_copy(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irset_r()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irset_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] B0 出力区間の下端。
 @param[out] B1 出力区間の上端。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irset_r() に従う。
 @code{.c}
 libis_irmat3_copy(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irset_r()
 @endif
 */
void libis_irmat3_copy(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irset_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irset_d(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] B0 Lower endpoints of the output intervals.
 @param[out] B1 Upper endpoints of the output intervals.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irset_d().
 @code{.c}
 libis_irmat3_set_d(m, n, l, B0, B1, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_irset_d()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irset_d(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] B0 出力区間の下端。
 @param[out] B1 出力区間の上端。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irset_d() に従う。
 @code{.c}
 libis_irmat3_set_d(m, n, l, B0, B1, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see libis_irset_d()
 @endif
 */
void libis_irmat3_set_d(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, double *A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        libis_irset_d(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irset_d(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] C0 Lower endpoints of the output intervals.
 @param[out] C1 Upper endpoints of the output intervals.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irset_d().
 @code{.c}
 libis_irmat3_set_dd(m, n, l, C0, C1, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_irset_d()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irset_d(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] C0 出力区間の下端。
 @param[out] C1 出力区間の上端。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irset_d() に従う。
 @code{.c}
 libis_irmat3_set_dd(m, n, l, C0, C1, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see libis_irset_d()
 @endif
 */
void libis_irmat3_set_dd(int m, int n, int l, rmulti **C0, rmulti **C1, int LDC1, int LDC2, double *A, int LDA1, int LDA2, double *B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        libis_irset_d(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/** @} */
/** @name irmulti型の3次元配列に関する関数 */
/** @{ */

/**
 @if en
 @brief Midpoint. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irmid_r(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] mid Midpoints.
 @param[in] LD1mid Physical extent used in the offset below, in elements.
 @param[in] LD2mid Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irmid_r().
 @code{.c}
 libis_rmat3_mid_irmat3(m, n, l, mid, LD1mid, LD2mid, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irmid_r()
 @else
 @brief 中点。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irmid_r(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] mid 各区間の中点。
 @param[in] LD1mid 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LD2mid 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irmid_r() に従う。
 @code{.c}
 libis_rmat3_mid_irmat3(m, n, l, mid, LD1mid, LD2mid, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irmid_r()
 @endif
 */
void libis_rmat3_mid_irmat3(int m, int n, int l, rmulti **mid, int LD1mid, int LD2mid, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irmid_r(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Radius. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irrad_r(MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] rad Radii.
 @param[in] LD1rad Physical extent used in the offset below, in elements.
 @param[in] LD2rad Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irrad_r().
 @code{.c}
 libis_rmat3_rad_irmat3(m, n, l, rad, LD1rad, LD2rad, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irrad_r()
 @else
 @brief 半径。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irrad_r(MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] rad 各区間の半径。
 @param[in] LD1rad 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LD2rad 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irrad_r() に従う。
 @code{.c}
 libis_rmat3_rad_irmat3(m, n, l, rad, LD1rad, LD2rad, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irrad_r()
 @endif
 */
void libis_rmat3_rad_irmat3(int m, int n, int l, rmulti **rad, int LD1rad, int LD2rad, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irrad_r(MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Midpoint and radius. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irmr(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] mid Midpoints.
 @param[in] LD1mid Physical extent used in the offset below, in elements.
 @param[in] LD2mid Physical extent used in the offset below, in elements.
 @param[out] rad Radii.
 @param[in] LD1rad Physical extent used in the offset below, in elements.
 @param[in] LD2rad Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irmr().
 @code{.c}
 libis_irmat3_mr(m, n, l, mid, LD1mid, LD2mid, rad, LD1rad, LD2rad, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irmr()
 @else
 @brief 中点と半径。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irmr(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] mid 各区間の中点。
 @param[in] LD1mid 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LD2mid 下記の添字計算で用いる格納寸法（要素単位）。
 @param[out] rad 各区間の半径。
 @param[in] LD1rad 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LD2rad 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irmr() に従う。
 @code{.c}
 libis_irmat3_mr(m, n, l, mid, LD1mid, LD2mid, rad, LD1rad, LD2rad, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irmr()
 @endif
 */
void libis_irmat3_mr(int m, int n, int l, rmulti **mid, int LD1mid, int LD2mid, rmulti **rad, int LD1rad, int LD2rad, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irmr(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Negation. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irneg_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] B0 Lower endpoints of the output intervals.
 @param[out] B1 Upper endpoints of the output intervals.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irneg_r().
 @code{.c}
 libis_irmat3_neg(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irneg_r()
 @else
 @brief 符号反転。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irneg_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] B0 出力区間の下端。
 @param[out] B1 出力区間の上端。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irneg_r() に従う。
 @code{.c}
 libis_irmat3_neg(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irneg_r()
 @endif
 */
void libis_irmat3_neg(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irneg_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_iradd_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] Z0 Lower endpoints of the output intervals.
 @param[out] Z1 Upper endpoints of the output intervals.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Lower endpoints of the input intervals.
 @param[in] X1 Upper endpoints of the input intervals.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Lower endpoints of the input intervals.
 @param[in] Y1 Upper endpoints of the input intervals.
 @param[in] LDY1 Physical extent used in the offset below, in elements.
 @param[in] LDY2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_iradd_rr().
 @code{.c}
 libis_irmat3_add(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see libis_iradd_rr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_iradd_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] Z0 出力区間の下端。
 @param[out] Z1 出力区間の上端。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 入力区間の下端。
 @param[in] X1 入力区間の上端。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 入力区間の下端。
 @param[in] Y1 入力区間の上端。
 @param[in] LDY1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDY2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_iradd_rr() に従う。
 @code{.c}
 libis_irmat3_add(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see libis_iradd_rr()
 @endif
 */
void libis_irmat3_add(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k; 
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_iradd_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }  
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_iradd_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] Z0 Lower endpoints of the output intervals.
 @param[out] Z1 Upper endpoints of the output intervals.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Lower endpoints of the input intervals.
 @param[in] X1 Upper endpoints of the input intervals.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Lower endpoint of the interval shared across all entries.
 @param[in] Y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_iradd_rr().
 @code{.c}
 libis_irmat3_add_r(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see libis_iradd_rr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_iradd_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] Z0 出力区間の下端。
 @param[out] Z1 出力区間の上端。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 入力区間の下端。
 @param[in] X1 入力区間の上端。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 全要素で共通の入力区間の下端。
 @param[in] Y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_iradd_rr() に従う。
 @code{.c}
 libis_irmat3_add_r(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see libis_iradd_rr()
 @endif
 */
void libis_irmat3_add_r(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti *Y0, rmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_iradd_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] Z0 Lower endpoints of the output intervals.
 @param[out] Z1 Upper endpoints of the output intervals.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Lower endpoints of the input intervals.
 @param[in] X1 Upper endpoints of the input intervals.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Lower endpoints of the input intervals.
 @param[in] Y1 Upper endpoints of the input intervals.
 @param[in] LDY1 Physical extent used in the offset below, in elements.
 @param[in] LDY2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irsub_rr().
 @code{.c}
 libis_irmat3_sub(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see libis_irsub_rr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] Z0 出力区間の下端。
 @param[out] Z1 出力区間の上端。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 入力区間の下端。
 @param[in] X1 入力区間の上端。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 入力区間の下端。
 @param[in] Y1 入力区間の上端。
 @param[in] LDY1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDY2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irsub_rr() に従う。
 @code{.c}
 libis_irmat3_sub(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see libis_irsub_rr()
 @endif
 */
void libis_irmat3_sub(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] Z0 Lower endpoints of the output intervals.
 @param[out] Z1 Upper endpoints of the output intervals.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Lower endpoint of the interval shared across all entries.
 @param[in] X1 Upper endpoint of the interval shared across all entries.
 @param[in] Y0 Lower endpoints of the input intervals.
 @param[in] Y1 Upper endpoints of the input intervals.
 @param[in] LDY1 Physical extent used in the offset below, in elements.
 @param[in] LDY2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irsub_rr().
 @code{.c}
 libis_irmat3_sub_r1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see libis_irsub_rr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] Z0 出力区間の下端。
 @param[out] Z1 出力区間の上端。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 全要素で共通の入力区間の下端。
 @param[in] X1 全要素で共通の入力区間の上端。
 @param[in] Y0 入力区間の下端。
 @param[in] Y1 入力区間の上端。
 @param[in] LDY1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDY2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irsub_rr() に従う。
 @code{.c}
 libis_irmat3_sub_r1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see libis_irsub_rr()
 @endif
 */
void libis_irmat3_sub_r1(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti *X0, rmulti *X1, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] Z0 Lower endpoints of the output intervals.
 @param[out] Z1 Upper endpoints of the output intervals.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Lower endpoints of the input intervals.
 @param[in] X1 Upper endpoints of the input intervals.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Lower endpoint of the interval shared across all entries.
 @param[in] Y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irsub_rr().
 @code{.c}
 libis_irmat3_sub_r2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see libis_irsub_rr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] Z0 出力区間の下端。
 @param[out] Z1 出力区間の上端。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 入力区間の下端。
 @param[in] X1 入力区間の上端。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 全要素で共通の入力区間の下端。
 @param[in] Y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irsub_rr() に従う。
 @code{.c}
 libis_irmat3_sub_r2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see libis_irsub_rr()
 @endif
 */
void libis_irmat3_sub_r2(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti *Y0, rmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irmul_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] Z0 Lower endpoints of the output intervals.
 @param[out] Z1 Upper endpoints of the output intervals.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Lower endpoints of the input intervals.
 @param[in] X1 Upper endpoints of the input intervals.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Lower endpoints of the input intervals.
 @param[in] Y1 Upper endpoints of the input intervals.
 @param[in] LDY1 Physical extent used in the offset below, in elements.
 @param[in] LDY2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irmul_rr().
 @code{.c}
 libis_irmat3_mul(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see libis_irmul_rr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irmul_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] Z0 出力区間の下端。
 @param[out] Z1 出力区間の上端。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 入力区間の下端。
 @param[in] X1 入力区間の上端。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 入力区間の下端。
 @param[in] Y1 入力区間の上端。
 @param[in] LDY1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDY2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irmul_rr() に従う。
 @code{.c}
 libis_irmat3_mul(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see libis_irmul_rr()
 @endif
 */
void libis_irmat3_mul(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irmul_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irmul_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] Z0 Lower endpoints of the output intervals.
 @param[out] Z1 Upper endpoints of the output intervals.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Lower endpoints of the input intervals.
 @param[in] X1 Upper endpoints of the input intervals.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Lower endpoint of the interval shared across all entries.
 @param[in] Y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irmul_rr().
 @code{.c}
 libis_irmat3_mul_r(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see libis_irmul_rr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irmul_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] Z0 出力区間の下端。
 @param[out] Z1 出力区間の上端。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 入力区間の下端。
 @param[in] X1 入力区間の上端。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 全要素で共通の入力区間の下端。
 @param[in] Y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irmul_rr() に従う。
 @code{.c}
 libis_irmat3_mul_r(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see libis_irmul_rr()
 @endif
 */
void libis_irmat3_mul_r(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti *Y0, rmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irmul_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] Z0 Lower endpoints of the output intervals.
 @param[out] Z1 Upper endpoints of the output intervals.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Lower endpoints of the input intervals.
 @param[in] X1 Upper endpoints of the input intervals.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Lower endpoints of the input intervals.
 @param[in] Y1 Upper endpoints of the input intervals.
 @param[in] LDY1 Physical extent used in the offset below, in elements.
 @param[in] LDY2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irdiv_rr().
 @code{.c}
 libis_irmat3_div(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see libis_irdiv_rr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] Z0 出力区間の下端。
 @param[out] Z1 出力区間の上端。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 入力区間の下端。
 @param[in] X1 入力区間の上端。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 入力区間の下端。
 @param[in] Y1 入力区間の上端。
 @param[in] LDY1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDY2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irdiv_rr() に従う。
 @code{.c}
 libis_irmat3_div(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see libis_irdiv_rr()
 @endif
 */
void libis_irmat3_div(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] Z0 Lower endpoints of the output intervals.
 @param[out] Z1 Upper endpoints of the output intervals.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Lower endpoint of the interval shared across all entries.
 @param[in] X1 Upper endpoint of the interval shared across all entries.
 @param[in] Y0 Lower endpoints of the input intervals.
 @param[in] Y1 Upper endpoints of the input intervals.
 @param[in] LDY1 Physical extent used in the offset below, in elements.
 @param[in] LDY2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irdiv_rr().
 @code{.c}
 libis_irmat3_div_r1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see libis_irdiv_rr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] Z0 出力区間の下端。
 @param[out] Z1 出力区間の上端。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 全要素で共通の入力区間の下端。
 @param[in] X1 全要素で共通の入力区間の上端。
 @param[in] Y0 入力区間の下端。
 @param[in] Y1 入力区間の上端。
 @param[in] LDY1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDY2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irdiv_rr() に従う。
 @code{.c}
 libis_irmat3_div_r1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see libis_irdiv_rr()
 @endif
 */
void libis_irmat3_div_r1(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti *X0, rmulti *X1, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}


/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] Z0 Lower endpoints of the output intervals.
 @param[out] Z1 Upper endpoints of the output intervals.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Lower endpoints of the input intervals.
 @param[in] X1 Upper endpoints of the input intervals.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Lower endpoint of the interval shared across all entries.
 @param[in] Y1 Upper endpoint of the interval shared across all entries.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irdiv_rr().
 @code{.c}
 libis_irmat3_div_r2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see libis_irdiv_rr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] Z0 出力区間の下端。
 @param[out] Z1 出力区間の上端。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 入力区間の下端。
 @param[in] X1 入力区間の上端。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 全要素で共通の入力区間の下端。
 @param[in] Y1 全要素で共通の入力区間の上端。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irdiv_rr() に従う。
 @code{.c}
 libis_irmat3_div_r2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see libis_irdiv_rr()
 @endif
 */
void libis_irmat3_div_r2(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti *Y0, rmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Absolute value. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `libis_irabs_r(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
 @param[in] m Number of input rows (nonnegative).
 @param[in] n Number of columns (nonnegative).
 @param[in] l Number of planes (nonnegative).
 @param[out] C0 Lower endpoints of the output intervals.
 @param[out] C1 Upper endpoints of the output intervals.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A0 Lower endpoints of the input intervals.
 @param[in] A1 Upper endpoints of the input intervals.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow libis_irabs_r().
 @code{.c}
 libis_irmat3_abs(m, n, l, C0, C1, LDC1, LDC2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irabs_r()
 @else
 @brief 絶対値。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `libis_irabs_r(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m 入力の行数（非負）。
 @param[in] n 列数（非負）。
 @param[in] l 第 3 次元の要素数（非負）。
 @param[out] C0 出力区間の下端。
 @param[out] C1 出力区間の上端。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 入力区間の下端。
 @param[in] A1 入力区間の上端。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは libis_irabs_r() に従う。
 @code{.c}
 libis_irmat3_abs(m, n, l, C0, C1, LDC1, LDC2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irabs_r()
 @endif
 */
void libis_irmat3_abs(int m, int n, int l, rmulti **C0, rmulti **C1, int LDC1, int LDC2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	libis_irabs_r(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Sum each column. Write n consecutive results per plane starting at k*LDB1*LDB2.
 @param[in] m Positive row count.
 @param[in] n Column count.
 @param[in] l Dimension l.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] LDB2 Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irmat3_sum(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irvec_sum_irmat()
 @else
 @brief 各列の和を求める。各平面に対して位置 k*LDB1*LDB2 から連続する n 要素に結果を格納する。
 @param[in] m 正の行数。
 @param[in] n 列数。
 @param[in] l 寸法 l。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] LDB2 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmat3_sum(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irvec_sum_irmat()
 @endif
 */
void libis_irmat3_sum(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti**A1, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    libis_irvec_sum_irmat(m,n,&MAT3(B0,0,0,k,LDB1,LDB2),&MAT3(B1,0,0,k,LDB1,LDB2),&MAT3(A0,0,0,k,LDA1,LDA2),&MAT3(A1,0,0,k,LDA1,LDA2),LDA1);
  }
}

/**
 @if en
 @brief Select the first interval with the largest computed midpoint in each column. Write n consecutive results per plane starting at k*LDB1*LDB2.
 @param[in] m Positive row count.
 @param[in] n Column count.
 @param[in] l Dimension l.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] LDB2 Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irmat3_max(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irvec_max_irmat()
 @else
 @brief 各列で計算した中点が最大の最初の区間を選ぶ。各平面に対して位置 k*LDB1*LDB2 から連続する n 要素に結果を格納する。
 @param[in] m 正の行数。
 @param[in] n 列数。
 @param[in] l 寸法 l。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] LDB2 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmat3_max(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irvec_max_irmat()
 @endif
 */
void libis_irmat3_max(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    libis_irvec_max_irmat(m,n,&MAT3(B0,0,0,k,LDB1,LDB2),&MAT3(B1,0,0,k,LDB1,LDB2),&MAT3(A0,0,0,k,LDA1,LDA2),&MAT3(A1,0,0,k,LDA1,LDA2),LDA1);
  }
}

/**
 @if en
 @brief Select the first interval with the largest upper endpoint in each column. Write n consecutive results per plane starting at k*LDB1*LDB2.
 @param[in] m Positive row count.
 @param[in] n Column count.
 @param[in] l Dimension l.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] LDB2 Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irmat3_umax(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irvec_umax_irmat()
 @else
 @brief 各列で上端が最大の最初の区間を選ぶ。各平面に対して位置 k*LDB1*LDB2 から連続する n 要素に結果を格納する。
 @param[in] m 正の行数。
 @param[in] n 列数。
 @param[in] l 寸法 l。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] LDB2 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmat3_umax(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irvec_umax_irmat()
 @endif
 */
void libis_irmat3_umax(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    libis_irvec_umax_irmat(m,n,&MAT3(B0,0,0,k,LDB1,LDB2),&MAT3(B1,0,0,k,LDB1,LDB2),&MAT3(A0,0,0,k,LDA1,LDA2),&MAT3(A1,0,0,k,LDA1,LDA2),LDA1);
  }
}

/**
 @if en
 @brief Select the first interval with the smallest computed midpoint in each column. Write n consecutive results per plane starting at k*LDB1*LDB2.
 @param[in] m Positive row count.
 @param[in] n Column count.
 @param[in] l Dimension l.
 @param[out] B0 Lower result bounds.
 @param[out] B1 Upper result bounds.
 @param[in] LDB1 Leading dimension in elements.
 @param[in] LDB2 Leading dimension in elements.
 @param[in] A0 Lower bounds.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] LDA2 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Storage offset: i + LD1*(j + LD2*k). Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_irmat3_min(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irvec_min_irmat()
 @else
 @brief 各列で計算した中点が最小の最初の区間を選ぶ。各平面に対して位置 k*LDB1*LDB2 から連続する n 要素に結果を格納する。
 @param[in] m 正の行数。
 @param[in] n 列数。
 @param[in] l 寸法 l。
 @param[out] B0 結果の下端。
 @param[out] B1 結果の上端。
 @param[in] LDB1 格納寸法（要素単位）。
 @param[in] LDB2 格納寸法（要素単位）。
 @param[in] A0 下端。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] LDA2 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 格納位置は i + LD1*(j + LD2*k)。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_irmat3_min(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see libis_irvec_min_irmat()
 @endif
 */
void libis_irmat3_min(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    libis_irvec_min_irmat(m,n,&MAT3(B0,0,0,k,LDB1,LDB2),&MAT3(B1,0,0,k,LDB1,LDB2),&MAT3(A0,0,0,k,LDA1,LDA2),&MAT3(A1,0,0,k,LDA1,LDA2),LDA1);
  }
}

/** @} */
