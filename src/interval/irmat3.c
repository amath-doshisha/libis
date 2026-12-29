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
 @file  irmat3.c
 @brief 多倍長精度実数型irmultiの3次元配列に関する関数の定義
 @details rmulti型の関数に関する定義は @ref rmulti.c を参照のこと.
          rmulti型のベクトルの関数に関する定義は @ref rvec.c を参照のこと.
          rmulti型の行列の関数に関する定義は @ref rmat.c を参照のこと.
 */

/** @name irmulti型の3次元配列値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irset_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B0 Writable result storage.
 @param[out] B1 Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A0 Input array indexed in the expression.
 @param[in] A1 Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irset_r().
 @code{.c}
 irmat3_copy(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see irset_r()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irset_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B0 書き込み可能な結果格納先。
 @param[out] B1 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 式中の添字で参照する入力配列。
 @param[in] A1 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irset_r() に従う。
 @code{.c}
 irmat3_copy(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see irset_r()
 @endif
 */
void irmat3_copy(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irset_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irset_d(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B0 Writable result storage.
 @param[out] B1 Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irset_d().
 @code{.c}
 irmat3_set_d(m, n, l, B0, B1, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see irset_d()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irset_d(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B0 書き込み可能な結果格納先。
 @param[out] B1 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irset_d() に従う。
 @code{.c}
 irmat3_set_d(m, n, l, B0, B1, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see irset_d()
 @endif
 */
void irmat3_set_d(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, double *A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        irset_d(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irset_d(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C0 Writable result storage.
 @param[out] C1 Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irset_d().
 @code{.c}
 irmat3_set_dd(m, n, l, C0, C1, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see irset_d()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irset_d(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C0 書き込み可能な結果格納先。
 @param[out] C1 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irset_d() に従う。
 @code{.c}
 irmat3_set_dd(m, n, l, C0, C1, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see irset_d()
 @endif
 */
void irmat3_set_dd(int m, int n, int l, rmulti **C0, rmulti **C1, int LDC1, int LDC2, double *A, int LDA1, int LDA2, double *B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        irset_d(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/** @} */
/** @name irmulti型の3次元配列に関する関数 */
/** @{ */

/**
 @if en
 @brief Midpoint. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irmid_r(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] mid Writable result storage.
 @param[in] LD1mid Physical extent used in the offset below, in elements.
 @param[in] LD2mid Physical extent used in the offset below, in elements.
 @param[in] A0 Input array indexed in the expression.
 @param[in] A1 Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irmid_r().
 @code{.c}
 irmat3_mid(m, n, l, mid, LD1mid, LD2mid, A0, A1, LDA1, LDA2);
 @endcode
 @see irmid_r()
 @else
 @brief 中点。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irmid_r(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] mid 書き込み可能な結果格納先。
 @param[in] LD1mid 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LD2mid 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 式中の添字で参照する入力配列。
 @param[in] A1 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irmid_r() に従う。
 @code{.c}
 irmat3_mid(m, n, l, mid, LD1mid, LD2mid, A0, A1, LDA1, LDA2);
 @endcode
 @see irmid_r()
 @endif
 */
void irmat3_mid(int m, int n, int l, rmulti **mid, int LD1mid, int LD2mid, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irmid_r(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Radius. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irrad_r(MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] rad Writable result storage.
 @param[in] LD1rad Physical extent used in the offset below, in elements.
 @param[in] LD2rad Physical extent used in the offset below, in elements.
 @param[in] A0 Input array indexed in the expression.
 @param[in] A1 Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irrad_r().
 @code{.c}
 irmat3_rad(m, n, l, rad, LD1rad, LD2rad, A0, A1, LDA1, LDA2);
 @endcode
 @see irrad_r()
 @else
 @brief 半径。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irrad_r(MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] rad 書き込み可能な結果格納先。
 @param[in] LD1rad 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LD2rad 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 式中の添字で参照する入力配列。
 @param[in] A1 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irrad_r() に従う。
 @code{.c}
 irmat3_rad(m, n, l, rad, LD1rad, LD2rad, A0, A1, LDA1, LDA2);
 @endcode
 @see irrad_r()
 @endif
 */
void irmat3_rad(int m, int n, int l, rmulti **rad, int LD1rad, int LD2rad, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irrad_r(MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Midpoint and radius. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irmr(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] mid Writable result storage.
 @param[in] LD1mid Physical extent used in the offset below, in elements.
 @param[in] LD2mid Physical extent used in the offset below, in elements.
 @param[out] rad Writable result storage.
 @param[in] LD1rad Physical extent used in the offset below, in elements.
 @param[in] LD2rad Physical extent used in the offset below, in elements.
 @param[in] A0 Input array indexed in the expression.
 @param[in] A1 Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irmr().
 @code{.c}
 irmat3_mr(m, n, l, mid, LD1mid, LD2mid, rad, LD1rad, LD2rad, A0, A1, LDA1, LDA2);
 @endcode
 @see irmr()
 @else
 @brief 中点と半径。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irmr(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] mid 書き込み可能な結果格納先。
 @param[in] LD1mid 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LD2mid 下記の添字計算で用いる格納寸法（要素単位）。
 @param[out] rad 書き込み可能な結果格納先。
 @param[in] LD1rad 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LD2rad 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 式中の添字で参照する入力配列。
 @param[in] A1 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irmr() に従う。
 @code{.c}
 irmat3_mr(m, n, l, mid, LD1mid, LD2mid, rad, LD1rad, LD2rad, A0, A1, LDA1, LDA2);
 @endcode
 @see irmr()
 @endif
 */
void irmat3_mr(int m, int n, int l, rmulti **mid, int LD1mid, int LD2mid, rmulti **rad, int LD1rad, int LD2rad, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irmr(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Negation. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irneg_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] B0 Writable result storage.
 @param[out] B1 Writable result storage.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @param[in] A0 Input array indexed in the expression.
 @param[in] A1 Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irneg_r().
 @code{.c}
 irmat3_neg(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see irneg_r()
 @else
 @brief 符号反転。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irneg_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] B0 書き込み可能な結果格納先。
 @param[out] B1 書き込み可能な結果格納先。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 式中の添字で参照する入力配列。
 @param[in] A1 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irneg_r() に従う。
 @code{.c}
 irmat3_neg(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see irneg_r()
 @endif
 */
void irmat3_neg(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irneg_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `iradd_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] Z0 Writable result storage.
 @param[out] Z1 Writable result storage.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Input array indexed in the expression.
 @param[in] X1 Input array indexed in the expression.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Input array indexed in the expression.
 @param[in] Y1 Input array indexed in the expression.
 @param[in] LDY1 Physical extent used in the offset below, in elements.
 @param[in] LDY2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow iradd_rr().
 @code{.c}
 irmat3_add(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see iradd_rr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `iradd_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] Z0 書き込み可能な結果格納先。
 @param[out] Z1 書き込み可能な結果格納先。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 式中の添字で参照する入力配列。
 @param[in] X1 式中の添字で参照する入力配列。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 式中の添字で参照する入力配列。
 @param[in] Y1 式中の添字で参照する入力配列。
 @param[in] LDY1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDY2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは iradd_rr() に従う。
 @code{.c}
 irmat3_add(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see iradd_rr()
 @endif
 */
void irmat3_add(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k; 
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	iradd_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }  
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `iradd_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] Z0 Writable result storage.
 @param[out] Z1 Writable result storage.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Input array indexed in the expression.
 @param[in] X1 Input array indexed in the expression.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Shared across iterations.
 @param[in] Y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow iradd_rr().
 @code{.c}
 irmat3_add_r(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see iradd_rr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `iradd_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] Z0 書き込み可能な結果格納先。
 @param[out] Z1 書き込み可能な結果格納先。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 式中の添字で参照する入力配列。
 @param[in] X1 式中の添字で参照する入力配列。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 全反復で共通の入力。
 @param[in] Y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは iradd_rr() に従う。
 @code{.c}
 irmat3_add_r(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see iradd_rr()
 @endif
 */
void irmat3_add_r(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti *Y0, rmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	iradd_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] Z0 Writable result storage.
 @param[out] Z1 Writable result storage.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Input array indexed in the expression.
 @param[in] X1 Input array indexed in the expression.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Input array indexed in the expression.
 @param[in] Y1 Input array indexed in the expression.
 @param[in] LDY1 Physical extent used in the offset below, in elements.
 @param[in] LDY2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irsub_rr().
 @code{.c}
 irmat3_sub(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see irsub_rr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] Z0 書き込み可能な結果格納先。
 @param[out] Z1 書き込み可能な結果格納先。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 式中の添字で参照する入力配列。
 @param[in] X1 式中の添字で参照する入力配列。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 式中の添字で参照する入力配列。
 @param[in] Y1 式中の添字で参照する入力配列。
 @param[in] LDY1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDY2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irsub_rr() に従う。
 @code{.c}
 irmat3_sub(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see irsub_rr()
 @endif
 */
void irmat3_sub(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] Z0 Writable result storage.
 @param[out] Z1 Writable result storage.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Shared across iterations.
 @param[in] X1 Shared across iterations.
 @param[in] Y0 Input array indexed in the expression.
 @param[in] Y1 Input array indexed in the expression.
 @param[in] LDY1 Physical extent used in the offset below, in elements.
 @param[in] LDY2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irsub_rr().
 @code{.c}
 irmat3_sub_r1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see irsub_rr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] Z0 書き込み可能な結果格納先。
 @param[out] Z1 書き込み可能な結果格納先。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 全反復で共通の入力。
 @param[in] X1 全反復で共通の入力。
 @param[in] Y0 式中の添字で参照する入力配列。
 @param[in] Y1 式中の添字で参照する入力配列。
 @param[in] LDY1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDY2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irsub_rr() に従う。
 @code{.c}
 irmat3_sub_r1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see irsub_rr()
 @endif
 */
void irmat3_sub_r1(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti *X0, rmulti *X1, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] Z0 Writable result storage.
 @param[out] Z1 Writable result storage.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Input array indexed in the expression.
 @param[in] X1 Input array indexed in the expression.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Shared across iterations.
 @param[in] Y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irsub_rr().
 @code{.c}
 irmat3_sub_r2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see irsub_rr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] Z0 書き込み可能な結果格納先。
 @param[out] Z1 書き込み可能な結果格納先。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 式中の添字で参照する入力配列。
 @param[in] X1 式中の添字で参照する入力配列。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 全反復で共通の入力。
 @param[in] Y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irsub_rr() に従う。
 @code{.c}
 irmat3_sub_r2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see irsub_rr()
 @endif
 */
void irmat3_sub_r2(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti *Y0, rmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irsub_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irmul_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] Z0 Writable result storage.
 @param[out] Z1 Writable result storage.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Input array indexed in the expression.
 @param[in] X1 Input array indexed in the expression.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Input array indexed in the expression.
 @param[in] Y1 Input array indexed in the expression.
 @param[in] LDY1 Physical extent used in the offset below, in elements.
 @param[in] LDY2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irmul_rr().
 @code{.c}
 irmat3_mul(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see irmul_rr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irmul_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] Z0 書き込み可能な結果格納先。
 @param[out] Z1 書き込み可能な結果格納先。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 式中の添字で参照する入力配列。
 @param[in] X1 式中の添字で参照する入力配列。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 式中の添字で参照する入力配列。
 @param[in] Y1 式中の添字で参照する入力配列。
 @param[in] LDY1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDY2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irmul_rr() に従う。
 @code{.c}
 irmat3_mul(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see irmul_rr()
 @endif
 */
void irmat3_mul(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irmul_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irmul_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] Z0 Writable result storage.
 @param[out] Z1 Writable result storage.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Input array indexed in the expression.
 @param[in] X1 Input array indexed in the expression.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Shared across iterations.
 @param[in] Y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irmul_rr().
 @code{.c}
 irmat3_mul_r(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see irmul_rr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irmul_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] Z0 書き込み可能な結果格納先。
 @param[out] Z1 書き込み可能な結果格納先。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 式中の添字で参照する入力配列。
 @param[in] X1 式中の添字で参照する入力配列。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 全反復で共通の入力。
 @param[in] Y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irmul_rr() に従う。
 @code{.c}
 irmat3_mul_r(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see irmul_rr()
 @endif
 */
void irmat3_mul_r(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti *Y0, rmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irmul_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] Z0 Writable result storage.
 @param[out] Z1 Writable result storage.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Input array indexed in the expression.
 @param[in] X1 Input array indexed in the expression.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Input array indexed in the expression.
 @param[in] Y1 Input array indexed in the expression.
 @param[in] LDY1 Physical extent used in the offset below, in elements.
 @param[in] LDY2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irdiv_rr().
 @code{.c}
 irmat3_div(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see irdiv_rr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] Z0 書き込み可能な結果格納先。
 @param[out] Z1 書き込み可能な結果格納先。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 式中の添字で参照する入力配列。
 @param[in] X1 式中の添字で参照する入力配列。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 式中の添字で参照する入力配列。
 @param[in] Y1 式中の添字で参照する入力配列。
 @param[in] LDY1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDY2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irdiv_rr() に従う。
 @code{.c}
 irmat3_div(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see irdiv_rr()
 @endif
 */
void irmat3_div(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] Z0 Writable result storage.
 @param[out] Z1 Writable result storage.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Shared across iterations.
 @param[in] X1 Shared across iterations.
 @param[in] Y0 Input array indexed in the expression.
 @param[in] Y1 Input array indexed in the expression.
 @param[in] LDY1 Physical extent used in the offset below, in elements.
 @param[in] LDY2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irdiv_rr().
 @code{.c}
 irmat3_div_r1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see irdiv_rr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] Z0 書き込み可能な結果格納先。
 @param[out] Z1 書き込み可能な結果格納先。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 全反復で共通の入力。
 @param[in] X1 全反復で共通の入力。
 @param[in] Y0 式中の添字で参照する入力配列。
 @param[in] Y1 式中の添字で参照する入力配列。
 @param[in] LDY1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDY2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irdiv_rr() に従う。
 @code{.c}
 irmat3_div_r1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see irdiv_rr()
 @endif
 */
void irmat3_div_r1(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti *X0, rmulti *X1, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}


/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] Z0 Writable result storage.
 @param[out] Z1 Writable result storage.
 @param[in] LDZ1 Physical extent used in the offset below, in elements.
 @param[in] LDZ2 Physical extent used in the offset below, in elements.
 @param[in] X0 Input array indexed in the expression.
 @param[in] X1 Input array indexed in the expression.
 @param[in] LDX1 Physical extent used in the offset below, in elements.
 @param[in] LDX2 Physical extent used in the offset below, in elements.
 @param[in] Y0 Shared across iterations.
 @param[in] Y1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irdiv_rr().
 @code{.c}
 irmat3_div_r2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see irdiv_rr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] Z0 書き込み可能な結果格納先。
 @param[out] Z1 書き込み可能な結果格納先。
 @param[in] LDZ1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDZ2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] X0 式中の添字で参照する入力配列。
 @param[in] X1 式中の添字で参照する入力配列。
 @param[in] LDX1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDX2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] Y0 全反復で共通の入力。
 @param[in] Y1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irdiv_rr() に従う。
 @code{.c}
 irmat3_div_r2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see irdiv_rr()
 @endif
 */
void irmat3_div_r2(int m, int n, int l, rmulti **Z0, rmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, rmulti *Y0, rmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irdiv_rr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Absolute value. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irabs_r(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C0 Writable result storage.
 @param[out] C1 Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] A0 Input array indexed in the expression.
 @param[in] A1 Input array indexed in the expression.
 @param[in] LDA1 Physical extent used in the offset below, in elements.
 @param[in] LDA2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irabs_r().
 @code{.c}
 irmat3_abs(m, n, l, C0, C1, LDC1, LDC2, A0, A1, LDA1, LDA2);
 @endcode
 @see irabs_r()
 @else
 @brief 絶対値。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irabs_r(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C0 書き込み可能な結果格納先。
 @param[out] C1 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A0 式中の添字で参照する入力配列。
 @param[in] A1 式中の添字で参照する入力配列。
 @param[in] LDA1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDA2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irabs_r() に従う。
 @code{.c}
 irmat3_abs(m, n, l, C0, C1, LDC1, LDC2, A0, A1, LDA1, LDA2);
 @endcode
 @see irabs_r()
 @endif
 */
void irmat3_abs(int m, int n, int l, rmulti **C0, rmulti **C1, int LDC1, int LDC2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irabs_r(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Sum the entries per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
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
 irmat3_sum(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see irvec_sum_irmat()
 @else
 @brief 列ごとの要素の総和。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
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
 irmat3_sum(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see irvec_sum_irmat()
 @endif
 */
void irmat3_sum(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti**A1, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    irvec_sum_irmat(m,n,&MAT3(B0,0,0,k,LDB1,LDB2),&MAT3(B1,0,0,k,LDB1,LDB2),&MAT3(A0,0,0,k,LDA1,LDA2),&MAT3(A1,0,0,k,LDA1,LDA2),LDA1);
  }
}

/**
 @if en
 @brief Maximum entry per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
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
 irmat3_max(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see irvec_max_irmat()
 @else
 @brief 列ごとの最大要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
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
 irmat3_max(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see irvec_max_irmat()
 @endif
 */
void irmat3_max(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    irvec_max_irmat(m,n,&MAT3(B1,0,0,k,LDB1,LDB2),&MAT3(B0,0,0,k,LDB1,LDB2),&MAT3(A0,0,0,k,LDA1,LDA2),&MAT3(A1,0,0,k,LDA1,LDA2),LDA1);
  }
}

/**
 @if en
 @brief Upper maximum per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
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
 irmat3_umax(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see irvec_umax_irmat()
 @else
 @brief 列ごとの最大値の上限。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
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
 irmat3_umax(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see irvec_umax_irmat()
 @endif
 */
void irmat3_umax(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    irvec_umax_irmat(m,n,&MAT3(B1,0,0,k,LDB1,LDB2),&MAT3(B0,0,0,k,LDB1,LDB2),&MAT3(A0,0,0,k,LDA1,LDA2),&MAT3(A1,0,0,k,LDA1,LDA2),LDA1);
  }
}

/**
 @if en
 @brief Minimum entry per column.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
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
 irmat3_min(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see irvec_min_irmat()
 @else
 @brief 列ごとの最小要素。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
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
 irmat3_min(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see irvec_min_irmat()
 @endif
 */
void irmat3_min(int m, int n, int l, rmulti **B0, rmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    irvec_min_irmat(m,n,&MAT3(B1,0,0,k,LDB1,LDB2),&MAT3(B0,0,0,k,LDB1,LDB2),&MAT3(A0,0,0,k,LDA1,LDA2),&MAT3(A1,0,0,k,LDA1,LDA2),LDA1);
  }
}

/** @} */
