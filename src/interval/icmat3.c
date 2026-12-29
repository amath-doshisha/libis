/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_dcomplex.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_irmat3.h"
#include"is_icmat3.h"
#include"is_icmat.h"

/**
 @file  icmat3.c
 @brief 多倍長精度複素数型icmultiの行列に関する関数の定義
 @details icmulti型の関数に関する定義は @ref icmulti.c を参照のこと.
          icmulti型のベクトルの関数に関する定義は @ref icvec.c を参照のこと.
 */

/** @name icmulti型の3次元配列値の設定に関する関数 */
/** @{ */

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icset_c(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icset_c().
 @code{.c}
 icmat3_copy(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icset_c()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icset_c(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icset_c() に従う。
 @code{.c}
 icmat3_copy(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icset_c()
 @endif
 */
void icmat3_copy(int m, int n, int l, cmulti **B0, cmulti **B1, int LDB1, int LDB2, cmulti **A0, cmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icset_c(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icset_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icset_r().
 @code{.c}
 icmat3_copy_irmat3(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icset_r()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icset_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icset_r() に従う。
 @code{.c}
 icmat3_copy_irmat3(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icset_r()
 @endif
 */
void icmat3_copy_irmat3(int m, int n, int l, cmulti **B0, cmulti **B1, int LDB1, int LDB2, rmulti **A0, rmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icset_r(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icset_rrrr(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(B0,i,j,k,LDB1,LDB2),MAT3(A1,i,j,k,LDA1,LDA2),MAT3(B1,i,j,k,LDB1,LDB2))`.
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
 @param[in] B0 Input array indexed in the expression.
 @param[in] B1 Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icset_rrrr().
 @code{.c}
 icmat3_copy_irmat3_irmat3(m, n, l, C0, C1, LDC1, LDC2, A0, A1, LDA1, LDA2, B0, B1, LDB1, LDB2);
 @endcode
 @see icset_rrrr()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icset_rrrr(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(B0,i,j,k,LDB1,LDB2),MAT3(A1,i,j,k,LDA1,LDA2),MAT3(B1,i,j,k,LDB1,LDB2))` を実行する。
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
 @param[in] B0 式中の添字で参照する入力配列。
 @param[in] B1 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icset_rrrr() に従う。
 @code{.c}
 icmat3_copy_irmat3_irmat3(m, n, l, C0, C1, LDC1, LDC2, A0, A1, LDA1, LDA2, B0, B1, LDB1, LDB2);
 @endcode
 @see icset_rrrr()
 @endif
 */
void icmat3_copy_irmat3_irmat3(int m, int n, int l, cmulti **C0, cmulti **C1, int LDC1, int LDC2, rmulti **A0, rmulti **A1, int LDA1, int LDA2, rmulti **B0, rmulti **B1, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icset_rrrr(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(B0,i,j,k,LDB1,LDB2),MAT3(A1,i,j,k,LDA1,LDA2),MAT3(B1,i,j,k,LDB1,LDB2));
      }
    }
  }
}


/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icset_rrrr(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),a0,MAT3(B0,i,j,k,LDB1,LDB2),a1,MAT3(B1,i,j,k,LDB1,LDB2))`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in] l Iteration count for k (nonnegative).
 @param[out] C0 Writable result storage.
 @param[out] C1 Writable result storage.
 @param[in] LDC1 Physical extent used in the offset below, in elements.
 @param[in] LDC2 Physical extent used in the offset below, in elements.
 @param[in] a0 Shared across iterations.
 @param[in] a1 Shared across iterations.
 @param[in] B0 Input array indexed in the expression.
 @param[in] B1 Input array indexed in the expression.
 @param[in] LDB1 Physical extent used in the offset below, in elements.
 @param[in] LDB2 Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icset_rrrr().
 @code{.c}
 icmat3_copy_ir_irmat3(m, n, l, C0, C1, LDC1, LDC2, a0, a1, B0, B1, LDB1, LDB2);
 @endcode
 @see icset_rrrr()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icset_rrrr(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),a0,MAT3(B0,i,j,k,LDB1,LDB2),a1,MAT3(B1,i,j,k,LDB1,LDB2))` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in] l k の反復数（非負）。
 @param[out] C0 書き込み可能な結果格納先。
 @param[out] C1 書き込み可能な結果格納先。
 @param[in] LDC1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDC2 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a0 全反復で共通の入力。
 @param[in] a1 全反復で共通の入力。
 @param[in] B0 式中の添字で参照する入力配列。
 @param[in] B1 式中の添字で参照する入力配列。
 @param[in] LDB1 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] LDB2 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icset_rrrr() に従う。
 @code{.c}
 icmat3_copy_ir_irmat3(m, n, l, C0, C1, LDC1, LDC2, a0, a1, B0, B1, LDB1, LDB2);
 @endcode
 @see icset_rrrr()
 @endif
 */
void icmat3_copy_ir_irmat3(int m, int n, int l, cmulti **C0, cmulti **C1, int LDC1, int LDC2, rmulti *a0, rmulti *a1, rmulti **B0, rmulti **B1, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icset_rrrr(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),a0,MAT3(B0,i,j,k,LDB1,LDB2),a1,MAT3(B1,i,j,k,LDB1,LDB2));
      }
    }
  }
}


/**
 @if en
 @brief Copy. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icset_rrrr(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),b0,MAT3(A1,i,j,k,LDA1,LDA2),b1)`.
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
 @param[in] b0 Shared across iterations.
 @param[in] b1 Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icset_rrrr().
 @code{.c}
 icmat3_copy_irmat3_ir(m, n, l, C0, C1, LDC1, LDC2, A0, A1, LDA1, LDA2, b0, b1);
 @endcode
 @see icset_rrrr()
 @else
 @brief コピー。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icset_rrrr(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),b0,MAT3(A1,i,j,k,LDA1,LDA2),b1)` を実行する。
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
 @param[in] b0 全反復で共通の入力。
 @param[in] b1 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icset_rrrr() に従う。
 @code{.c}
 icmat3_copy_irmat3_ir(m, n, l, C0, C1, LDC1, LDC2, A0, A1, LDA1, LDA2, b0, b1);
 @endcode
 @see icset_rrrr()
 @endif
 */
void icmat3_copy_irmat3_ir(int m, int n, int l, cmulti **C0, cmulti **C1, int LDC1, int LDC2, rmulti **A0, rmulti **A1, int LDA1, int LDA2, rmulti *b0, rmulti *b1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icset_rrrr(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),b0,MAT3(A1,i,j,k,LDA1,LDA2),b1);
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icset_z(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icset_z().
 @code{.c}
 icmat3_set_z(m, n, l, B0, B1, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see icset_z()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icset_z(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icset_z() に従う。
 @code{.c}
 icmat3_set_z(m, n, l, B0, B1, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see icset_z()
 @endif
 */
void icmat3_set_z(int m, int n, int l, cmulti **B0, cmulti **B1, int LDB1, int LDB2, dcomplex *A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icset_z(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icset_z(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icset_z().
 @code{.c}
 icmat3_set_zz(m, n, l, C0, C1, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see icset_z()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icset_z(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icset_z() に従う。
 @code{.c}
 icmat3_set_zz(m, n, l, C0, C1, LDC1, LDC2, A, LDA1, LDA2, B, LDB1, LDB2);
 @endcode
 @see icset_z()
 @endif
 */
void icmat3_set_zz(int m, int n, int l, cmulti **C0, cmulti **C1, int LDC1, int LDC2, dcomplex *A, int LDA1, int LDA2, dcomplex *B, int LDB1, int LDB2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icset_z(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(B,i,j,k,LDB1,LDB2));
      }
    }
  }
}

/**
 @if en
 @brief For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icset_d(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icset_d().
 @code{.c}
 icmat3_set_d(m, n, l, B0, B1, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see icset_d()
 @else
 @brief `0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icset_d(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icset_d() に従う。
 @code{.c}
 icmat3_set_d(m, n, l, B0, B1, LDB1, LDB2, A, LDA1, LDA2);
 @endcode
 @see icset_d()
 @endif
 */
void icmat3_set_d(int m, int n, int l, cmulti **B0, cmulti **B1, int LDB1, int LDB2, double *A, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icset_d(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A,i,j,k,LDA1,LDA2),MAT3(A,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/** @} */
/** @name icmulti型の3次元配列に関する関数 */
/** @{ */

/**
 @if en
 @brief Midpoint. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icmid_c(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icmid_c().
 @code{.c}
 icmat3_mid(m, n, l, mid, LD1mid, LD2mid, A0, A1, LDA1, LDA2);
 @endcode
 @see icmid_c()
 @else
 @brief 中点。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icmid_c(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icmid_c() に従う。
 @code{.c}
 icmat3_mid(m, n, l, mid, LD1mid, LD2mid, A0, A1, LDA1, LDA2);
 @endcode
 @see icmid_c()
 @endif
 */
void icmat3_mid(int m, int n, int l, cmulti **mid, int LD1mid, int LD2mid, cmulti **A0, cmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icmid_c(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Radius. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icrad_c(MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icrad_c().
 @code{.c}
 icmat3_rad(m, n, l, rad, LD1rad, LD2rad, A0, A1, LDA1, LDA2);
 @endcode
 @see icrad_c()
 @else
 @brief 半径。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icrad_c(MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icrad_c() に従う。
 @code{.c}
 icmat3_rad(m, n, l, rad, LD1rad, LD2rad, A0, A1, LDA1, LDA2);
 @endcode
 @see icrad_c()
 @endif
 */
void icmat3_rad(int m, int n, int l, cmulti **rad, int LD1rad, int LD2rad, cmulti **A0, cmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icrad_c(MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Midpoint and radius. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icmr(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icmr().
 @code{.c}
 icmat3_mr(m, n, l, mid, LD1mid, LD2mid, rad, LD1rad, LD2rad, A0, A1, LDA1, LDA2);
 @endcode
 @see icmr()
 @else
 @brief 中点と半径。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icmr(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icmr() に従う。
 @code{.c}
 icmat3_mr(m, n, l, mid, LD1mid, LD2mid, rad, LD1rad, LD2rad, A0, A1, LDA1, LDA2);
 @endcode
 @see icmr()
 @endif
 */
void icmat3_mr(int m, int n, int l, cmulti **mid, int LD1mid, int LD2mid, cmulti **rad, int LD1rad, int LD2rad, cmulti **A0, cmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icmr(MAT3(mid,i,j,k,LD1mid,LD2mid),MAT3(rad,i,j,k,LD1rad,LD2rad),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Complex conjugation. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icconj_c(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icconj_c().
 @code{.c}
 icmat3_conj(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icconj_c()
 @else
 @brief 複素共役。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icconj_c(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icconj_c() に従う。
 @code{.c}
 icmat3_conj(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icconj_c()
 @endif
 */
void icmat3_conj(int m, int n, int l, cmulti **B0, cmulti **B1, int LDB1, int LDB2, cmulti **A0, cmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icconj_c(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Negation. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icneg_c(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icneg_c().
 @code{.c}
 icmat3_neg(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icneg_c()
 @else
 @brief 符号反転。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icneg_c(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icneg_c() に従う。
 @code{.c}
 icmat3_neg(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icneg_c()
 @endif
 */
void icmat3_neg(int m, int n, int l, cmulti **B0, cmulti **B1, int LDB1, int LDB2, cmulti **A0, cmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icneg_c(MAT3(B0,i,j,k,LDB1,LDB2),MAT3(B1,i,j,k,LDB1,LDB2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icadd_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icadd_cc().
 @code{.c}
 icmat3_add(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icadd_cc()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icadd_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icadd_cc() に従う。
 @code{.c}
 icmat3_add(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icadd_cc()
 @endif
 */
void icmat3_add(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, cmulti **Y0, cmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icadd_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icadd_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icadd_cr().
 @code{.c}
 icmat3_add_rmat3(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icadd_cr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icadd_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icadd_cr() に従う。
 @code{.c}
 icmat3_add_rmat3(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icadd_cr()
 @endif
 */
void icmat3_add_rmat3(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icadd_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icadd_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icadd_cr().
 @code{.c}
 icmat3_add_r(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icadd_cr()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icadd_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icadd_cr() に従う。
 @code{.c}
 icmat3_add_r(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icadd_cr()
 @endif
 */
void icmat3_add_r(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, rmulti *Y0, rmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icadd_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icadd_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icadd_cc().
 @code{.c}
 icmat3_add_c(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icadd_cc()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icadd_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icadd_cc() に従う。
 @code{.c}
 icmat3_add_c(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icadd_cc()
 @endif
 */
void icmat3_add_c(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, cmulti *Y0, cmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icadd_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Addition. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icadd_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icadd_rc().
 @code{.c}
 irmat3_add_c(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icadd_rc()
 @else
 @brief 加算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icadd_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icadd_rc() に従う。
 @code{.c}
 irmat3_add_c(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icadd_rc()
 @endif
 */
void irmat3_add_c(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, cmulti *Y0, cmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icadd_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icsub_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icsub_cc().
 @code{.c}
 icmat3_sub(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icsub_cc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icsub_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icsub_cc() に従う。
 @code{.c}
 icmat3_sub(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icsub_cc()
 @endif
 */
void icmat3_sub(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, cmulti **Y0, cmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
        icsub_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icsub_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icsub_cc().
 @code{.c}
 icmat3_sub_c1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icsub_cc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icsub_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icsub_cc() に従う。
 @code{.c}
 icmat3_sub_c1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icsub_cc()
 @endif
 */
void icmat3_sub_c1(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti *X0, cmulti *X1, cmulti **Y0, cmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icsub_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icsub_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icsub_cc().
 @code{.c}
 icmat3_sub_c2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icsub_cc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icsub_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icsub_cc() に従う。
 @code{.c}
 icmat3_sub_c2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icsub_cc()
 @endif
 */
void icmat3_sub_c2(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, cmulti *Y0, cmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icsub_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icsub_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icsub_rc().
 @code{.c}
 icmat3_sub_r1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icsub_rc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icsub_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icsub_rc() に従う。
 @code{.c}
 icmat3_sub_r1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icsub_rc()
 @endif
 */
void icmat3_sub_r1(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, rmulti *X0, rmulti *X1, cmulti **Y0, cmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icsub_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icsub_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icsub_cr().
 @code{.c}
 icmat3_sub_r2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icsub_cr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icsub_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icsub_cr() に従う。
 @code{.c}
 icmat3_sub_r2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icsub_cr()
 @endif
 */
void icmat3_sub_r2(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, rmulti *Y0, rmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icsub_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icsub_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icsub_cr().
 @code{.c}
 irmat3_sub_c1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icsub_cr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icsub_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icsub_cr() に従う。
 @code{.c}
 irmat3_sub_c1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icsub_cr()
 @endif
 */
void irmat3_sub_c1(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti *X0, cmulti *X1, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icsub_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icsub_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icsub_rc().
 @code{.c}
 irmat3_sub_c2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icsub_rc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icsub_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icsub_rc() に従う。
 @code{.c}
 irmat3_sub_c2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icsub_rc()
 @endif
 */
void irmat3_sub_c2(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, cmulti *Y0, cmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icsub_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icsub_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icsub_cr().
 @code{.c}
 icmat3_sub_rmat3(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icsub_cr()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icsub_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icsub_cr() に従う。
 @code{.c}
 icmat3_sub_rmat3(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icsub_cr()
 @endif
 */
void icmat3_sub_rmat3(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icsub_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Subtraction. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icsub_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icsub_rc().
 @code{.c}
 irmat3_sub_cmat3(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icsub_rc()
 @else
 @brief 減算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icsub_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icsub_rc() に従う。
 @code{.c}
 irmat3_sub_cmat3(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icsub_rc()
 @endif
 */
void irmat3_sub_cmat3(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, cmulti **Y0, cmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icsub_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icmul_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icmul_cc().
 @code{.c}
 icmat3_mul(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icmul_cc()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icmul_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icmul_cc() に従う。
 @code{.c}
 icmat3_mul(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icmul_cc()
 @endif
 */
void icmat3_mul(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, cmulti **Y0, cmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icmul_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icmul_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icmul_cr().
 @code{.c}
 icmat3_mul_rmat3(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icmul_cr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icmul_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icmul_cr() に従う。
 @code{.c}
 icmat3_mul_rmat3(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icmul_cr()
 @endif
 */
void icmat3_mul_rmat3(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icmul_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icmul_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icmul_cc().
 @code{.c}
 icmat3_mul_c(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icmul_cc()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icmul_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icmul_cc() に従う。
 @code{.c}
 icmat3_mul_c(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icmul_cc()
 @endif
 */
void icmat3_mul_c(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, cmulti *Y0, cmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icmul_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icmul_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icmul_cr().
 @code{.c}
 icmat3_mul_r(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icmul_cr()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icmul_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icmul_cr() に従う。
 @code{.c}
 icmat3_mul_r(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icmul_cr()
 @endif
 */
void icmat3_mul_r(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, rmulti *Y0, rmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icmul_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Multiplication. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icmul_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icmul_rc().
 @code{.c}
 irmat3_mul_c(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icmul_rc()
 @else
 @brief 乗算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icmul_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icmul_rc() に従う。
 @code{.c}
 irmat3_mul_c(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icmul_rc()
 @endif
 */
void irmat3_mul_c(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, cmulti *Y0, cmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icmul_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}


/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icdiv_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icdiv_cc().
 @code{.c}
 icmat3_div(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icdiv_cc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icdiv_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icdiv_cc() に従う。
 @code{.c}
 icmat3_div(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icdiv_cc()
 @endif
 */
void icmat3_div(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, cmulti **Y0, cmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icdiv_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icdiv_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icdiv_cr().
 @code{.c}
 icmat3_div_rmat3(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icdiv_cr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icdiv_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icdiv_cr() に従う。
 @code{.c}
 icmat3_div_rmat3(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icdiv_cr()
 @endif
 */
void icmat3_div_rmat3(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icdiv_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icdiv_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icdiv_rc().
 @code{.c}
 irmat3_div_cmat3(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icdiv_rc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icdiv_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icdiv_rc() に従う。
 @code{.c}
 irmat3_div_cmat3(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icdiv_rc()
 @endif
 */
void irmat3_div_cmat3(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, cmulti **Y0, cmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icdiv_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icdiv_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icdiv_cc().
 @code{.c}
 icmat3_div_c1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icdiv_cc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icdiv_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icdiv_cc() に従う。
 @code{.c}
 icmat3_div_c1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icdiv_cc()
 @endif
 */
void icmat3_div_c1(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti *X0, cmulti *X1, cmulti **Y0, cmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icdiv_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icdiv_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icdiv_cc().
 @code{.c}
 icmat3_div_c2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icdiv_cc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icdiv_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icdiv_cc() に従う。
 @code{.c}
 icmat3_div_c2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icdiv_cc()
 @endif
 */
void icmat3_div_c2(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, cmulti *Y0, cmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icdiv_cc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icdiv_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icdiv_rc().
 @code{.c}
 icmat3_div_r1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icdiv_rc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icdiv_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icdiv_rc() に従う。
 @code{.c}
 icmat3_div_r1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icdiv_rc()
 @endif
 */
void icmat3_div_r1(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, rmulti *X0, rmulti *X1, cmulti **Y0, cmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icdiv_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}


/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icdiv_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icdiv_cr().
 @code{.c}
 icmat3_div_r2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icdiv_cr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icdiv_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icdiv_cr() に従う。
 @code{.c}
 icmat3_div_r2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icdiv_cr()
 @endif
 */
void icmat3_div_r2(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti **X0, cmulti **X1, int LDX1, int LDX2, rmulti *Y0, rmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icdiv_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icdiv_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icdiv_cr().
 @code{.c}
 irmat3_div_c1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icdiv_cr()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icdiv_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icdiv_cr() に従う。
 @code{.c}
 irmat3_div_c1(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, Y0, Y1, LDY1, LDY2);
 @endcode
 @see icdiv_cr()
 @endif
 */
void irmat3_div_c1(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, cmulti *X0, cmulti *X1, rmulti **Y0, rmulti **Y1, int LDY1, int LDY2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icdiv_cr(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),X0,X1,MAT3(Y0,i,j,k,LDY1,LDY2),MAT3(Y1,i,j,k,LDY1,LDY2));
      }
    }
  }
}

/**
 @if en
 @brief Division. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `icdiv_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow icdiv_rc().
 @code{.c}
 irmat3_div_c2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icdiv_rc()
 @else
 @brief 除算。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `icdiv_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1)` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは icdiv_rc() に従う。
 @code{.c}
 irmat3_div_c2(m, n, l, Z0, Z1, LDZ1, LDZ2, X0, X1, LDX1, LDX2, Y0, Y1);
 @endcode
 @see icdiv_rc()
 @endif
 */
void irmat3_div_c2(int m, int n, int l, cmulti **Z0, cmulti **Z1, int LDZ1, int LDZ2, rmulti **X0, rmulti **X1, int LDX1, int LDX2, cmulti *Y0, cmulti *Y1)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	icdiv_rc(MAT3(Z0,i,j,k,LDZ1,LDZ2),MAT3(Z1,i,j,k,LDZ1,LDZ2),MAT3(X0,i,j,k,LDX1,LDX2),MAT3(X1,i,j,k,LDX1,LDX2),Y0,Y1);
      }
    }
  }
}

/**
 @if en
 @brief Absolute value. For `0 <= k < l, 0 <= j < n, 0 <= i < m`, evaluate `irabs_c(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))`.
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
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT3 offset: i + L1*(j + L2*k). Precision, rounding and exceptional values follow irabs_c().
 @code{.c}
 icmat3_abs(m, n, l, C0, C1, LDC1, LDC2, A0, A1, LDA1, LDA2);
 @endcode
 @see irabs_c()
 @else
 @brief 絶対値。`0 <= k < l, 0 <= j < n, 0 <= i < m` の各添字で `irabs_c(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2))` を実行する。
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
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT3 の位置は i + L1*(j + L2*k)。 精度・丸め・特殊値の扱いは irabs_c() に従う。
 @code{.c}
 icmat3_abs(m, n, l, C0, C1, LDC1, LDC2, A0, A1, LDA1, LDA2);
 @endcode
 @see irabs_c()
 @endif
 */
void icmat3_abs(int m, int n, int l, rmulti **C0, rmulti **C1, int LDC1, int LDC2, cmulti **A0, cmulti **A1, int LDA1, int LDA2)
{
  int i,j,k;
  for(k=0; k<l; k++){
    for(j=0; j<n; j++){
      for(i=0; i<m; i++){
	irabs_c(MAT3(C0,i,j,k,LDC1,LDC2),MAT3(C1,i,j,k,LDC1,LDC2),MAT3(A0,i,j,k,LDA1,LDA2),MAT3(A1,i,j,k,LDA1,LDA2));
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
 icmat3_sum(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icvec_sum_icmat()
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
 icmat3_sum(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icvec_sum_icmat()
 @endif
 */
void icmat3_sum(int m, int n, int l, cmulti **B0, cmulti **B1, int LDB1, int LDB2, cmulti **A0, cmulti**A1, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    icvec_sum_icmat(m,n,&MAT3(B0,0,0,k,LDB1,LDB2),&MAT3(B1,0,0,k,LDB1,LDB2),&MAT3(A0,0,0,k,LDA1,LDA2),&MAT3(A1,0,0,k,LDA1,LDA2),LDA1);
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
 icmat3_max(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icvec_max_icmat()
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
 icmat3_max(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icvec_max_icmat()
 @endif
 */
void icmat3_max(int m, int n, int l, cmulti **B0, cmulti **B1, int LDB1, int LDB2, cmulti **A0, cmulti **A1, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    icvec_max_icmat(m,n,&MAT3(B1,0,0,k,LDB1,LDB2),&MAT3(B0,0,0,k,LDB1,LDB2),&MAT3(A0,0,0,k,LDA1,LDA2),&MAT3(A1,0,0,k,LDA1,LDA2),LDA1);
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
 icmat3_umax(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icvec_umax_icmat()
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
 icmat3_umax(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icvec_umax_icmat()
 @endif
 */
void icmat3_umax(int m, int n, int l, cmulti **B0, cmulti **B1, int LDB1, int LDB2, cmulti **A0, cmulti **A1, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    icvec_umax_icmat(m,n,&MAT3(B1,0,0,k,LDB1,LDB2),&MAT3(B0,0,0,k,LDB1,LDB2),&MAT3(A0,0,0,k,LDA1,LDA2),&MAT3(A1,0,0,k,LDA1,LDA2),LDA1);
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
 icmat3_min(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icvec_min_icmat()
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
 icmat3_min(m, n, l, B0, B1, LDB1, LDB2, A0, A1, LDA1, LDA2);
 @endcode
 @see icvec_min_icmat()
 @endif
 */
void icmat3_min(int m, int n, int l, cmulti **B0, cmulti **B1, int LDB1, int LDB2, cmulti **A0, cmulti **A1, int LDA1, int LDA2)
{
  int k;
  for(k=0; k<l; k++){
    icvec_min_icmat(m,n,&MAT3(B1,0,0,k,LDB1,LDB2),&MAT3(B0,0,0,k,LDB1,LDB2),&MAT3(A0,0,0,k,LDA1,LDA2),&MAT3(A1,0,0,k,LDA1,LDA2),LDA1);
  }
}

//EOF

/** @} */
