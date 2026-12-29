/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_zvec.h"
#include"is_zmat.h"
#include"is_ztestmat.h"

/**
 @if en
 @brief Construct a Toeplitz matrix.
 @param[in] m Number of rows.
 @param[in] n Number of columns.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Number of diagonal values.
 @param[in] a Array of k diagonal values.
 @param[in] offset For 0 ≤ t < k, put a[t] on diagonal j−i = t−offset. Ignore diagonals outside A and leave all unspecified entries zero.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zmat_toeplitz(m, n, A, LDA, k, a, offset);
 @endcode
 @see libis_zmat_set_zeros(), libis_zmat_set_diag_d()
 @else
 @brief テプリッツ行列の生成。
 @param[in] m 行数。
 @param[in] n 列数。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 指定する対角の本数。
 @param[in] a 各対角の値を並べた長さ k の配列。
 @param[in] offset 0 ≤ t < k のとき、j−i = t−offset の対角に a[t] を入れる。行列の外の対角は無視し、指定のない要素は 0 とする。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zmat_toeplitz(m, n, A, LDA, k, a, offset);
 @endcode
 @see libis_zmat_set_zeros(), libis_zmat_set_diag_d()
 @endif
 */
void libis_zmat_toeplitz(int m, int n, dcomplex *A, int LDA, int k, double *a, int offset)
{
  int i;
  libis_zmat_set_zeros(m,n,A,LDA);
  for(i=0; i<k; i++){
    long long d=(long long)i-offset;
    if(d>-(long long)m && d<n) libis_zmat_set_diag_d(m,n,A,LDA,a[i],(int)d);
  }
}
