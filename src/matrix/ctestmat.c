/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_cmulti.h"
#include"is_cvec.h"
#include"is_cmat.h"
#include"is_ctestmat.h"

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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_toeplitz(m, n, A, LDA, k, a, offset);
 @endcode
 @see libis_cmat_set_zeros(), libis_cmat_set_diag_d()
 @else
 @brief テプリッツ行列の生成。
 @param[in] m 行数。
 @param[in] n 列数。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 指定する対角の本数。
 @param[in] a 各対角の値を並べた長さ k の配列。
 @param[in] offset 0 ≤ t < k のとき、j−i = t−offset の対角に a[t] を入れる。行列の外の対角は無視し、指定のない要素は 0 とする。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_toeplitz(m, n, A, LDA, k, a, offset);
 @endcode
 @see libis_cmat_set_zeros(), libis_cmat_set_diag_d()
 @endif
 */
void libis_cmat_toeplitz(int m, int n, cmulti **A, int LDA, int k, double *a, int offset)
{
  int i;
  libis_cmat_set_zeros(m,n,A,LDA);
  for(i=0; i<k; i++){
    long long d=(long long)i-offset;
    if(d>-(long long)m && d<n) libis_cmat_set_diag_d(m,n,A,LDA,a[i],(int)d);
  }
}

/**
 @if en
 @brief Construct the Hilbert matrix with entries 1/(i+j+1) for zero-based indices.
 @param[in] m Number of rows.
 @param[in] n Number of columns.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_cmat_hilbert(m, n, A, LDA);
 @endcode
 @see libis_cset_i(), libis_cinv_c()
 @else
 @brief 添字 i、j を 0 から数え、第 (i,j) 要素を 1/(i+j+1) とするヒルベルト行列を生成する。
 @param[in] m 行数。
 @param[in] n 列数。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_cmat_hilbert(m, n, A, LDA);
 @endcode
 @see libis_cset_i(), libis_cinv_c()
 @endif
 */
void libis_cmat_hilbert(int m, int n, cmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      libis_cset_i(MAT(A,i,j,LDA),i+j+1);
      libis_cinv_c(MAT(A,i,j,LDA),MAT(A,i,j,LDA));
    }
  }
}

//EOF
