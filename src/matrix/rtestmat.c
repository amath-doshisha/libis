/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_rmulti.h"
#include"is_rvec.h"
#include"is_rmat.h"
#include"is_rtestmat.h"

/**
 @if en
 @brief Construct a Toeplitz matrix.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @param[in] a Input a.
 @param[in] offset Input offset.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmat_toeplitz(m, n, A, LDA, k, a, offset);
 @endcode
 @see rmat_set_zeros(), rmat_set_diag_d()
 @else
 @brief テプリッツ行列の生成。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] a 入力 a。
 @param[in] offset 入力 offset。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmat_toeplitz(m, n, A, LDA, k, a, offset);
 @endcode
 @see rmat_set_zeros(), rmat_set_diag_d()
 @endif
 */
void rmat_toeplitz(int m, int n, rmulti **A, int LDA, int k, double *a, int offset)
{
  int i;
  rmat_set_zeros(m,n,A,LDA);
  for(i=0; i<k; i++){
    rmat_set_diag_d(m,n,A,LDA,a[i],i-offset);
  }
}

/**
 @if en
 @brief Construct a Cauchy matrix.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 rmat_cauchy(m, n, A, LDA);
 @endcode
 @see rset_i(), rinv_r()
 @else
 @brief コーシー行列の生成。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rmat_cauchy(m, n, A, LDA);
 @endcode
 @see rset_i(), rinv_r()
 @endif
 */
void rmat_cauchy(int m, int n, rmulti **A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      rset_i(MAT(A,i,j,LDA),i+j+1);
      rinv_r(MAT(A,i,j,LDA),MAT(A,i,j,LDA));
    }
  }
}

//EOF
