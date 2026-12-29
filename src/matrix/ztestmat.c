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
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @param[in] a Input a.
 @param[in] offset Input offset.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 zmat_toeplitz(m, n, A, LDA, k, a, offset);
 @endcode
 @see zmat_set_zeros(), zmat_diag_set_scalar_d()
 @else
 @brief テプリッツ行列の生成。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] a 入力 a。
 @param[in] offset 入力 offset。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 zmat_toeplitz(m, n, A, LDA, k, a, offset);
 @endcode
 @see zmat_set_zeros(), zmat_diag_set_scalar_d()
 @endif
 */
void zmat_toeplitz(int m, int n, dcomplex *A, int LDA, int k, double *a, int offset)
{
  int i;
  zmat_set_zeros(m,n,A,LDA);
  for(i=0; i<k; i++){
    zmat_diag_set_scalar_d(m,n,A,LDA,a[i],i-offset);
  }
}
