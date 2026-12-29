/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_dvec.h"
#include"is_dmat.h"
#include"is_dsvd.h"

// H=[ A*v-sigma*u;  A'*u-sigma*v ]
/**
 @if en
 @brief Stack A v − σ u and Aᵀ u − σ v.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] H Result storage for H.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] u Input u.
 @param[in] v Input v.
 @param[in] sigma Input sigma.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dsvd_residual(m, n, H, A, LDA, u, v, sigma);
 @endcode
 @see dvec_copy_dvec(), dvec_mul_dvec_dscalar(), dvec_add_mul_dmat_dvec(), dvec_add_mul_dmat_t_dvec()
 @else
 @brief A v − σ u と Aᵀ u − σ v を縦に連結。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] H 結果 H の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] u 入力 u。
 @param[in] v 入力 v。
 @param[in] sigma 入力 sigma。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dsvd_residual(m, n, H, A, LDA, u, v, sigma);
 @endcode
 @see dvec_copy_dvec(), dvec_mul_dvec_dscalar(), dvec_add_mul_dmat_dvec(), dvec_add_mul_dmat_t_dvec()
 @endif
 */
void dsvd_residual(int m, int n, double *H, double *A, int LDA, double *u, double *v, double sigma)
{
  dvec_copy_dvec(m,&H[0],u);                // H(1:m)=u
  dvec_copy_dvec(n,&H[m],v);                // H(m+1:m+n)=u
  dvec_mul_dvec_dscalar(m+n,H,H,(-sigma));    // H=-sigma*[u; v]
  dvec_add_mul_dmat_dvec(m,n,&H[0],A,LDA,v);     // H(1:m)=A*v-sigma*u
  dvec_add_mul_dmat_t_dvec(m,n,&H[m],A,LDA,u);   // H(m+1:m+n)=A'*u-sigma*v
}

//EOF
