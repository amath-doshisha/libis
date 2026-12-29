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
 @brief Stack A v − σ u above Aᵀ u − σ v.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] H Residual vector of length m+n.
 @param[in] A Matrix with m rows and n columns.
 @param[in] LDA Leading dimension in elements.
 @param[in] u Left singular vector of length m.
 @param[in] v Right singular vector of length n.
 @param[in] sigma Singular value.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dsvd_residual(m, n, H, A, LDA, u, v, sigma);
 @endcode
 @see libis_dvec_copy_dvec(), libis_dvec_mul_dvec_dscalar(), libis_dvec_add_mul_dmat_dvec(), libis_dvec_add_mul_dmat_t_dvec()
 @else
 @brief A v − σ u と Aᵀ u − σ v をこの順に縦に連結する。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] H 長さ m+n の残差ベクトルの格納先。
 @param[in] A m 行 n 列の行列。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] u 長さ m の左特異ベクトル。
 @param[in] v 長さ n の右特異ベクトル。
 @param[in] sigma 特異値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dsvd_residual(m, n, H, A, LDA, u, v, sigma);
 @endcode
 @see libis_dvec_copy_dvec(), libis_dvec_mul_dvec_dscalar(), libis_dvec_add_mul_dmat_dvec(), libis_dvec_add_mul_dmat_t_dvec()
 @endif
 */
void libis_dsvd_residual(int m, int n, double *H, double *A, int LDA, double *u, double *v, double sigma)
{
  libis_dvec_copy_dvec(m,&H[0],u);                // H(1:m)=u
  libis_dvec_copy_dvec(n,&H[m],v);                // H(m+1:m+n)=v
  libis_dvec_mul_dvec_dscalar(m+n,H,H,(-sigma));    // H=-sigma*[u; v]
  libis_dvec_add_mul_dmat_dvec(m,n,&H[0],A,LDA,v);     // H(1:m)=A*v-sigma*u
  libis_dvec_add_mul_dmat_t_dvec(m,n,&H[m],A,LDA,u);   // H(m+1:m+n)=A'*u-sigma*v
}

//EOF
