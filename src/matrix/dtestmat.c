/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_dvec.h"
#include"is_dmat.h"
#include"is_dtestmat.h"

/**
 @file  dmat.c
 @brief 倍精度の行列のテスト行列に関する関数の定義
 */

/** @name 倍精度の行列のテスト行列に関する関数 */
/** @{ */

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
 dmat_toeplitz(m, n, A, LDA, k, a, offset);
 @endcode
 @see dmat_set_zeros(), dmat_diag_set_scalar()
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
 dmat_toeplitz(m, n, A, LDA, k, a, offset);
 @endcode
 @see dmat_set_zeros(), dmat_diag_set_scalar()
 @endif
 */
void dmat_toeplitz(int m, int n, double *A, int LDA, int k, double *a, int offset)
{
  int i;
  dmat_set_zeros(m,n,A,LDA);
  for(i=0; i<k; i++){
    dmat_diag_set_scalar(m,n,A,LDA,a[i],i-offset);
  }
}


/**
 @if en
 @brief Construct a Frank test matrix.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] param Input param.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_frank(m, n, A, LDA, param);
 @endcode
 @see dtestmat.c
 @else
 @brief フランク試験行列の生成。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] param 入力 param。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_frank(m, n, A, LDA, param);
 @endcode
 @see dtestmat.c
 @endif
 */
void dmat_frank(int m, int n, double *A, int LDA, int param)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(param){
	if(i==j+1)    { MAT(A,i,j,LDA)=i; }
	else if(i<j+1){ MAT(A,i,j,LDA)=i+1; }
	else          { MAT(A,i,j,LDA)=0; }
      }else{
	if(i==j+1)    { MAT(A,i,j,LDA)=m-j-1; }
	else if(i<j+1){ MAT(A,i,j,LDA)=m-j; }
	else          { MAT(A,i,j,LDA)=0; }
      }
    }
  }
}

/**
 @if en
 @brief Recursive factorial.
 @param[in] x Input x.
 @return Recursive factorial (double).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Return expressions include `1.0`, `x*dfact(x-1)`.
 @code{.c}
 double result = dfact(x);
 @endcode
 @see dtestmat.c
 @else
 @brief 再帰による階乗の計算。
 @param[in] x 入力 x。
 @return 再帰による階乗の計算（double）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り式の例は `1.0`, `x*dfact(x-1)`。
 @code{.c}
 double result = dfact(x);
 @endcode
 @see dtestmat.c
 @endif
 */
double dfact(double x)
{
  if(x<=1){ return 1.0; }
  else { return x*dfact(x-1); }
}

/**
 @if en
 @brief Construct a factorial test matrix.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] param Input param.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_ipjfact(m, n, A, LDA, param);
 @endcode
 @see dfact()
 @else
 @brief 階乗を使う試験行列の生成。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] param 入力 param。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_ipjfact(m, n, A, LDA, param);
 @endcode
 @see dfact()
 @endif
 */
void dmat_ipjfact(int m, int n, double *A, int LDA, int param)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)=dfact((i+1)+(j+1));
      if(param){ MAT(A,i,j,LDA)=1.0/MAT(A,i,j,LDA); }
    }
  }
}


/** @} */

//EOF
