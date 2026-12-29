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
 @file dtestmat.c
 @if en
 @brief Double-precision real test matrices and factorials.
 @else
 @brief 倍精度実数の試験行列と階乗。
 @endif
 */

/** @name 倍精度の行列のテスト行列に関する関数 */
/** @{ */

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
 libis_dmat_toeplitz(m, n, A, LDA, k, a, offset);
 @endcode
 @see libis_dmat_set_zeros(), libis_dmat_set_diag_d()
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
 libis_dmat_toeplitz(m, n, A, LDA, k, a, offset);
 @endcode
 @see libis_dmat_set_zeros(), libis_dmat_set_diag_d()
 @endif
 */
void libis_dmat_toeplitz(int m, int n, double *A, int LDA, int k, double *a, int offset)
{
  int i;
  libis_dmat_set_zeros(m,n,A,LDA);
  for(i=0; i<k; i++){
    long long d=(long long)i-offset;
    if(d>-(long long)m && d<n) libis_dmat_set_diag_d(m,n,A,LDA,a[i],(int)d);
  }
}


/**
 @if en
 @brief Construct a Frank test matrix.
 @param[in] m Number of rows.
 @param[in] n Number of columns.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] param For zero-based i ≤ j use m−j if param is zero, otherwise i+1. On the first subdiagonal use m−j−1 or i respectively. Entries below it are zero.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dmat_frank(m, n, A, LDA, param);
 @endcode
 @see dtestmat.c
 @else
 @brief フランク試験行列の生成。
 @param[in] m 行数。
 @param[in] n 列数。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] param 添字を 0 から数える。i ≤ j の要素は param が 0 なら m−j、それ以外なら i+1。第 1 副対角の要素はそれぞれ m−j−1、i とし、その下は 0 とする。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dmat_frank(m, n, A, LDA, param);
 @endcode
 @see dtestmat.c
 @endif
 */
void libis_dmat_frank(int m, int n, double *A, int LDA, int param)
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
 @brief Factorial of a nonnegative integer.
 @param[in] x Input x.
 @return NaN for negative, fractional or NaN input. Otherwise return positive infinity for x > 170 and x! for x ≤ 170.
 @details The product starts at 1 and uses double multiplication in increasing order.
 @code{.c}
 double result = libis_dfact(x);
 @endcode
 @see dtestmat.c
 @else
 @brief 非負整数の階乗。
 @param[in] x 入力 x。
 @return 負数、整数でない有限値、NaN には NaN を返す。それ以外では x が 170 を超えると正の無限大、170 以下なら x の階乗を返す。
 @details 1 から始めて小さい整数から順に double 精度で掛ける。
 @code{.c}
 double result = libis_dfact(x);
 @endcode
 @see dtestmat.c
 @endif
 */
double libis_dfact(double x)
{
  double y=1;
  if(isnan(x) || x<0 || x!=floor(x)) return NAN;
  if(x>170) return INFINITY;
  for(int i=2;i<=(int)x;i++) y*=i;
  return y;
}

/**
 @if en
 @brief Construct a factorial test matrix. When i+j+2 exceeds 170, the factorial is positive infinity and its reciprocal is zero.
 @param[in] m Number of rows.
 @param[in] n Number of columns.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] param With zero-based indices, use (i+j+2)! if zero and its reciprocal otherwise.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dmat_ipjfact(m, n, A, LDA, param);
 @endcode
 @see libis_dfact()
 @else
 @brief 階乗の試験行列を生成する。i+j+2 が 170 を超えると、階乗は正の無限大、その逆数は 0 となる。
 @param[in] m 行数。
 @param[in] n 列数。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] param 添字を 0 から数え、param が 0 なら (i+j+2)!、それ以外ならその逆数を格納する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dmat_ipjfact(m, n, A, LDA, param);
 @endcode
 @see libis_dfact()
 @endif
 */
void libis_dmat_ipjfact(int m, int n, double *A, int LDA, int param)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)=libis_dfact((i+1)+(j+1));
      if(param){ MAT(A,i,j,LDA)=1.0/MAT(A,i,j,LDA); }
    }
  }
}


/** @} */

//EOF
