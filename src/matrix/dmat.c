/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_dvec.h"
#include"is_dmat.h"
#include"is_strings.h"
#include"is_svec.h"
#include"mt19937ar.h"

/////////////////////////////////////////

#define FILE_NAME_LENGTH_MAX 100000

/////////////////////////////////////////

/** @name z=f(x,y) */
/** @{ */

// y=A*x
/**
 @if en
 @brief Matrix-vector operation `y = A x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dvec_mul_dmat_dvec(m, n, y, A, LDA, x);
 @endcode
 @see dmat.c
 @else
 @brief 行列ベクトル演算 `y = A x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_mul_dmat_dvec(m, n, y, A, LDA, x);
 @endcode
 @see dmat.c
 @endif
 */
void dvec_mul_dmat_dvec(int m, int n, double *y, double *A, int LDA, double *x){
  int i,j;
  for(i=0; i<m; i++){
    y[i]=0;
    for(j=0; j<n; j++){
      y[i]+=MAT(A,i,j,LDA)*x[j];
    }
  }
}

// y=A'*x
/**
 @if en
 @brief Matrix-vector operation `y = A^T x`.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] y Result storage for y.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dvec_mul_dmat_t_dvec(m, n, y, A, LDA, x);
 @endcode
 @see dmat.c
 @else
 @brief 行列ベクトル演算 `y = A^T x`。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] y 結果 y の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dvec_mul_dmat_t_dvec(m, n, y, A, LDA, x);
 @endcode
 @see dmat.c
 @endif
 */
void dvec_mul_dmat_t_dvec(int m, int n, double *y, double *A, int LDA, double *x){
  int i,j;
  for(j=0; j<n; j++){
    y[j]=0;
    for(i=0; i<m; i++){
      y[j]+=MAT(A,i,j,LDA)*x[i];
    }
  }
}

/** @} */

//////////////////////////////////////////

/** @name z=z+f(x,y) */
/** @{ */


// y=y+A*x
/**
 @if en
 @brief For `0 <= i < m, 0 <= j < n`, evaluate `y[i]+=MAT(A,i,j,LDA)*x[j]`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] y Initial value and updated result.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dvec_add_mul_dmat_dvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < m, 0 <= j < n` の各添字で `y[i]+=MAT(A,i,j,LDA)*x[j]` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_add_mul_dmat_dvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void dvec_add_mul_dmat_dvec(int m, int n, double *y, double *A, int LDA, double *x){
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      y[i]+=MAT(A,i,j,LDA)*x[j];
    }
  }
}

// y=y-A*x
/**
 @if en
 @brief For `0 <= i < m, 0 <= j < n`, evaluate `y[i]-=MAT(A,i,j,LDA)*x[j]`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] y Initial value and updated result.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dvec_sub_mul_dmat_dvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < m, 0 <= j < n` の各添字で `y[i]-=MAT(A,i,j,LDA)*x[j]` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_sub_mul_dmat_dvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void dvec_sub_mul_dmat_dvec(int m, int n, double *y, double *A, int LDA, double *x){
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      y[i]-=MAT(A,i,j,LDA)*x[j];
    }
  }
}


// y=y+A'*x
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `y[j]+=MAT(A,i,j,LDA)*x[i]`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] y Initial value and updated result.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dvec_add_mul_dmat_t_dvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `y[j]+=MAT(A,i,j,LDA)*x[i]` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_add_mul_dmat_t_dvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void dvec_add_mul_dmat_t_dvec(int m, int n, double *y, double *A, int LDA, double *x){
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      y[j]+=MAT(A,i,j,LDA)*x[i];
    }
  }
}

// y=y-A'*x
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `y[j]-=MAT(A,i,j,LDA)*x[i]`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] y Initial value and updated result.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] x Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dvec_sub_mul_dmat_t_dvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `y[j]-=MAT(A,i,j,LDA)*x[i]` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] y 初期値と更新結果。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] x 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dvec_sub_mul_dmat_t_dvec(m, n, y, A, LDA, x);
 @endcode
 @see is_macros.h
 @endif
 */
void dvec_sub_mul_dmat_t_dvec(int m, int n, double *y, double *A, int LDA, double *x){
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      y[j]-=MAT(A,i,j,LDA)*x[i];
    }
  }
}

//////////////////////////////////////////


/** @} */


/**
 @if en
 @brief Allocate element storage.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @return Owned storage. Check for NULL and release with dmat_free().
 @details Use valid storage dimensions. New storage is independent of all inputs. Return expressions include `(double*)libis_checked_storage(m,n,sizeof(double))`.
 @code{.c}
 double* result = dmat_allocate(m, n);
 @endcode
 @see dmat.c
 @else
 @brief 要素領域を確保。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @return 呼出側所有。NULL を確認し、dmat_free() で解放する。
 @details 有効な格納寸法を指定する。確保する領域は入力とは独立。 戻り式の例は `(double*)libis_checked_storage(m,n,sizeof(double))`。
 @code{.c}
 double* result = dmat_allocate(m, n);
 @endcode
 @see dmat.c
 @endif
 */
double* dmat_allocate(int m, int n)
{
  return (double*)libis_checked_storage(m,n,sizeof(double));
}

/**
 @if en
 @brief Release the allocation.
 @param[in] A Ownership transferred for release.
 @return NULL. All aliases become invalid.
 @details Pass the original allocation and its original dimensions where required. No rounding. Return expressions include `NULL`, `A=NULL`.
 @code{.c}
 double* result = dmat_free(A);
 @endcode
 @see dmat.c
 @else
 @brief 確保した領域を解放。
 @param[in] A 所有権を渡して解放。
 @return NULL。別名参照も無効になる。
 @details 確保時のポインタと、必要に応じて確保時の寸法を渡す。丸めなし。 戻り式の例は `NULL`, `A=NULL`。
 @code{.c}
 double* result = dmat_free(A);
 @endcode
 @see dmat.c
 @endif
 */
double* dmat_free(double *A)
{
  if(A==NULL) return NULL;
  free(A);
  return A=NULL;
}

// A=zeros(m,n)
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(A,i,j,LDA)=0`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dmat_set_zeros(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(A,i,j,LDA)=0` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dmat_set_zeros(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void dmat_set_zeros(int m, int n, double *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)=0;
    }
  }
}

// A=ones(m,n)
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(A,i,j,LDA)=1`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dmat_set_ones(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(A,i,j,LDA)=1` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dmat_set_ones(m, n, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void dmat_set_ones(int m, int n, double *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)=1;
    }
  }
}

// A=ones(m,n)*a
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(A,i,j,LDA)=a`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dmat_set_all_d(m, n, A, LDA, a);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(A,i,j,LDA)=a` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dmat_set_all_d(m, n, A, LDA, a);
 @endcode
 @see is_macros.h
 @endif
 */
void dmat_set_all_d(int m, int n, double *A, int LDA, double a)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)=a;
    }
  }
}

// A=eye(m,n)
/**
 @if en
 @brief Set the identity pattern.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_set_eye(m, n, A, LDA);
 @endcode
 @see dmat.c
 @else
 @brief 単位行列を設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_set_eye(m, n, A, LDA);
 @endcode
 @see dmat.c
 @endif
 */
void dmat_set_eye(int m, int n, double *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      if(i==j) MAT(A,i,j,LDA)=1;
      else  MAT(A,i,j,LDA)=0;
    }
  }
}

// A=rand(m,n)*a+b
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(A,i,j,LDA)=genrand_real3()*a+b`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] A Writable result storage.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] b Shared across iterations.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Precision, rounding and exceptional values follow genrand_real3().
 @code{.c}
 dmat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see genrand_real3()
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(A,i,j,LDA)=genrand_real3()*a+b` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] A 書き込み可能な結果格納先。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] b 全反復で共通の入力。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 精度・丸め・特殊値の扱いは genrand_real3() に従う。
 @code{.c}
 dmat_set_rand(m, n, A, LDA, a, b);
 @endcode
 @see genrand_real3()
 @endif
 */
void dmat_set_rand(int m, int n, double *A, int LDA, double a, double b)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)=genrand_real3()*a+b;
    }
  }
}

//////////////////////////////////////////////////////////////////////////

// A(:,k) <-> A(:,l)
/**
 @if en
 @brief Exchange corresponding entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @param[in] l Dimension l.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_swap_columns(m, n, A, LDA, k, l);
 @endcode
 @see dvec_swap()
 @else
 @brief 対応する各要素を交換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] l 寸法 l。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_swap_columns(m, n, A, LDA, k, l);
 @endcode
 @see dvec_swap()
 @endif
 */
void dmat_swap_columns(int m, int n, double *A, int LDA, int k, int l)
{
  if(k<n && l<n && k!=l){
    dvec_swap(m,&COL(A,k,LDA),&COL(A,l,LDA));
  }
}

// A(k,:) <-> A(l,:)
/**
 @if en
 @brief Exchange rows.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @param[in] l Dimension l.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see dmat.c
 @else
 @brief 行を交換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] l 寸法 l。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_swap_rows(m, n, A, LDA, k, l);
 @endcode
 @see dmat.c
 @endif
 */
void dmat_swap_rows(int m, int n, double *A, int LDA, int k, int l)
{
  int j;
  double a;
  if(k<m && l<m){
    for(j=0; j<n; j++){
      a=MAT(A,k,j,LDA);
      MAT(A,k,j,LDA)=MAT(A,l,j,LDA);
      MAT(A,l,j,LDA)=a;
    }
  }
}

//////////////////////////////////////////////////////////////////////////


//////////////////////////////////////////////////////////////////////////

// B=A
/**
 @if en
 @brief Copy. For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)=MAT(A,i,j,LDA)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dmat_copy(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief コピー。`0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)=MAT(A,i,j,LDA)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dmat_copy(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void dmat_copy(int m, int n, double *B, int LDB, double *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)=MAT(A,i,j,LDA);
    }
  }
}

// B=A'
/**
 @if en
 @brief Copy. For `0 <= i < m, 0 <= j < n`, evaluate `MAT(B,j,i,LDB)=MAT(A,i,j,LDA)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[out] B Writable result storage.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable. A is m by n and B is n by m.
 @code{.c}
 dmat_copy_t(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief コピー。`0 <= i < m, 0 <= j < n` の各添字で `MAT(B,j,i,LDB)=MAT(A,i,j,LDA)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[out] B 書き込み可能な結果格納先。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。 A は m 行 n 列、B は n 行 m 列。
 @code{.c}
 dmat_copy_t(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void dmat_copy_t(int m, int n, double *B, int LDB, double *A, int LDA)
{
  int i,j;
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      MAT(B,j,i,LDB)=MAT(A,i,j,LDA);
    }
  }
}

//////////////////////////////////////////////////////////////////////////

// B(:,j)=A(:,I(j)) for 0<=j<n
/**
 @if en
 @brief Copy from the indexed source.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see dvec_copy_dvec()
 @else
 @brief 添字で指定した入力から複製。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_copy_col_index(m, n, B, LDB, A, LDA, I);
 @endcode
 @see dvec_copy_dvec()
 @endif
 */
void dmat_copy_col_index(int m, int n, double *B, int LDB, double *A, int LDA, int *I)
{
  int j;
  for(j=0; j<n; j++){
    dvec_copy_dvec(m,&COL(B,j,LDB),&COL(A,I[j],LDA));
  }
}

//////////////////////////////////////////////////////////////////////////

// A(:,j) <-> A(:,I[j]) for 0<=j<n
/**
 @if en
 @brief Permute entries using I.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] I Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_swap_index(m, n, A, LDA, I);
 @endcode
 @see dmat_allocate(), dmat_copy_col_index(), dmat_copy(), dmat_free()
 @else
 @brief I に従って要素を並べ替え。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] I 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_swap_index(m, n, A, LDA, I);
 @endcode
 @see dmat_allocate(), dmat_copy_col_index(), dmat_copy(), dmat_free()
 @endif
 */
void dmat_swap_index(int m, int n, double *A, int LDA, int *I)
{
  int LDB;
  double *B=NULL;
  LDB=m; B=dmat_allocate(LDB,n);
  dmat_copy_col_index(m,n,B,LDB,A,LDA,I);
  dmat_copy(m,n,A,LDA,B,LDB);
  B=dmat_free(B);
}

//////////////////////////////////////////////////////////////////////////


// A(k,k+offset)=a for k=0,1,..

/**
 @if en
 @brief Set diagonal entries to a scalar.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @param[in] offset Column minus row. Zero selects the main diagonal.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_diag_set_scalar(m, n, A, LDA, a, offset);
 @endcode
 @see dmat.c
 @else
 @brief 対角要素にスカラーを設定。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @param[in] offset 列番号と行番号の差。0 は主対角。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_diag_set_scalar(m, n, A, LDA, a, offset);
 @endcode
 @see dmat.c
 @endif
 */
void dmat_diag_set_scalar(int m, int n, double *A, int LDA, double a, int offset)
{
  int i,j;
  for(i=0; i<m; i++){
    j=i+offset;
    if(i>=0 && j>=0 && i<m && j<n){
      MAT(A,i,j,LDA)=a;
    }
  }
}

/**
 @if en
 @brief Add to the diagonal.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_diag_add_scalar(n, A, LDA, a);
 @endcode
 @see dmat.c
 @else
 @brief 対角要素に加算。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_diag_add_scalar(n, A, LDA, a);
 @endcode
 @see dmat.c
 @endif
 */
void dmat_diag_add_scalar(int n, double *A, int LDA, double a)
{
  int k;
  for(k=0; k<n; k++){
    MAT(A,k,k,LDA)+=a;
  }
}

// A(k,k)-=a for k=0,1,..,n-1
/**
 @if en
 @brief Subtract from the diagonal.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] a Input a.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_diag_sub_scalar(n, A, LDA, a);
 @endcode
 @see dmat.c
 @else
 @brief 対角要素から減算。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] a 入力 a。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_diag_sub_scalar(n, A, LDA, a);
 @endcode
 @see dmat.c
 @endif
 */
void dmat_diag_sub_scalar(int n, double *A, int LDA, double a)
{
  int k;
  for(k=0; k<n; k++){
    MAT(A,k,k,LDA)-=a;
  }
}

// B=B+A
/**
 @if en
 @brief Addition. For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)+=MAT(A,i,j,LDA)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] B Initial value and updated result.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dmat_add(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief 加算。`0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)+=MAT(A,i,j,LDA)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dmat_add(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void dmat_add(int m, int n, double *B, int LDB, double *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)+=MAT(A,i,j,LDA);
    }
  }
}

// B=B-A
/**
 @if en
 @brief Subtraction. For `0 <= j < n, 0 <= i < m`, evaluate `MAT(B,i,j,LDB)-=MAT(A,i,j,LDA)`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] B Initial value and updated result.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dmat_sub(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @else
 @brief 減算。`0 <= j < n, 0 <= i < m` の各添字で `MAT(B,i,j,LDB)-=MAT(A,i,j,LDA)` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] B 初期値と更新結果。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dmat_sub(m, n, B, LDB, A, LDA);
 @endcode
 @see is_macros.h
 @endif
 */
void dmat_sub(int m, int n, double *B, int LDB, double *A, int LDA)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(B,i,j,LDB)-=MAT(A,i,j,LDA);
    }
  }
}

// C=A*B
/**
 @if en
 @brief Matrix product C = A B.
 @param[in] l Dimension l.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] C Result storage for C.
 @param[in] LDC Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. A is l by m, B is m by n and C is l by n. No return value.
 @code{.c}
 dmat_prod(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see dmat.c
 @else
 @brief 行列積 C = A B。
 @param[in] l 寸法 l。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] C 結果 C の格納先。
 @param[in] LDC 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 A は l 行 m 列、B は m 行 n 列、C は l 行 n 列。 戻り値なし。
 @code{.c}
 dmat_prod(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see dmat.c
 @endif
 */
void dmat_prod(int l, int m, int n, double *C, int LDC, double *A, int LDA, double *B, int LDB)
{
  int i,j,k;
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      MAT(C,i,j,LDC)=0;
      for(k=0; k<m; k++){
	MAT(C,i,j,LDC)+=MAT(A,i,k,LDA)*MAT(B,k,j,LDB);
      }
    }
  }
}

// C=C+A*B
/**
 @if en
 @brief For `0 <= i < l, 0 <= j < n, 0 <= k < m`, evaluate `MAT(C,i,j,LDC)+=MAT(A,i,k,LDA)*MAT(B,k,j,LDB)`.
 @param[in] l Iteration count for i (nonnegative).
 @param[in] m Iteration count for k (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] C Initial value and updated result.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dmat_add_prod(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < l, 0 <= j < n, 0 <= k < m` の各添字で `MAT(C,i,j,LDC)+=MAT(A,i,k,LDA)*MAT(B,k,j,LDB)` を実行する。
 @param[in] l i の反復数（非負）。
 @param[in] m k の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] C 初期値と更新結果。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dmat_add_prod(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see is_macros.h
 @endif
 */
void dmat_add_prod(int l, int m, int n, double *C, int LDC, double *A, int LDA, double *B, int LDB)
{
  int i,j,k;
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      for(k=0; k<m; k++){
	MAT(C,i,j,LDC)+=MAT(A,i,k,LDA)*MAT(B,k,j,LDB);
      }
    }
  }
}

// C=C-A*B
/**
 @if en
 @brief For `0 <= i < l, 0 <= j < n, 0 <= k < m`, evaluate `MAT(C,i,j,LDC)-=MAT(A,i,k,LDA)*MAT(B,k,j,LDB)`.
 @param[in] l Iteration count for i (nonnegative).
 @param[in] m Iteration count for k (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] C Initial value and updated result.
 @param[in] LDC Physical extent used in the offset below, in elements.
 @param[in] A Input array indexed in the expression.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] B Input array indexed in the expression.
 @param[in] LDB Physical extent used in the offset below, in elements.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dmat_sub_prod(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= i < l, 0 <= j < n, 0 <= k < m` の各添字で `MAT(C,i,j,LDC)-=MAT(A,i,k,LDA)*MAT(B,k,j,LDB)` を実行する。
 @param[in] l i の反復数（非負）。
 @param[in] m k の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] C 初期値と更新結果。
 @param[in] LDC 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] A 式中の添字で参照する入力配列。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] B 式中の添字で参照する入力配列。
 @param[in] LDB 下記の添字計算で用いる格納寸法（要素単位）。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dmat_sub_prod(l, m, n, C, LDC, A, LDA, B, LDB);
 @endcode
 @see is_macros.h
 @endif
 */
void dmat_sub_prod(int l, int m, int n, double *C, int LDC, double *A, int LDA, double *B, int LDB)
{
  int i,j,k;
  for(i=0; i<l; i++){
    for(j=0; j<n; j++){
      for(k=0; k<m; k++){
	MAT(C,i,j,LDC)-=MAT(A,i,k,LDA)*MAT(B,k,j,LDB);
      }
    }
  }
}

// A=A+a*x*y'
/**
 @if en
 @brief For `0 <= j < n, 0 <= i < m`, evaluate `MAT(A,i,j,LDA)+=a*x[i]*y[j]`.
 @param[in] m Iteration count for i (nonnegative).
 @param[in] n Iteration count for j (nonnegative).
 @param[in,out] A Initial value and updated result.
 @param[in] LDA Physical extent used in the offset below, in elements.
 @param[in] a Shared across iterations.
 @param[in] x Input array indexed in the expression.
 @param[in] y Input array indexed in the expression.
 @details Use initialized, caller-owned storage covering all indices. Keep outputs disjoint from inputs and each other. Bounds are unchecked. No return value. MAT offset: row + column*LD. Uses native double arithmetic where applicable.
 @code{.c}
 dmat_rank1op(m, n, A, LDA, a, x, y);
 @endcode
 @see is_macros.h
 @else
 @brief `0 <= j < n, 0 <= i < m` の各添字で `MAT(A,i,j,LDA)+=a*x[i]*y[j]` を実行する。
 @param[in] m i の反復数（非負）。
 @param[in] n j の反復数（非負）。
 @param[in,out] A 初期値と更新結果。
 @param[in] LDA 下記の添字計算で用いる格納寸法（要素単位）。
 @param[in] a 全反復で共通の入力。
 @param[in] x 式中の添字で参照する入力配列。
 @param[in] y 式中の添字で参照する入力配列。
 @details 全添字を収める初期化済みの領域を呼出側で用意し、出力は入力および他の出力と分ける。範囲検査なし。戻り値なし。 MAT の位置は 行 + 列*LD。 浮動小数点演算は double に従う。
 @code{.c}
 dmat_rank1op(m, n, A, LDA, a, x, y);
 @endcode
 @see is_macros.h
 @endif
 */
void dmat_rank1op(int m, int n, double *A, int LDA, double a, double *x, double *y)
{
  int i,j;
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      MAT(A,i,j,LDA)+=a*x[i]*y[j];
    }
  }
}

///////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Scale by the reciprocal of the norm.
 @param[in] m Dimension m.
 @param[in] n Positive element count.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 dmat_normalize(m, n, A, LDA);
 @endcode
 @see dvec_normalize_dvec()
 @else
 @brief ノルムの逆数を掛けて正規化。
 @param[in] m 寸法 m。
 @param[in] n 正の要素数。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 dmat_normalize(m, n, A, LDA);
 @endcode
 @see dvec_normalize_dvec()
 @endif
 */
void dmat_normalize(int m, int n, double *A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    dvec_normalize_dvec(m,&COL(A,j,LDA),&COL(A,j,LDA));
  }
}

/**
 @if en
 @brief Normalize direction and sign.
 @param[in] m Dimension m.
 @param[in] n Positive element count.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @warning Use nonzero input vectors to avoid dividing by zero.
 @code{.c}
 dmat_normalize_sgn(m, n, A, LDA);
 @endcode
 @see dvec_normalize_sgn_dvec()
 @else
 @brief 方向と符号を正規化。
 @param[in] m 寸法 m。
 @param[in] n 正の要素数。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @warning ゼロ除算を避けるため非零ベクトルを使う。
 @code{.c}
 dmat_normalize_sgn(m, n, A, LDA);
 @endcode
 @see dvec_normalize_sgn_dvec()
 @endif
 */
void dmat_normalize_sgn(int m, int n, double *A, int LDA)
{
  int j;
  for(j=0; j<n; j++){
    dvec_normalize_sgn_dvec(m,&COL(A,j,LDA),&COL(A,j,LDA));
  }
}

//////////////////////////////////////

// x(j)=max(abs(A(:,j)-B(:,j))) for j=1,2,..,n
/**
 @if en
 @brief Maximum distance between corresponding columns.
 @param[in,out] x Initial data and updated result.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] B Input B.
 @param[in] LDB Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_sub_norm_max(x, m, n, A, LDA, B, LDB);
 @endcode
 @see dmax_abs_sub_dvec_dvec()
 @else
 @brief 対応する列間の最大ノルム距離。
 @param[in,out] x 初期値と更新後の値。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] B 入力 B。
 @param[in] LDB 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_sub_norm_max(x, m, n, A, LDA, B, LDB);
 @endcode
 @see dmax_abs_sub_dvec_dvec()
 @endif
 */
void dmat_sub_norm_max(double *x, int m, int n, double *A, int LDA, double *B, int LDB)
{
  int j;
  for(j=0; j<n; j++){
    x[j]=dmax_abs_sub_dvec_dvec(m,&COL(A,j,LDA),&COL(B,j,LDB));
  }
}

//////////////////////////////////////

// y(j)=max(abs(A(:,j)-x)) for j=1,2,..,n
/**
 @if en
 @brief Maximum distance from x per column.
 @param[out] y Result storage for y.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_dist_norm_max(y, m, n, A, LDA, x);
 @endcode
 @see dmax_abs_sub_dvec_dvec()
 @else
 @brief 各列と x の最大ノルム距離。
 @param[out] y 結果 y の格納先。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_dist_norm_max(y, m, n, A, LDA, x);
 @endcode
 @see dmax_abs_sub_dvec_dvec()
 @endif
 */
void dmat_dist_norm_max(double *y, int m, int n, double *A, int LDA, double *x)
{
  int j;
  for(j=0; j<n; j++){
    y[j]=dmax_abs_sub_dvec_dvec(m,&COL(A,j,LDA),x);
  }
}

//////////////////////////////////////

// y=char(x)
/**
 @if en
 @brief Format entries as strings.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] B Initial data and updated result.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @warning Each string slot must contain NULL or an owned replaceable string.
 @code{.c}
 dmat_get_s(m, n, B, LDB, A, LDA, format, digits);
 @endcode
 @see char_renew_sprintf()
 @else
 @brief 各要素を書式付き文字列に変換。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] B 初期値と更新後の値。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @warning 各文字列の初期値は NULL または置換可能な所有文字列とする。
 @code{.c}
 dmat_get_s(m, n, B, LDB, A, LDA, format, digits);
 @endcode
 @see char_renew_sprintf()
 @endif
 */
void dmat_get_s(int m, int n, char **B, int LDB, double *A, int LDA, char format, int digits)
{
  char f[1024];
  int i,j;
  LIBIS_FORMAT(f,"%%-.%d%c",digits,format);
  if(A==NULL){ return; }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){
      MAT(B,i,j,LDB)=char_renew_sprintf(MAT(B,i,j,LDB),NULL,f,MAT(A,i,j,LDA));
    }
  }
}

//////////////////////////////////////

/**
 @if en
 @brief Print formatted entries.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] name Display label.
 @param[in] format Input format.
 @param[in] digits Digit count.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dmat_print(m, n, A, LDA, name, format, digits);
 @endcode
 @see svec_allocate(), dmat_get_s(), smat_print(), svec_free()
 @else
 @brief 要素を書式付きで出力。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] name 表示名。
 @param[in] format 入力 format。
 @param[in] digits 桁数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dmat_print(m, n, A, LDA, name, format, digits);
 @endcode
 @see svec_allocate(), dmat_get_s(), smat_print(), svec_free()
 @endif
 */
void dmat_print(int m, int n, double *A, int LDA, char *name, char format, int digits)
{
  char **s=NULL;
  if(A==NULL){
    if(name!=NULL){ printf("%s=NULL\n",name); }
    else          { printf("NULL\n"); }
    return;
  }
  s=svec_allocate(m*n);
  dmat_get_s(m,n,s,m,A,LDA,format,digits);
  smat_print(m,n,s,m,name);
  s=svec_free(m*n,s);
}

/////////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Save text data.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 dmat_save(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see dmat.c
 @else
 @brief テキスト形式で保存。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 dmat_save(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see dmat.c
 @endif
 */
void dmat_save(int m, int n, double *A, int LDA, char* fmt, ...)
{
  int i,j;
  char fname[FILE_NAME_LENGTH_MAX];
  va_list argp;
  FILE *fid;
  va_start(argp,fmt); LIBIS_VFORMAT(fname,fmt,argp); // file name
  if((fid=fopen(fname,"w"))==0){ ERROR_AT; printf("Cant't open file: %s\n",fname); LIBIS_FAIL(); } // open
  // write
  for(j=0; j<n; j++){
    for(i=0; i<m; i++){
      fprintf(fid,"%d\t%d\t%+.20e\n",i,j,MAT(A,i,j,LDA));
    }
  }
  // close
  fclose(fid);
}

//////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Save binary data.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 dmat_bin_save(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @else
 @brief バイナリ形式で保存。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 dmat_bin_save(m, n, A, LDA, "%s", "data.bin");
 @endcode
 @see libis_binary_save()
 @endif
 */
void dmat_bin_save(int m, int n, double *A, int LDA, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  if(libis_binary_save(path,'d',1,m,n,A,LDA)) LIBIS_FAIL();
}

/**
 @if en
 @brief Allocate and load binary data.
 @param[out] m Dimension read from file.
 @param[out] n Dimension read from file.
 @param[in] fmt Format string.
 @param[in] ... Arguments matching fmt.
 @return Owned storage. Check for NULL and release with dmat_free().
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. Pass a literal format such as "%s" for a filename. Failure path: LIBIS_FAIL. Return expressions include `out`.
 @code{.c}
 double * result = dmat_bin_load(m, n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @else
 @brief 領域を確保してバイナリ形式で読込。
 @param[out] m ファイルから読み込んだ寸法。
 @param[out] n ファイルから読み込んだ寸法。
 @param[in] fmt 書式文字列。
 @param[in] ... fmt の書式引数。
 @return 呼出側所有。NULL を確認し、dmat_free() で解放する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 ファイル名は "%s" などの固定書式で渡す。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `out`。
 @code{.c}
 double * result = dmat_bin_load(m, n, "%s", "data.bin");
 @endcode
 @see libis_binary_load()
 @endif
 */
double *dmat_bin_load(int *m, int *n, char* fmt, ...)
{
  char path[FILE_NAME_LENGTH_MAX+1];
  va_list args;
  va_start(args,fmt);
  LIBIS_VFORMAT(path,fmt,args);
  void *out;
  if(libis_binary_load(path,'d',1,m,n,&out)==2) LIBIS_FAIL();
  return out;
}

//EOF
