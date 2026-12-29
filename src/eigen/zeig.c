/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_zvec.h"
#include"is_dvec.h"
#include"is_zmat.h"
#include"is_zeig.h"
#include"mt19937ar.h"


// F=A*X-lambda*X
/**
 @if en
 @brief Eigenpair residual F = A X − λ X.
 @param[in] n Order of A and eigenvector length.
 @param[out] F Result storage for F.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] X Input X.
 @param[in] lambda Input lambda.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zeig_residual(n, F, A, LDA, X, lambda);
 @endcode
 @see libis_zvec_mul_zvec_zscalar(), libis_zvec_neg_zvec(), libis_zvec_add_mul_zmat_zvec()
 @else
 @brief 固有対の残差 F = A X − λ X。
 @param[in] n A の次数および固有ベクトルの長さ。
 @param[out] F 結果 F の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] X 入力 X。
 @param[in] lambda 入力 lambda。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zeig_residual(n, F, A, LDA, X, lambda);
 @endcode
 @see libis_zvec_mul_zvec_zscalar(), libis_zvec_neg_zvec(), libis_zvec_add_mul_zmat_zvec()
 @endif
 */
void libis_zeig_residual(int n, dcomplex *F, dcomplex *A, int LDA, dcomplex *X, dcomplex lambda)
{
  libis_zvec_mul_zvec_zscalar(n,F,X,lambda);     // F=lambda*X
  libis_zvec_neg_zvec(n,F,F);                  // F=-F
  libis_zvec_add_mul_zmat_zvec(n,n,F,A,LDA,X);      // F=A*X-lambda*X
}

// E(k)=max(abs(A*X(:,k)-lambda(k)*X(:,k))), k=1,2,..,n
/**
 @if en
 @brief Compute the maximum norm of each eigenpair residual.
 @param[in] n Order of A and eigenvector length.
 @param[out] E n residual norms in column order.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] X n eigenvectors stored as columns.
 @param[in] LDX Leading dimension in elements.
 @param[in] lambda n eigenvalues in column order.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zeig_residual_norm_max(n, E, A, LDA, X, LDX, lambda);
 @endcode
 @see libis_zvec_allocate(), libis_zeig_residual(), libis_dnorm_max_zvec(), libis_zvec_free()
 @else
 @brief 固有対ごとに残差の最大ノルムを計算。
 @param[in] n A の次数および固有ベクトルの長さ。
 @param[out] E 列順の残差ノルム n 個。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] X 固有ベクトル n 本を列に並べた行列。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] lambda 列順の固有値 n 個。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zeig_residual_norm_max(n, E, A, LDA, X, LDX, lambda);
 @endcode
 @see libis_zvec_allocate(), libis_zeig_residual(), libis_dnorm_max_zvec(), libis_zvec_free()
 @endif
 */
void libis_zeig_residual_norm_max(int n, double *E, dcomplex *A, int LDA, dcomplex *X, int LDX, dcomplex *lambda)
{
  int j;
  dcomplex *F=NULL;
  F=libis_zvec_allocate(n);
  for(j=0; j<n; j++){
    libis_zeig_residual(n,F,A,LDA,&COL(X,j,LDX),lambda[j]);
    E[j]=libis_dnorm_max_zvec(n,F);
  }
  F=libis_zvec_free(F);
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Sort eigenpairs in reverse order of libis_zvec_sort().
 @param[in] n Length of each eigenvector.
 @param[in] k Number of eigenpairs.
 @param[in,out] lambda k eigenvalues.
 @param[in,out] X n by k matrix of eigenvectors.
 @param[in] LDX Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zeig_sort(n, k, lambda, X, LDX);
 @endcode
 @see libis_ivec_allocate(), libis_zmat_allocate(), libis_zvec_sort(), libis_ivec_reverse(), libis_zvec_reverse()
 @else
 @brief libis_zvec_sort() の逆順に固有対を並べる。
 @param[in] n 固有ベクトルの長さ。
 @param[in] k 固有対の数。
 @param[in,out] lambda 固有値 k 個。
 @param[in,out] X 固有ベクトルを列に持つ n 行 k 列の行列。
 @param[in] LDX 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zeig_sort(n, k, lambda, X, LDX);
 @endcode
 @see libis_ivec_allocate(), libis_zmat_allocate(), libis_zvec_sort(), libis_ivec_reverse(), libis_zvec_reverse()
 @endif
 */
void libis_zeig_sort(int n, int k, dcomplex *lambda, dcomplex *X, int LDX)
{
  int LDY,*index=NULL;
  dcomplex *Y=NULL;
  // allocate
  index=libis_ivec_allocate(k);
  LDY=n; Y=libis_zmat_allocate(LDY,k);
  // sort
  libis_zvec_sort(k,lambda,index);
  libis_ivec_reverse(k,index);
  libis_zvec_reverse(k,lambda);
  libis_zmat_copy_col_index(n,k,Y,LDY,X,LDX,index);
  libis_zmat_copy(n,k,X,LDX,Y,LDY);
  // free
  index=libis_ivec_free(index);
  Y=libis_zmat_free(Y);
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Apply the supplied permutation to eigenvalues and eigenvectors.
 @param[in] n Length of each eigenvector.
 @param[in] k Number of eigenpairs.
 @param[in,out] lambda k eigenvalues.
 @param[in,out] X n by k matrix of eigenvectors.
 @param[in] LDX Leading dimension in elements.
 @param[in] index Permutation of 0 through k−1 giving the source column at each destination.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zeig_sort_index(n, k, lambda, X, LDX, index);
 @endcode
 @see libis_zvec_swap_index(), libis_zmat_swap_index()
 @else
 @brief 指定順に固有値と固有ベクトルを並べ替え。
 @param[in] n 固有ベクトルの長さ。
 @param[in] k 固有対の数。
 @param[in,out] lambda 固有値 k 個。
 @param[in,out] X 固有ベクトルを列に持つ n 行 k 列の行列。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] index 各出力列に対応する入力列を並べた 0 から k−1 の置換。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zeig_sort_index(n, k, lambda, X, LDX, index);
 @endcode
 @see libis_zvec_swap_index(), libis_zmat_swap_index()
 @endif
 */
void libis_zeig_sort_index(int n, int k, dcomplex *lambda, dcomplex *X, int LDX, int *index)
{
  libis_zvec_swap_index(k,lambda,index);
  libis_zmat_swap_index(n,k,X,LDX,index);
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Match X0 in order, choosing the closest remaining eigenpair at each step.
 @param[in] n Length of each eigenvector.
 @param[in] k Number of eigenpairs.
 @param[in,out] lambda k eigenvalues.
 @param[in,out] X n by k matrix of eigenvectors.
 @param[in] LDX Leading dimension in elements.
 @param[in] X0 n by k reference matrix. Distance is the largest absolute entrywise difference.
 @param[in] LDX0 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zeig_sort_vector_guide(n, k, lambda, X, LDX, X0, LDX0);
 @endcode
 @see libis_dvec_allocate(), libis_zmat_cols_max_abs_sub_zvec(), libis_dmin_abs_dvec_index(), libis_zvec_swap(), libis_zvec_swap_at()
 @else
 @brief X0 の順に、未選択の固有対から距離が最小のものを選ぶ。
 @param[in] n 固有ベクトルの長さ。
 @param[in] k 固有対の数。
 @param[in,out] lambda 固有値 k 個。
 @param[in,out] X 固有ベクトルを列に持つ n 行 k 列の行列。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] X0 n 行 k 列の参照行列。距離は成分差の絶対値の最大値。
 @param[in] LDX0 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zeig_sort_vector_guide(n, k, lambda, X, LDX, X0, LDX0);
 @endcode
 @see libis_dvec_allocate(), libis_zmat_cols_max_abs_sub_zvec(), libis_dmin_abs_dvec_index(), libis_zvec_swap(), libis_zvec_swap_at()
 @endif
 */
void libis_zeig_sort_vector_guide(int n, int k, dcomplex *lambda, dcomplex *X, int LDX, dcomplex *X0, int LDX0)
{
  int i,j;
  double *a;
  a=libis_dvec_allocate(k);
  for(j=0; j<k; j++){
    libis_zmat_cols_max_abs_sub_zvec(a,n,k,X,LDX,&COL(X0,j,LDX0));
    libis_dmin_abs_dvec_index(k-j,a+j,&i);
    i+=j;
    if(i!=j){
      libis_zvec_swap(n,&COL(X,i,LDX),&COL(X,j,LDX));
      libis_zvec_swap_at(lambda,i,j);
    }
  }
  a=libis_dvec_free(a);
}

/**
 @if en
 @brief Match lambda0 in order, choosing the closest remaining eigenpair at each step.
 @param[in] n Length of each eigenvector.
 @param[in] k Number of eigenpairs.
 @param[in,out] lambda k eigenvalues.
 @param[in,out] X n by k matrix of eigenvectors.
 @param[in] LDX Leading dimension in elements.
 @param[in] lambda0 k reference eigenvalues. Distance is the absolute difference.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zeig_sort_value_guide(n, k, lambda, X, LDX, lambda0);
 @endcode
 @see libis_dvec_allocate(), libis_dvec_abs_sub_zvec_zscalar(), libis_dmin_abs_dvec_index(), libis_zvec_swap(), libis_zvec_swap_at()
 @else
 @brief lambda0 の順に、未選択の固有対から距離が最小のものを選ぶ。
 @param[in] n 固有ベクトルの長さ。
 @param[in] k 固有対の数。
 @param[in,out] lambda 固有値 k 個。
 @param[in,out] X 固有ベクトルを列に持つ n 行 k 列の行列。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] lambda0 参照固有値 k 個。距離は差の絶対値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zeig_sort_value_guide(n, k, lambda, X, LDX, lambda0);
 @endcode
 @see libis_dvec_allocate(), libis_dvec_abs_sub_zvec_zscalar(), libis_dmin_abs_dvec_index(), libis_zvec_swap(), libis_zvec_swap_at()
 @endif
 */
void libis_zeig_sort_value_guide(int n, int k, dcomplex *lambda, dcomplex *X, int LDX, dcomplex *lambda0)
{
  int i,j;
  double *a;
  a=libis_dvec_allocate(k);
  for(j=0; j<k; j++){
    libis_dvec_abs_sub_zvec_zscalar(k,a,lambda,lambda0[j]);
    libis_dmin_abs_dvec_index(k-j,a+j,&i);
    i+=j;
    if(i!=j){
      libis_zvec_swap(n,&COL(X,i,LDX),&COL(X,j,LDX));
      libis_zvec_swap_at(lambda,i,j);
    }
  }
  a=libis_dvec_free(a);
}


//EOF
