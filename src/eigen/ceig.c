/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_rvec.h"
#include"is_cvec.h"
#include"is_cmat.h"
#include"is_ceig.h"

/**
 @file ceig.c
 @if en
 @brief Eigenpair calculations for multiple-precision complex numbers.
 @see @ref cmulti.c, @ref cvec.c, @ref cmat.c
 @else
 @brief 多倍長精度の複素数を用いた固有対の計算。
 @see @ref cmulti.c, @ref cvec.c, @ref cmat.c
 @endif
 */

/**
 @if en
 @brief Eigenpair residual F = A x − λ x.
 @param[in] n Order of A and eigenvector length.
 @param[out] F Result storage for F.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @param[in] lambda Input lambda.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_ceig_residual(n, F, A, LDA, x, lambda);
 @endcode
 @see libis_cvec_mul_cvec_cscalar(), libis_cvec_neg_cvec(), libis_cvec_add_mul_cmat_cvec()
 @else
 @brief 固有対の残差 F = A x − λ x。
 @param[in] n A の次数および固有ベクトルの長さ。
 @param[out] F 結果 F の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @param[in] lambda 入力 lambda。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_ceig_residual(n, F, A, LDA, x, lambda);
 @endcode
 @see libis_cvec_mul_cvec_cscalar(), libis_cvec_neg_cvec(), libis_cvec_add_mul_cmat_cvec()
 @endif
 */
void libis_ceig_residual(int n, cmulti **F, cmulti **A, int LDA, cmulti **x, cmulti *lambda)
{
  libis_cvec_mul_cvec_cscalar(n,F,x,lambda);      // F=x*lambda
  libis_cvec_neg_cvec(n,F,F);               // F=-x*lambda
  libis_cvec_add_mul_cmat_cvec(n,n,F,A,LDA,x); // F=A*x-lambda*x
}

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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_ceig_residual_norm_max(n, E, A, LDA, X, LDX, lambda);
 @endcode
 @see libis_cvec_allocate_prec(), libis_rvec_get_prec_max(), libis_ceig_residual(), libis_rmax_abs_cvec(), libis_cvec_free()
 @else
 @brief 固有対ごとに残差の最大ノルムを計算。
 @param[in] n A の次数および固有ベクトルの長さ。
 @param[out] E 列順の残差ノルム n 個。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] X 固有ベクトル n 本を列に並べた行列。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] lambda 列順の固有値 n 個。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_ceig_residual_norm_max(n, E, A, LDA, X, LDX, lambda);
 @endcode
 @see libis_cvec_allocate_prec(), libis_rvec_get_prec_max(), libis_ceig_residual(), libis_rmax_abs_cvec(), libis_cvec_free()
 @endif
 */
void libis_ceig_residual_norm_max(int n, rmulti **E, cmulti **A, int LDA, cmulti **X, int LDX, cmulti **lambda)
{
  int j;
  cmulti **F=NULL;
  F=libis_cvec_allocate_prec(n,libis_rvec_get_prec_max(n,E));
  for(j=0; j<n; j++){
    libis_ceig_residual(n,F,A,LDA,&COL(X,j,LDX),lambda[j]);
    libis_rmax_abs_cvec(E[j],n,F);
  }
  F=libis_cvec_free(n,F); // free
}

/**
 @if en
 @brief Sort eigenpairs in reverse order of libis_cvec_sort().
 @param[in] n Length of each eigenvector.
 @param[in] k Number of eigenpairs.
 @param[in,out] lambda k eigenvalues.
 @param[in,out] X n by k matrix of eigenvectors.
 @param[in] LDX Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_ceig_sort(n, k, lambda, X, LDX);
 @endcode
 @see libis_ivec_allocate(), libis_cvec_sort(), libis_ivec_reverse(), libis_cvec_reverse(), libis_cmat_swap_index()
 @else
 @brief libis_cvec_sort() の逆順に固有対を並べる。
 @param[in] n 固有ベクトルの長さ。
 @param[in] k 固有対の数。
 @param[in,out] lambda 固有値 k 個。
 @param[in,out] X 固有ベクトルを列に持つ n 行 k 列の行列。
 @param[in] LDX 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_ceig_sort(n, k, lambda, X, LDX);
 @endcode
 @see libis_ivec_allocate(), libis_cvec_sort(), libis_ivec_reverse(), libis_cvec_reverse(), libis_cmat_swap_index()
 @endif
 */
void libis_ceig_sort(int n, int k, cmulti **lambda, cmulti **X, int LDX)
{
  int *index=NULL;
  // allocate
  index=libis_ivec_allocate(k);
  // sort
  libis_cvec_sort(k,lambda,index);
  libis_ivec_reverse(k,index);
  libis_cvec_reverse(k,lambda);
  libis_cmat_swap_index(n,k,X,LDX,index);
  // free
  index=libis_ivec_free(index);
}

/**
 @if en
 @brief Apply the supplied permutation to eigenvalues and eigenvectors.
 @param[in] n Length of each eigenvector.
 @param[in] k Number of eigenpairs.
 @param[in,out] lambda k eigenvalues.
 @param[in,out] X n by k matrix of eigenvectors.
 @param[in] LDX Leading dimension in elements.
 @param[in] index Permutation of 0 through k−1 giving the source column at each destination.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_ceig_sort_index(n, k, lambda, X, LDX, index);
 @endcode
 @see libis_cvec_swap_index(), libis_cmat_swap_index()
 @else
 @brief 指定順に固有値と固有ベクトルを並べ替え。
 @param[in] n 固有ベクトルの長さ。
 @param[in] k 固有対の数。
 @param[in,out] lambda 固有値 k 個。
 @param[in,out] X 固有ベクトルを列に持つ n 行 k 列の行列。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] index 各出力列に対応する入力列を並べた 0 から k−1 の置換。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_ceig_sort_index(n, k, lambda, X, LDX, index);
 @endcode
 @see libis_cvec_swap_index(), libis_cmat_swap_index()
 @endif
 */
void libis_ceig_sort_index(int n, int k, cmulti **lambda, cmulti **X, int LDX, const int *index)
{
  libis_cvec_swap_index(k,lambda,index);
  libis_cmat_swap_index(n,k,X,LDX,index);
}

/**
 @if en
 @brief Match X0 in order, choosing the closest remaining eigenpair at each step.
 @param[in] n Length of each eigenvector.
 @param[in] k Number of eigenpairs.
 @param[in,out] lambda k eigenvalues. May be NULL.
 @param[in,out] X n by k matrix of eigenvectors.
 @param[in] LDX Leading dimension in elements.
 @param[in] X0 n by k reference matrix. Distance is the largest absolute entrywise difference.
 @param[in] LDX0 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_ceig_sort_vector_guide(n, k, lambda, X, LDX, X0, LDX0);
 @endcode
 @see libis_cmat_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_cmat_cols_max_abs_sub_cvec(), libis_rmin_abs_rvec_index()
 @else
 @brief X0 の順に、未選択の固有対から距離が最小のものを選ぶ。
 @param[in] n 固有ベクトルの長さ。
 @param[in] k 固有対の数。
 @param[in,out] lambda 固有値 k 個。NULL 可。
 @param[in,out] X 固有ベクトルを列に持つ n 行 k 列の行列。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] X0 n 行 k 列の参照行列。距離は成分差の絶対値の最大値。
 @param[in] LDX0 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_ceig_sort_vector_guide(n, k, lambda, X, LDX, X0, LDX0);
 @endcode
 @see libis_cmat_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_cmat_cols_max_abs_sub_cvec(), libis_rmin_abs_rvec_index()
 @endif
 */
void libis_ceig_sort_vector_guide(int n, int k, cmulti **lambda, cmulti **X, int LDX, cmulti **X0, int LDX0)
{
  int i,j,prec;
  rmulti *value,**a;
  prec=libis_cmat_get_prec_max(n,k,X0,LDX0);
  value=libis_rallocate_prec(prec);
  a=libis_rvec_allocate_prec(k,prec);
  for(j=0; j<k; j++){
    libis_cmat_cols_max_abs_sub_cvec(a,n,k,X,LDX,&COL(X0,j,LDX0));
    libis_rmin_abs_rvec_index(value,k-j,a+j,&i);
    i+=j;
    if(i!=j){
      libis_cvec_swap(n,&COL(X,i,LDX),&COL(X,j,LDX));
      if(lambda!=NULL){ libis_cswap(lambda[i],lambda[j]); }
    }
  }
  value=libis_rmfree(value);
  a=libis_rvec_free(k,a);
}

/**
 @if en
 @brief Match lambda0 in order, choosing the closest remaining eigenpair at each step.
 @param[in] n Length of each eigenvector.
 @param[in] k Number of eigenpairs.
 @param[in,out] lambda k eigenvalues.
 @param[in,out] X n by k matrix of eigenvectors. May be NULL.
 @param[in] LDX Leading dimension in elements.
 @param[in] lambda0 k reference eigenvalues. Distance is the absolute difference.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_ceig_sort_value_guide(n, k, lambda, X, LDX, lambda0);
 @endcode
 @see libis_cvec_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_rvec_abs_sub_cvec_cscalar(), libis_rmin_abs_rvec_index()
 @else
 @brief lambda0 の順に、未選択の固有対から距離が最小のものを選ぶ。
 @param[in] n 固有ベクトルの長さ。
 @param[in] k 固有対の数。
 @param[in,out] lambda 固有値 k 個。
 @param[in,out] X 固有ベクトルを列に持つ n 行 k 列の行列。NULL 可。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] lambda0 参照固有値 k 個。距離は差の絶対値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_ceig_sort_value_guide(n, k, lambda, X, LDX, lambda0);
 @endcode
 @see libis_cvec_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_rvec_abs_sub_cvec_cscalar(), libis_rmin_abs_rvec_index()
 @endif
 */
void libis_ceig_sort_value_guide(int n, int k, cmulti **lambda, cmulti **X, int LDX, cmulti **lambda0)
{
  int i,j,prec;
  rmulti *value,**a;
  prec=libis_cvec_get_prec_max(k,lambda0);
  value=libis_rallocate_prec(prec);
  a=libis_rvec_allocate_prec(k,prec);
  for(j=0; j<k; j++){
    libis_rvec_abs_sub_cvec_cscalar(k,a,lambda,lambda0[j]);
    libis_rmin_abs_rvec_index(value,k-j,a+j,&i);
    i+=j;
    if(i!=j){
      if(X!=NULL){ libis_cvec_swap(n,&COL(X,i,LDX),&COL(X,j,LDX)); }
      libis_cswap(lambda[i],lambda[j]);
    }
  }
  value=libis_rmfree(value);
  a=libis_rvec_free(k,a);
}

//EOF
