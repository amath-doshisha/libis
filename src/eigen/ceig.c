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
 @file  ceig.c
 @brief 多倍長精度実数型cmultiによる固有値計算に関する関数の定義.
 @details cmulti型の関数に関する定義は @ref cmulti.c を参照のこと.
          cmulti型のベクトルの関数に関する定義は @ref cvec.c を参照のこと.
          cmulti型の行列の関数に関する定義は @ref cmat.c を参照のこと.
 */

/**
 @if en
 @brief Eigenpair residual F = A X − λ X.
 @param[in] n Dimension n.
 @param[out] F Result storage for F.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @param[in] lambda Input lambda.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 ceig_residual(n, F, A, LDA, x, lambda);
 @endcode
 @see cvec_mul_cvec_cscalar(), cvec_neg_cvec(), cvec_add_lintr()
 @else
 @brief 固有対の残差 F = A X − λ X。
 @param[in] n 寸法 n。
 @param[out] F 結果 F の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @param[in] lambda 入力 lambda。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 ceig_residual(n, F, A, LDA, x, lambda);
 @endcode
 @see cvec_mul_cvec_cscalar(), cvec_neg_cvec(), cvec_add_lintr()
 @endif
 */
void ceig_residual(int n, cmulti **F, cmulti **A, int LDA, cmulti **x, cmulti *lambda)
{
  cvec_mul_cvec_cscalar(n,F,x,lambda);      // F=x*lambda
  cvec_neg_cvec(n,F,F);               // F=-x*lambda
  cvec_add_lintr(n,n,F,A,LDA,x); // F=A*x-lambda*x
}

/**
 @if en
 @brief Compute the maximum norm of each eigenpair residual.
 @param[in] n Dimension n.
 @param[out] E Result storage for E.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] X Input X.
 @param[in] LDX Leading dimension in elements.
 @param[in] lambda Input lambda.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 ceig_residual_norm_max(n, E, A, LDA, X, LDX, lambda);
 @endcode
 @see cvec_allocate_prec(), rvec_get_prec_max(), ceig_residual(), rmax_abs_cvec(), cvec_free()
 @else
 @brief 固有対ごとに残差の最大ノルムを計算。
 @param[in] n 寸法 n。
 @param[out] E 結果 E の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] X 入力 X。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] lambda 入力 lambda。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 ceig_residual_norm_max(n, E, A, LDA, X, LDX, lambda);
 @endcode
 @see cvec_allocate_prec(), rvec_get_prec_max(), ceig_residual(), rmax_abs_cvec(), cvec_free()
 @endif
 */
void ceig_residual_norm_max(int n, rmulti **E, cmulti **A, int LDA, cmulti **X, int LDX, cmulti **lambda)
{
  int j;
  cmulti **F=NULL;
  F=cvec_allocate_prec(n,rvec_get_prec_max(n,E));
  for(j=0; j<n; j++){
    ceig_residual(n,F,A,LDA,&COL(X,j,LDX),lambda[j]);
    rmax_abs_cvec(E[j],n,F);
  }
  F=cvec_free(n,F); // free  
}

/**
 @if en
 @brief Sort eigenvalues and permute the corresponding eigenvector columns.
 @param[in] n Dimension n.
 @param[in] k Input k.
 @param[in,out] lambda Initial data and updated result.
 @param[in,out] X Initial data and updated result.
 @param[in] LDX Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 ceig_sort(n, k, lambda, X, LDX);
 @endcode
 @see ivec_allocate(), cvec_sort(), ivec_reverse(), cvec_reverse(), cmat_cols_swap_index()
 @else
 @brief 固有値を整列し対応する固有ベクトルの列を並べ替え。
 @param[in] n 寸法 n。
 @param[in] k 入力 k。
 @param[in,out] lambda 初期値と更新後の値。
 @param[in,out] X 初期値と更新後の値。
 @param[in] LDX 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 ceig_sort(n, k, lambda, X, LDX);
 @endcode
 @see ivec_allocate(), cvec_sort(), ivec_reverse(), cvec_reverse(), cmat_cols_swap_index()
 @endif
 */
void ceig_sort(int n, int k, cmulti **lambda, cmulti **X, int LDX)
{
  int *index=NULL;
  // allocate
  index=ivec_allocate(k);
  // sort
  cvec_sort(k,lambda,index);
  ivec_reverse(k,index);
  cvec_reverse(k,lambda);
  cmat_cols_swap_index(n,k,X,LDX,index);
  // free
  index=ivec_free(index);
}

/**
 @if en
 @brief Apply the supplied permutation to eigenvalues and eigenvectors.
 @param[in] n Dimension n.
 @param[in] k Input k.
 @param[in,out] lambda Initial data and updated result.
 @param[in,out] X Initial data and updated result.
 @param[in] LDX Leading dimension in elements.
 @param[in] index Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 ceig_sort_index(n, k, lambda, X, LDX, index);
 @endcode
 @see cvec_swap_index(), cmat_cols_swap_index()
 @else
 @brief 指定順に固有値と固有ベクトルを並べ替え。
 @param[in] n 寸法 n。
 @param[in] k 入力 k。
 @param[in,out] lambda 初期値と更新後の値。
 @param[in,out] X 初期値と更新後の値。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] index 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 ceig_sort_index(n, k, lambda, X, LDX, index);
 @endcode
 @see cvec_swap_index(), cmat_cols_swap_index()
 @endif
 */
void ceig_sort_index(int n, int k, cmulti **lambda, cmulti **X, int LDX, const int *index)
{
  cvec_swap_index(k,lambda,index);
  cmat_cols_swap_index(n,k,X,LDX,index);
}

/**
 @if en
 @brief Reorder eigenpairs using distances to columns of X0.
 @param[in] n Dimension n.
 @param[in] k Input k.
 @param[in,out] lambda Initial data and updated result.
 @param[in,out] X Initial data and updated result.
 @param[in] LDX Leading dimension in elements.
 @param[in] X0 Input X0.
 @param[in] LDX0 Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 ceig_sort_vector_guide(n, k, lambda, X, LDX, X0, LDX0);
 @endcode
 @see cmat_get_prec_max(), rallocate_prec(), rvec_allocate_prec(), cmat_cols_max_abs_sub_cvec(), rmin_abs_rvec_index()
 @else
 @brief X0 の列との距離を使って固有対を並べ替え。
 @param[in] n 寸法 n。
 @param[in] k 入力 k。
 @param[in,out] lambda 初期値と更新後の値。
 @param[in,out] X 初期値と更新後の値。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] X0 入力 X0。
 @param[in] LDX0 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 ceig_sort_vector_guide(n, k, lambda, X, LDX, X0, LDX0);
 @endcode
 @see cmat_get_prec_max(), rallocate_prec(), rvec_allocate_prec(), cmat_cols_max_abs_sub_cvec(), rmin_abs_rvec_index()
 @endif
 */
void ceig_sort_vector_guide(int n, int k, cmulti **lambda, cmulti **X, int LDX, cmulti **X0, int LDX0)
{
  int i,j,prec;
  rmulti *value,**a;
  prec=cmat_get_prec_max(n,k,X0,LDX0);
  value=rallocate_prec(prec);
  a=rvec_allocate_prec(k,prec);
  for(j=0; j<k; j++){
    cmat_cols_max_abs_sub_cvec(a,n,k,X,LDX,&COL(X0,j,LDX0));
    rmin_abs_rvec_index(value,k,a,&i);
    if(i!=j){
      cvec_swap(n,&COL(X,i,LDX),&COL(X,j,LDX));
      if(lambda!=NULL){ cswap(lambda[i],lambda[j]); }
    }
  }
  value=rmfree(value);
  a=rvec_free(n,a);
}

/**
 @if en
 @brief Reorder eigenpairs using distances to lambda0.
 @param[in] n Dimension n.
 @param[in] k Input k.
 @param[in,out] lambda Initial data and updated result.
 @param[in,out] X Initial data and updated result.
 @param[in] LDX Leading dimension in elements.
 @param[in] lambda0 Input lambda0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 ceig_sort_value_guide(n, k, lambda, X, LDX, lambda0);
 @endcode
 @see cvec_get_prec_max(), rallocate_prec(), rvec_allocate_prec(), rvec_abs_sub_cvec_cscalar(), rmin_abs_rvec_index()
 @else
 @brief lambda0 との距離を使って固有対を並べ替え。
 @param[in] n 寸法 n。
 @param[in] k 入力 k。
 @param[in,out] lambda 初期値と更新後の値。
 @param[in,out] X 初期値と更新後の値。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] lambda0 入力 lambda0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 ceig_sort_value_guide(n, k, lambda, X, LDX, lambda0);
 @endcode
 @see cvec_get_prec_max(), rallocate_prec(), rvec_allocate_prec(), rvec_abs_sub_cvec_cscalar(), rmin_abs_rvec_index()
 @endif
 */
void ceig_sort_value_guide(int n, int k, cmulti **lambda, cmulti **X, int LDX, cmulti **lambda0)
{
  int i,j,prec;
  rmulti *value,**a;
  prec=cvec_get_prec_max(k,lambda0);
  value=rallocate_prec(prec);
  a=rvec_allocate_prec(k,prec);
  for(j=0; j<k; j++){
    rvec_abs_sub_cvec_cscalar(k,a,lambda,lambda0[j]);
    rmin_abs_rvec_index(value,k,a,&i);
    if(i!=j){
      if(X!=NULL){ cvec_swap(n,&COL(X,i,LDX),&COL(X,j,LDX)); }
      cswap(lambda[i],lambda[j]);
    }
  }
  value=rmfree(value);
  a=rvec_free(n,a);
}

//EOF
