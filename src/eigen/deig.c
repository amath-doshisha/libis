/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<stdarg.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_dvec.h"
#include"is_dmat.h"
#include"is_deig.h"
#include"mt19937ar.h"


// F=A*X-lambda*X
/**
 @if en
 @brief Eigenpair residual F = A X − λ X.
 @param[in] n Dimension n.
 @param[out] F Result storage for F.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] X Input X.
 @param[in] lambda Input lambda.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 deig_residual(n, F, A, LDA, X, lambda);
 @endcode
 @see dvec_mul_dvec_dscalar(), dvec_add_mul_dmat_dvec()
 @else
 @brief 固有対の残差 F = A X − λ X。
 @param[in] n 寸法 n。
 @param[out] F 結果 F の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] X 入力 X。
 @param[in] lambda 入力 lambda。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 deig_residual(n, F, A, LDA, X, lambda);
 @endcode
 @see dvec_mul_dvec_dscalar(), dvec_add_mul_dmat_dvec()
 @endif
 */
void deig_residual(int n, double *F, double *A, int LDA, double *X, double lambda)
{
  dvec_mul_dvec_dscalar(n,F,X,-lambda); //  F=-lambda*X
  dvec_add_mul_dmat_dvec(n,n,F,A,LDA,X);   // F=A*X-lambda*X
}

// E(k)=max(abs(A*X(:,k)-lambda(k)*X(:,k))), k=1,2,..,n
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 deig_residual_norm_max(n, E, A, LDA, X, LDX, lambda);
 @endcode
 @see dvec_allocate(), deig_residual(), dnorm_max_dvec(), dvec_free()
 @else
 @brief 固有対ごとに残差の最大ノルムを計算。
 @param[in] n 寸法 n。
 @param[out] E 結果 E の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] X 入力 X。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] lambda 入力 lambda。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 deig_residual_norm_max(n, E, A, LDA, X, LDX, lambda);
 @endcode
 @see dvec_allocate(), deig_residual(), dnorm_max_dvec(), dvec_free()
 @endif
 */
void deig_residual_norm_max(int n, double *E, double *A, int LDA, double *X, int LDX, double *lambda)
{
  int j;
  double *F=NULL;
  F=dvec_allocate(n);
  for(j=0; j<n; j++){
    deig_residual(n,F,A,LDA,&COL(X,j,LDX),lambda[j]);
    E[j]=dnorm_max_dvec(n,F);
  }
  F=dvec_free(F);
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Sort eigenvalues and permute the corresponding eigenvector columns.
 @param[in] n Dimension n.
 @param[in] k Input k.
 @param[in,out] lambda Initial data and updated result.
 @param[in,out] X Initial data and updated result.
 @param[in] LDX Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 deig_sort(n, k, lambda, X, LDX);
 @endcode
 @see ivec_allocate(), dmat_allocate(), dvec_sort(), ivec_reverse(), dvec_reverse()
 @else
 @brief 固有値を整列し対応する固有ベクトルの列を並べ替え。
 @param[in] n 寸法 n。
 @param[in] k 入力 k。
 @param[in,out] lambda 初期値と更新後の値。
 @param[in,out] X 初期値と更新後の値。
 @param[in] LDX 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 deig_sort(n, k, lambda, X, LDX);
 @endcode
 @see ivec_allocate(), dmat_allocate(), dvec_sort(), ivec_reverse(), dvec_reverse()
 @endif
 */
void deig_sort(int n, int k, double *lambda, double *X, int LDX)
{
  int LDY,*index=NULL;
  double *Y=NULL;
  // allocate
  index=ivec_allocate(k);
  LDY=n; Y=dmat_allocate(LDY,k);
  // sort
  dvec_sort(k,lambda,index);
  ivec_reverse(k,index);
  dvec_reverse(k,lambda);
  dmat_copy_col_index(n,k,Y,LDY,X,LDX,index);
  dmat_copy(n,k,X,LDX,Y,LDY);
  // free
  index=ivec_free(index);
  Y=dmat_free(Y);
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Apply the supplied permutation to eigenvalues and eigenvectors.
 @param[in] n Dimension n.
 @param[in] k Input k.
 @param[in,out] lambda Initial data and updated result.
 @param[in,out] X Initial data and updated result.
 @param[in] LDX Leading dimension in elements.
 @param[in] index Valid zero-based indices.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 deig_sort_index(n, k, lambda, X, LDX, index);
 @endcode
 @see dvec_swap_index(), dmat_swap_index()
 @else
 @brief 指定順に固有値と固有ベクトルを並べ替え。
 @param[in] n 寸法 n。
 @param[in] k 入力 k。
 @param[in,out] lambda 初期値と更新後の値。
 @param[in,out] X 初期値と更新後の値。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] index 範囲内の 0 始まりの添字。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 deig_sort_index(n, k, lambda, X, LDX, index);
 @endcode
 @see dvec_swap_index(), dmat_swap_index()
 @endif
 */
void deig_sort_index(int n, int k, double *lambda, double *X, int LDX, int *index)
{
  dvec_swap_index(k,lambda,index);
  dmat_swap_index(n,k,X,LDX,index);
}

////////////////////////////////////////////////////////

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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 deig_sort_vector_guide(n, k, lambda, X, LDX, X0, LDX0);
 @endcode
 @see dvec_allocate(), dmat_dist_norm_max(), dmin_abs_dvec_index(), dvec_swap(), dvec_swap_at()
 @else
 @brief X0 の列との距離を使って固有対を並べ替え。
 @param[in] n 寸法 n。
 @param[in] k 入力 k。
 @param[in,out] lambda 初期値と更新後の値。
 @param[in,out] X 初期値と更新後の値。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] X0 入力 X0。
 @param[in] LDX0 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 deig_sort_vector_guide(n, k, lambda, X, LDX, X0, LDX0);
 @endcode
 @see dvec_allocate(), dmat_dist_norm_max(), dmin_abs_dvec_index(), dvec_swap(), dvec_swap_at()
 @endif
 */
void deig_sort_vector_guide(int n, int k, double *lambda, double *X, int LDX, double *X0, int LDX0)
{
  int i,j;
  double *a;
  a=dvec_allocate(k);
  for(j=0; j<k; j++){
    dmat_dist_norm_max(a,n,k,X,LDX,&COL(X0,j,LDX0));
    dmin_abs_dvec_index(k,a,&i);
    if(i!=j){
      dvec_swap(n,&COL(X,i,LDX),&COL(X,j,LDX));
      dvec_swap_at(lambda,i,j);
    }
  }
  a=dvec_free(a);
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 deig_sort_value_guide(n, k, lambda, X, LDX, lambda0);
 @endcode
 @see dvec_allocate(), dvec_abs_sub_dvec_dscalar(), dmin_abs_dvec_index(), dvec_swap(), dvec_swap_at()
 @else
 @brief lambda0 との距離を使って固有対を並べ替え。
 @param[in] n 寸法 n。
 @param[in] k 入力 k。
 @param[in,out] lambda 初期値と更新後の値。
 @param[in,out] X 初期値と更新後の値。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] lambda0 入力 lambda0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 deig_sort_value_guide(n, k, lambda, X, LDX, lambda0);
 @endcode
 @see dvec_allocate(), dvec_abs_sub_dvec_dscalar(), dmin_abs_dvec_index(), dvec_swap(), dvec_swap_at()
 @endif
 */
void deig_sort_value_guide(int n, int k, double *lambda, double *X, int LDX, double *lambda0)
{
  int i,j;
  double *a;
  a=dvec_allocate(k);
  for(j=0; j<k; j++){
    dvec_abs_sub_dvec_dscalar(k,a,lambda,lambda0[j]);
    dmin_abs_dvec_index(k,a,&i);
    if(i!=j){
      dvec_swap(n,&COL(X,i,LDX),&COL(X,j,LDX));
      dvec_swap_at(lambda,i,j);
    }
  }
  a=dvec_free(a);
}



// EOF
