/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<isys.h>

/**
 @file  chsnbrg.c
 @brief 多倍長精度実数型cmultiによるヘッセンバーグ型行列に関する関数の定義.
 @details cmulti型の関数に関する定義は @ref cmulti.c を参照のこと.
          cmulti型のベクトルの関数に関する定義は @ref cvec.c を参照のこと.
          cmulti型の行列の関数に関する定義は @ref cmat.c を参照のこと.
 */

/**
 @if en
 @brief Reduce A to upper Hessenberg form by similarity transformations.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 chsnbrg_simtr(n, B, LDB, A, LDA);
 @endcode
 @see cmat_get_prec_max(), rallocate_prec(), cvec_allocate_prec(), cmat_copy_cmat(), chouseholder_vec(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 相似変換で A を上ヘッセンベルグ形に変換。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 chsnbrg_simtr(n, B, LDB, A, LDA);
 @endcode
 @see cmat_get_prec_max(), rallocate_prec(), cvec_allocate_prec(), cmat_copy_cmat(), chouseholder_vec(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void chsnbrg_simtr(int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,prec=53;
  rmulti *alpha=NULL;
  cmulti **h=NULL;
  // allocate
  prec=cmat_get_prec_max(n,n,B,LDB);
  alpha=rallocate_prec(prec);
  h=cvec_allocate_prec(n,prec);
  // copy
  cmat_copy_cmat(n,n,B,LDB,A,LDA);
  // compute
  for(i=0; i<n-2; i++){
    // Householder vector
    chouseholder_vec(n,i+1,h,alpha,&COL(B,i,LDB));
    // similarity transformation
    chouseholder_right(n,n,B,LDB,B,LDB,i+1,h,alpha);
    chouseholder_left(n,n,B,LDB,B,LDB,i+1,h,alpha);
    // set lower part as zeros
    cvec_set_zeros(n-2-i,&MAT(B,i+2,i,LDB));
  }
  // done
  alpha=rmfree(alpha);
  h=cvec_free(n,h);
}

/**
 @if en
 @brief Perform the selected Hessenberg reduction step.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] step Input step.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 chsnbrg_simtr_step(n, A, LDA, step);
 @endcode
 @see cmat_get_prec_max(), rallocate_prec(), cvec_allocate_prec(), chouseholder_vec(), chouseholder_right(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 指定段階のヘッセンベルグ化を実行。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] step 入力 step。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 chsnbrg_simtr_step(n, A, LDA, step);
 @endcode
 @see cmat_get_prec_max(), rallocate_prec(), cvec_allocate_prec(), chouseholder_vec(), chouseholder_right(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void chsnbrg_simtr_step(int n, cmulti **A, int LDA, int step)
{
  int prec,i;
  rmulti *alpha=NULL;
  cmulti **h=NULL;
  if(step<=0 || step>(n-2)){ printf("ERROR! Necessary step =< n-2 \n"); LIBIS_FAIL(); }
  // allocate
  prec=cmat_get_prec_max(n,n,A,LDA);
  alpha=rallocate_prec(prec);
  h=cvec_allocate_prec(n,prec);
  // compute
  for(i=0; i<step; i++){
    chouseholder_vec(n,i+1,h,alpha,&COL(A,i,LDA));
    chouseholder_right(n,n,A,LDA,A,LDA,i+1,h,alpha);
    chouseholder_left(n,n,A,LDA,A,LDA,i+1,h,alpha);
  }
  // done
  alpha=rmfree(alpha);
  h=cvec_free(n,h);
}

// EOF
