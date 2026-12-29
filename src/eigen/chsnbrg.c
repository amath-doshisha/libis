/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<isys.h>

/**
 @file chsnbrg.c
 @if en
 @brief Reduction to upper Hessenberg form for multiple-precision complex numbers.
 @see @ref cmulti.c, @ref cvec.c, @ref cmat.c, @ref ceig.c
 @else
 @brief 多倍長精度の複素数を用いた上ヘッセンベルグ化。
 @see @ref cmulti.c, @ref cvec.c, @ref cmat.c, @ref ceig.c
 @endif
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
 libis_chsnbrg_simtr(n, B, LDB, A, LDA);
 @endcode
 @see libis_cmat_get_prec_max(), libis_rallocate_prec(), libis_cvec_allocate_prec(), libis_cmat_copy_cmat(), libis_chouseholder_vec(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 相似変換で A を上ヘッセンベルグ形に変換。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_chsnbrg_simtr(n, B, LDB, A, LDA);
 @endcode
 @see libis_cmat_get_prec_max(), libis_rallocate_prec(), libis_cvec_allocate_prec(), libis_cmat_copy_cmat(), libis_chouseholder_vec(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_chsnbrg_simtr(int n, cmulti **B, int LDB, cmulti **A, int LDA)
{
  int i,prec=53;
  rmulti *alpha=NULL;
  cmulti **h=NULL;
  // allocate
  prec=libis_cmat_get_prec_max(n,n,B,LDB);
  alpha=libis_rallocate_prec(prec);
  h=libis_cvec_allocate_prec(n,prec);
  // copy
  libis_cmat_copy_cmat(n,n,B,LDB,A,LDA);
  // compute
  for(i=0; i<n-2; i++){
    // Householder vector
    libis_chouseholder_vec(n,i+1,h,alpha,&COL(B,i,LDB));
    // similarity transformation
    libis_chouseholder_right(n,n,B,LDB,B,LDB,i+1,h,alpha);
    libis_chouseholder_left(n,n,B,LDB,B,LDB,i+1,h,alpha);
    // set lower part as zeros
    libis_cvec_set_zeros(n-2-i,&MAT(B,i+2,i,LDB));
  }
  // done
  alpha=libis_rmfree(alpha);
  h=libis_cvec_free(n,h);
}

/**
 @if en
 @brief Perform the first step columns of Hessenberg reduction without explicitly clearing residual entries.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] step Column count from 1 to n−2.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_chsnbrg_simtr_step(n, A, LDA, step);
 @endcode
 @see libis_cmat_get_prec_max(), libis_rallocate_prec(), libis_cvec_allocate_prec(), libis_chouseholder_vec(), libis_chouseholder_right(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 先頭から step 列のヘッセンベルグ化を実行する。丸め残差は明示的に零にしない。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] step 1 から n−2 までの列数。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_chsnbrg_simtr_step(n, A, LDA, step);
 @endcode
 @see libis_cmat_get_prec_max(), libis_rallocate_prec(), libis_cvec_allocate_prec(), libis_chouseholder_vec(), libis_chouseholder_right(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_chsnbrg_simtr_step(int n, cmulti **A, int LDA, int step)
{
  int prec,i;
  rmulti *alpha=NULL;
  cmulti **h=NULL;
  if(n<3 || step<=0 || step>(n-2)){ printf("ERROR! Expected 1 <= step <= n-2 \n"); LIBIS_FAIL(); }
  // allocate
  prec=libis_cmat_get_prec_max(n,n,A,LDA);
  alpha=libis_rallocate_prec(prec);
  h=libis_cvec_allocate_prec(n,prec);
  // compute
  for(i=0; i<step; i++){
    libis_chouseholder_vec(n,i+1,h,alpha,&COL(A,i,LDA));
    libis_chouseholder_right(n,n,A,LDA,A,LDA,i+1,h,alpha);
    libis_chouseholder_left(n,n,A,LDA,A,LDA,i+1,h,alpha);
  }
  // done
  alpha=libis_rmfree(alpha);
  h=libis_cvec_free(n,h);
}

// EOF
