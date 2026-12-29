/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<isys.h>

/**
 @file rhsnbrg.c
 @if en
 @brief Reduction to upper Hessenberg form for multiple-precision real numbers.
 @see @ref rmulti.c, @ref rvec.c, @ref rmat.c, @ref reig.c
 @else
 @brief 多倍長精度の実数を用いた上ヘッセンベルグ化。
 @see @ref rmulti.c, @ref rvec.c, @ref rmat.c, @ref reig.c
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
 libis_rhsnbrg_simtr(n, B, LDB, A, LDA);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_rmat_copy_rmat(), libis_rhouseholder_vec(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 相似変換で A を上ヘッセンベルグ形に変換。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rhsnbrg_simtr(n, B, LDB, A, LDA);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_rmat_copy_rmat(), libis_rhouseholder_vec(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_rhsnbrg_simtr(int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,prec=53;
  rmulti *alpha=NULL,**h=NULL;
  // allocate
  prec=libis_rmat_get_prec_max(n,n,B,LDB);
  alpha=libis_rallocate_prec(prec);
  h=libis_rvec_allocate_prec(n,prec);
  // copy
  libis_rmat_copy_rmat(n,n,B,LDB,A,LDA);
  // compute
  for(i=0; i<n-2; i++){
    // Householder vector
    libis_rhouseholder_vec(n,i+1,h,alpha,&COL(B,i,LDB));
    // similarity transformation
    libis_rhouseholder_right(n,n,B,LDB,B,LDB,i+1,h,alpha);
    libis_rhouseholder_left(n,n,B,LDB,B,LDB,i+1,h,alpha);
    // set lower part as zeros
    libis_rvec_set_zeros(n-2-i,&MAT(B,i+2,i,LDB));
  }
  // done
  alpha=libis_rmfree(alpha);
  h=libis_rvec_free(n,h);
}



//EOF
