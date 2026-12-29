/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<isys.h>

/**
 @file  rhsnbrg.c
 @brief 多倍長精度実数型rmultiによるヘッセンバーグ型行列に関する関数の定義.
 @details rmulti型の関数に関する定義は @ref rmulti.c を参照のこと.
          rmulti型のベクトルの関数に関する定義は @ref rvec.c を参照のこと.
          rmulti型の行列の関数に関する定義は @ref rmat.c を参照のこと.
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
 rhsnbrg_simtr(n, B, LDB, A, LDA);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), rvec_allocate_prec(), rmat_copy_rmat(), rhouseholder_vec(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 相似変換で A を上ヘッセンベルグ形に変換。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 rhsnbrg_simtr(n, B, LDB, A, LDA);
 @endcode
 @see rmat_get_prec_max(), rallocate_prec(), rvec_allocate_prec(), rmat_copy_rmat(), rhouseholder_vec(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void rhsnbrg_simtr(int n, rmulti **B, int LDB, rmulti **A, int LDA)
{
  int i,prec=53;
  rmulti *alpha=NULL,**h=NULL;
  // allocate
  prec=rmat_get_prec_max(n,n,B,LDB);
  alpha=rallocate_prec(prec);
  h=rvec_allocate_prec(n,prec);
  // copy
  rmat_copy_rmat(n,n,B,LDB,A,LDA);
  // compute
  for(i=0; i<n-2; i++){
    // Householder vector
    rhouseholder_vec(n,i+1,h,alpha,&COL(B,i,LDB));
    // similarity transformation
    rhouseholder_right(n,n,B,LDB,B,LDB,i+1,h,alpha);
    rhouseholder_left(n,n,B,LDB,B,LDB,i+1,h,alpha);
    // set lower part as zeros
    rvec_set_zeros(n-2-i,&MAT(B,i+2,i,LDB));
  }
  // done
  alpha=rmfree(alpha);
  h=rvec_free(n,h);
}



//EOF
