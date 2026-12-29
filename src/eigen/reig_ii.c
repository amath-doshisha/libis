/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<isys.h>

/**
 @file  reig_ii.c
 @brief 多倍長精度実数型rmultiにおける逆反復法を用いて固有値ベクトルを計算.
 @details rmulti型の関数に関する定義は @ref rmulti.c を参照のこと.
          rmulti型のベクトルの関数に関する定義は @ref rvec.c を参照のこと.
          rmulti型の行列の関数に関する定義は @ref rmat.c を参照のこと.
          rmulti型の固有値問題に関する定義は @ref reig.c を参照のこと.
 */

/** @name 逆反復法に関する関数 */
/** @{ */

#define NAME_REIGII       "reig_ii"
#define NAME_REIGII_1PAIR "reig_ii_1pair"

/**
 @if en
 @brief Use inverse iteration to compute eigenvectors for supplied shifts.
 @param[in] n Dimension n.
 @param[in,out] X Initial data and updated result.
 @param[in] LDX Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] lambda Input lambda.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_ii(n, X, LDX, A, LDA, lambda, debug);
 @endcode
 @see reig_ii_1pair()
 @else
 @brief 指定シフトに対して逆反復で固有ベクトルを計算。
 @param[in] n 寸法 n。
 @param[in,out] X 初期値と更新後の値。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] lambda 入力 lambda。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_ii(n, X, LDX, A, LDA, lambda, debug);
 @endcode
 @see reig_ii_1pair()
 @endif
 */
void reig_ii(int n, rmulti **X, int LDX, rmulti **A, int LDA, rmulti **lambda, int debug)
{
  int i;
  for(i=0; i<n; i++){
    if(debug>=1){ printf("[%s] %04d/%04d\n",NAME_REIGII,i,n); }
    reig_ii_1pair(n,&COL(X,i,LDX),A,LDA,lambda[i],debug-1);
  }
}


/**
 @if en
 @brief Apply inverse iteration at lambda.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] lambda Input lambda.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_ii_1pair(n, x, A, LDA, lambda, debug);
 @endcode
 @see ivec_allocate(), rvec_get_prec_max(), rmat_allocate_prec(), rmat_diag_sub_r(), rmepsilon()
 @else
 @brief lambda をシフトとして逆反復。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] lambda 入力 lambda。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_ii_1pair(n, x, A, LDA, lambda, debug);
 @endcode
 @see ivec_allocate(), rvec_get_prec_max(), rmat_allocate_prec(), rmat_diag_sub_r(), rmepsilon()
 @endif
 */
void reig_ii_1pair(int n, rmulti **x, rmulti **A, int LDA, rmulti *lambda, int debug)
{
  int prec=53,*p=NULL,info,i;
  rmulti **B=NULL,*eps=NULL;
  // allocate
  p=ivec_allocate(n);
  prec=rvec_get_prec_max(n,x);
  B=rmat_allocate_prec(n,n,prec);
  // LU decomposition
  info=1; i=0;
  while(info){
    // B=A-diag(lambda)
    rmat_diag_sub_r(n,n,B,n,A,LDA,lambda);
    // B=B+diag(i*eps)
    eps=rmepsilon(prec);
    rmul_rd(eps,eps,i);
    rmat_diag_add_r(n,n,B,n,B,n,eps);
    eps=rmfree(eps);
    // B=L*U
    rsolve_lu_decomp(n,B,n,p,&info);
    // next
    if(debug>=1){ printf("[%s] LU: step=%02d\n",NAME_REIGII_1PAIR,i); }
    i++;
  }
  // compute
  rvec_set_rand(n,x,2,-1);
  rvec_normalize_sgn_rvec(n,x,x);
  for(i=0; i<2; i++){
    rsolve_lu_backsubs(n,1,x,n,B,n,p);
    rvec_normalize_sgn_rvec(n,x,x);
    if(debug>=1){ printf("[%s] II: step=%02d\n",NAME_REIGII_1PAIR,i); }
  }
  // done
  p=ivec_free(p);
  B=rmat_free(n,n,B);
}

/** @} */


//EOF
