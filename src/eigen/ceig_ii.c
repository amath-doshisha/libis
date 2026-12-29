/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<isys.h>

/**
 @file  ceig_ii.c
 @brief 多倍長精度実数型cmultiにおける逆反復法を用いて固有値ベクトルを計算.
 @details cmulti型の関数に関する定義は @ref cmulti.c を参照のこと.
          cmulti型のベクトルの関数に関する定義は @ref cvec.c を参照のこと.
          cmulti型の行列の関数に関する定義は @ref cmat.c を参照のこと.
          cmulti型の固有値問題に関する定義は @ref ceig.c を参照のこと.
 */

/** @name 逆反復法に関する関数 */
/** @{ */

#define NAME_CEIGII       "ceig_ii"
#define NAME_CEIGII_1PAIR "ceig_ii_1pair"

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
 ceig_ii(n, X, LDX, A, LDA, lambda, debug);
 @endcode
 @see ceig_ii_1pair()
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
 ceig_ii(n, X, LDX, A, LDA, lambda, debug);
 @endcode
 @see ceig_ii_1pair()
 @endif
 */
void ceig_ii(int n, cmulti **X, int LDX, cmulti **A, int LDA, cmulti **lambda, int debug)
{
  int i;
  for(i=0; i<n; i++){
    if(debug>=1){ printf("[%s] %04d/%04d\n",NAME_CEIGII,i,n); }
    ceig_ii_1pair(n,&COL(X,i,LDX),A,LDA,lambda[i],debug-1);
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
 ceig_ii_1pair(n, x, A, LDA, lambda, debug);
 @endcode
 @see ivec_allocate(), cvec_get_prec_max(), cmat_allocate_prec(), cmat_diag_sub_c(), rmepsilon()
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
 ceig_ii_1pair(n, x, A, LDA, lambda, debug);
 @endcode
 @see ivec_allocate(), cvec_get_prec_max(), cmat_allocate_prec(), cmat_diag_sub_c(), rmepsilon()
 @endif
 */
void ceig_ii_1pair(int n, cmulti **x, cmulti **A, int LDA, cmulti *lambda, int debug)
{
  int prec=53,*p=NULL,info,i;
  cmulti **B=NULL;
  rmulti *eps=NULL;
  // allocate
  p=ivec_allocate(n);
  prec=cvec_get_prec_max(n,x);
  B=cmat_allocate_prec(n,n,prec);
  // LU decomposition
  info=1; i=0;
  while(info){
    // B=A-diag(lambda)
    cmat_diag_sub_c(n,n,B,n,A,LDA,lambda);
    // B=B+diag(i*eps)
    eps=rmepsilon(prec);
    rmul_rd(eps,eps,i);
    cmat_diag_add_r(n,n,B,n,B,n,eps);
    eps=rmfree(eps);
    // B=L*U
    csolve_lu_decomp(n,B,n,p,&info);
    // next
    if(debug>=1){ printf("[%s] LU: step=%02d\n",NAME_CEIGII_1PAIR,i); }
    i++;
  };
  // compute
  cvec_set_rand(n,x,2,-1);
  cvec_normalize_sgn_cvec(n,x,x);
  for(i=0; i<2; i++){
    csolve_lu_backsubs(n,1,x,n,B,n,p);
    cvec_normalize_sgn_cvec(n,x,x);
    if(debug>=1){ printf("[%s] II: step=%02d\n",NAME_CEIGII_1PAIR,i); }
  }
  // done
  p=ivec_free(p);
  B=cmat_free(n,n,B);
}

/** @} */


//EOF
