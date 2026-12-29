/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<isys.h>

/**
 @file ceig_ii.c
 @if en
 @brief Inverse iteration for eigenvectors for multiple-precision complex numbers.
 @see @ref cmulti.c, @ref cvec.c, @ref cmat.c, @ref ceig.c
 @else
 @brief 多倍長精度の複素数を用いた逆反復法による固有ベクトルの計算。
 @see @ref cmulti.c, @ref cvec.c, @ref cmat.c, @ref ceig.c
 @endif
 */

/** @name 逆反復法に関する関数 */
/** @{ */

#define NAME_CEIGII       "libis_ceig_ii"
#define NAME_CEIGII_1PAIR "libis_ceig_ii_1pair"

/**
 @if en
 @brief Use inverse iteration to compute eigenvectors for supplied shifts.
 @param[in] n Dimension n.
 @param[out] X n by n matrix. Each column starts from a random vector. Failed factorizations produce NaN columns.
 @param[in] LDX Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] lambda Input lambda.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_ceig_ii(n, X, LDX, A, LDA, lambda, debug);
 @endcode
 @see libis_ceig_ii_1pair()
 @else
 @brief 指定シフトに対して逆反復で固有ベクトルを計算。
 @param[in] n 寸法 n。
 @param[out] X n 行 n 列の行列。各列は乱数ベクトルから開始し、分解に失敗した列は NaN とする。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] lambda 入力 lambda。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_ceig_ii(n, X, LDX, A, LDA, lambda, debug);
 @endcode
 @see libis_ceig_ii_1pair()
 @endif
 */
void libis_ceig_ii(int n, cmulti **X, int LDX, cmulti **A, int LDA, cmulti **lambda, int debug)
{
  int i;
  for(i=0; i<n; i++){
    if(debug>=1){ printf("[%s] %04d/%04d\n",NAME_CEIGII,i,n); }
    libis_ceig_ii_1pair(n,&COL(X,i,LDX),A,LDA,lambda[i],debug>0 ? debug-1 : 0);
  }
}


/**
 @if en
 @brief Apply inverse iteration at lambda. If all n+1 shifts fail, set x to NaN.
 @param[in] n Dimension n.
 @param[out] x Length n. Start from a random vector and perform two normalized inverse iterations after successful factorization.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] lambda Input lambda.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_ceig_ii_1pair(n, x, A, LDA, lambda, debug);
 @endcode
 @see libis_ivec_allocate(), libis_cvec_get_prec_max(), libis_cmat_allocate_prec(), libis_cmat_diag_sub_c(), libis_rmepsilon()
 @else
 @brief lambda をシフトとして逆反復。n+1 通りのシフトが全て失敗した場合は x を NaN にする。
 @param[in] n 寸法 n。
 @param[out] x 長さ n。分解成功時は乱数ベクトルから正規化付き逆反復を 2 回行う。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] lambda 入力 lambda。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_ceig_ii_1pair(n, x, A, LDA, lambda, debug);
 @endcode
 @see libis_ivec_allocate(), libis_cvec_get_prec_max(), libis_cmat_allocate_prec(), libis_cmat_diag_sub_c(), libis_rmepsilon()
 @endif
 */
void libis_ceig_ii_1pair(int n, cmulti **x, cmulti **A, int LDA, cmulti *lambda, int debug)
{
  int prec=53,*p=NULL,info,i;
  cmulti **B=NULL;
  rmulti *eps=NULL;
  // allocate
  p=libis_ivec_allocate(n);
  prec=libis_cvec_get_prec_max(n,x);
  B=libis_cmat_allocate_prec(n,n,prec);
  // LU decomposition
  info=1; i=0;
  while(info && i<=n){
    // B=A-diag(lambda)
    libis_cmat_diag_sub_c(n,n,B,n,A,LDA,lambda);
    // B=B+diag(i*eps)
    eps=libis_rmepsilon(prec);
    libis_rmul_rd(eps,eps,i);
    libis_cmat_diag_add_r(n,n,B,n,B,n,eps);
    eps=libis_rmfree(eps);
    // B=L*U
    libis_csolve_lu_decomp(n,B,n,p,&info);
    // next
    if(debug>=1){ printf("[%s] LU: step=%02d\n",NAME_CEIGII_1PAIR,i); }
    i++;
  };
  // compute
  if(info){
    libis_cvec_set_nan(n,x);
    libis_ivec_free(p);
    libis_cmat_free(n,n,B);
    return;
  }
  libis_cvec_set_rand(n,x,2,-1);
  libis_cvec_normalize_sgn_cvec(n,x,x);
  for(i=0; i<2; i++){
    libis_csolve_lu_backsubs(n,1,x,n,B,n,p);
    libis_cvec_normalize_sgn_cvec(n,x,x);
    if(debug>=1){ printf("[%s] II: step=%02d\n",NAME_CEIGII_1PAIR,i); }
  }
  // done
  p=libis_ivec_free(p);
  B=libis_cmat_free(n,n,B);
}

/** @} */


//EOF
