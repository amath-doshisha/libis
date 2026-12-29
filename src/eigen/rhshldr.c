/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_rmulti.h"
#include"is_ivec.h"
#include"is_rvec.h"
#include"is_rmat.h"
#include"is_rhshldr.h"

/**
 @file rhshldr.c
 @if en
 @brief Householder transformations for multiple-precision real numbers.
 @see @ref rmulti.c, @ref rvec.c, @ref rmat.c, @ref reig.c
 @else
 @brief 多倍長精度の実数を用いたハウスホルダー変換。
 @see @ref rmulti.c, @ref rvec.c, @ref rmat.c, @ref reig.c
 @endif
 */

/**
 @if en
 @brief Construct the reflector vector and coefficient from index k onward.
 @param[in] n Dimension n.
 @param[in] k First active index, from 0 to n−1.
 @param[out] h Reflector vector of length n with k leading zeros.
 @param[out] alpha Result storage for alpha.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @details The reflector acts on the tail starting at k. Its matrix is I − α h hᴴ.
 @code{.c}
 libis_rhouseholder_vec(n, k, h, alpha, x);
 @endcode
 @see libis_rget_prec(), libis_rvec_get_prec_max(), libis_rallocate_prec(), libis_rsum_pow2_abs_rvec(), libis_rmul_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 添字 k 以降の反射ベクトルと係数を構成。
 @param[in] n 寸法 n。
 @param[in] k 対象の先頭添字（0 から n−1）。
 @param[out] h 先頭 k 要素が零の長さ n の反射ベクトル。
 @param[out] alpha 結果 alpha の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @details 反射は添字 k 以降に作用し、行列は I − α h hᴴ。
 @code{.c}
 libis_rhouseholder_vec(n, k, h, alpha, x);
 @endcode
 @see libis_rget_prec(), libis_rvec_get_prec_max(), libis_rallocate_prec(), libis_rsum_pow2_abs_rvec(), libis_rmul_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_rhouseholder_vec(int n, int k, rmulti **h, rmulti *alpha, rmulti **x)
{
  int p0,p1,prec;
  rmulti *eta=NULL,*zeta=NULL,*xi=NULL,*axk=NULL;
  // allocate
  p0=libis_rget_prec(alpha);
  p1=libis_rvec_get_prec_max(n,h);
  prec=MAX2(p0,p1);
  eta=libis_rallocate_prec(prec);
  zeta=libis_rallocate_prec(prec);
  xi=libis_rallocate_prec(prec);
  axk=libis_rallocate_prec(prec);
  //----------- norm
  libis_rsum_pow2_abs_rvec(xi,n-k-1,&x[k+1]);    // xi=sum(abs(x((k+1):end)).^2);
  libis_rmul_rr(axk,x[k],x[k]);                // axk=|x[k]|^2
  libis_radd_rr(eta,axk,xi);                   // eta=|x[k]|^2+...
  libis_rsqrt_r(axk,axk);                     // axk=|x[k]|
  libis_rsqrt_r(eta,eta);                     // eta=sqrt(|x[k]|^2+...)
  if(libis_eq_rd(eta,0)){libis_rsub_rr(xi,eta,axk);} // xi=eta-|x(k)|
  else{                               // xi=xi/(|x(k)|+eta)
    libis_radd_rr(zeta,axk,eta);
    libis_rdiv_rr(xi,xi,zeta);
  }
  //----------- h
  libis_rvec_set_zeros(k,h);
  libis_rvec_copy_rvec(n-k-1,&h[k+1],&x[k+1]);     // h((k+1):end)=x((k+1):end);
  if(libis_ris_zero(x[k])){
    libis_rset_r(h[k],xi); libis_rneg_r(h[k],h[k]);    // h[k]=-xi
  }else{
    libis_rdiv_rr(zeta,xi,axk); libis_rneg_r(zeta,zeta); // zeta=-xi/axk;
    libis_rmul_rr(h[k],x[k],zeta);               // h[k]=zeta*x[k];
  }
  //----------- alpha
  if(libis_eq_rd(xi,0) || libis_eq_rd(eta,0)){
    libis_rset_d(alpha,0);
  }else{
    libis_rmul_rr(alpha,xi,eta);                 // alpha=1/(xi*eta)
    libis_rinv_r(alpha,alpha);
  }
  // free
  eta=libis_rmfree(eta);
  zeta=libis_rmfree(zeta);
  xi=libis_rmfree(xi);
  axk=libis_rmfree(axk);
}

/**
 @if en
 @brief Apply the reflector from the right, preserving the first k columns.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Number of leading entries to skip, from 0 to n.
 @param[in] h Reflector vector of length n.
 @param[in] alpha Input alpha.
 @details Use valid dimensions and indices. B may be A if their strides agree. Otherwise keep them separate. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rhouseholder_right(m, n, B, LDB, A, LDA, k, h, alpha);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_rvec_mul_rmat_rvec(), libis_rneg_r(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 右から反射を適用し、先頭 k 列はそのまま出力する。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 先頭から除外する成分数（0 から n）。
 @param[in] h 長さ n の反射ベクトル。
 @param[in] alpha 入力 alpha。
 @details 有効な寸法と添字を使い、列間隔が等しければ B と A は同一領域でもよい。それ以外は分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rhouseholder_right(m, n, B, LDB, A, LDA, k, h, alpha);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_rvec_mul_rmat_rvec(), libis_rneg_r(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_rhouseholder_right(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, int k, rmulti **h, rmulti *alpha)
{
  int prec;
  rmulti *a=NULL,**p=NULL;
  // allocate
  if(B!=A && k>0) libis_rmat_copy_rmat(m,k,B,LDB,A,LDA);
  if(k==n) return;
  prec=libis_rmat_get_prec_max(m,n,B,LDB);
  a=libis_rallocate_prec(prec);
  p=libis_rvec_allocate_prec(m,prec);
  // p=A*h
  libis_rvec_mul_rmat_rvec(m,n-k,p,&COL(A,k,LDA),LDA,&h[k]);
  // B=A*H=A-alpha*(A*h)*h'=A-alpha*p*h'
  libis_rneg_r(a,alpha);
  libis_rmat_rank1op(m,n-k,&COL(B,k,LDB),LDB,&COL(A,k,LDA),LDA,a,p,&h[k]);
  // done
  a=libis_rmfree(a);
  p=libis_rvec_free(m,p);
}

/**
 @if en
 @brief Apply the reflector from the left, preserving the first k rows.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Number of leading entries to skip, from 0 to m.
 @param[in] h Reflector vector of length m.
 @param[in] alpha Input alpha.
 @details Use valid dimensions and indices. B may be A if their strides agree. Otherwise keep them separate. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rhouseholder_left(m, n, B, LDB, A, LDA, k, h, alpha);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_rvec_mul_rmat_t_rvec(), libis_rneg_r(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 左から反射を適用し、先頭 k 行はそのまま出力する。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 先頭から除外する成分数（0 から m）。
 @param[in] h 長さ m の反射ベクトル。
 @param[in] alpha 入力 alpha。
 @details 有効な寸法と添字を使い、列間隔が等しければ B と A は同一領域でもよい。それ以外は分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rhouseholder_left(m, n, B, LDB, A, LDA, k, h, alpha);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_rvec_mul_rmat_t_rvec(), libis_rneg_r(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_rhouseholder_left(int m, int n, rmulti **B, int LDB, rmulti **A, int LDA, int k, rmulti **h, rmulti *alpha)
{
  int prec;
  rmulti *a=NULL,**p=NULL;
  // allocate
  if(B!=A && k>0) libis_rmat_copy_rmat(k,n,B,LDB,A,LDA);
  if(k==m) return;
  prec=libis_rmat_get_prec_max(m,n,B,LDB);
  a=libis_rallocate_prec(prec);
  p=libis_rvec_allocate_prec(n,prec);
  // p=A'*h
  libis_rvec_mul_rmat_t_rvec(m-k,n,p,&MAT(A,k,0,LDA),LDA,&h[k]);
  // B=H*A=A-alpha*h*(A'*h)'=A-alpha*h*p'
  libis_rneg_r(a,alpha);
  libis_rmat_rank1op(m-k,n,&MAT(B,k,0,LDB),LDB,&MAT(A,k,0,LDA),LDA,a,&h[k],p);
  // done
  a=libis_rmfree(a);
  p=libis_rvec_free(n,p);
}

/**
 @if en
 @brief Apply earlier reflectors before constructing the next one.
 @param[in] n Dimension n.
 @param[in] k0 First active index of the first stored reflector.
 @param[in] nH Number of stored reflectors, with k0 + nH at most n.
 @param[in] k First active index, from 0 to n−1.
 @param[out] h Reflector vector of length n with k leading zeros.
 @param[out] alpha Result storage for alpha.
 @param[in] H Input H.
 @param[in] LDH Leading dimension in elements.
 @param[in] Alpha Input Alpha.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_rhouseholder(n, k0, nH, k, h, alpha, H, LDH, Alpha, x);
 @endcode
 @see libis_rget_prec(), libis_rvec_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_rvec_copy_rvec(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 先行する反射を適用して次の反射を生成。
 @param[in] n 寸法 n。
 @param[in] k0 最初の格納済み反射が作用する先頭添字。
 @param[in] nH 格納済みの反射数。k0 + nH は n 以下。
 @param[in] k 対象の先頭添字（0 から n−1）。
 @param[out] h 先頭 k 要素が零の長さ n の反射ベクトル。
 @param[out] alpha 結果 alpha の格納先。
 @param[in] H 入力 H。
 @param[in] LDH 格納寸法（要素単位）。
 @param[in] Alpha 入力 Alpha。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rhouseholder(n, k0, nH, k, h, alpha, H, LDH, Alpha, x);
 @endcode
 @see libis_rget_prec(), libis_rvec_get_prec_max(), libis_rallocate_prec(), libis_rvec_allocate_prec(), libis_rvec_copy_rvec(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_rhouseholder(int n, int k0, int nH, int k, rmulti **h, rmulti *alpha, rmulti **H, int LDH, rmulti **Alpha, rmulti **x)
{
  int j,l,p0,p1,prec;
  rmulti *value=NULL,**R=NULL; 
  // allocate
  p0=libis_rget_prec(alpha);
  p1=libis_rvec_get_prec_max(n,h);
  prec=MAX2(p0,p1);
  value=libis_rallocate_prec(prec);
  R=libis_rvec_allocate_prec(n,prec);
  libis_rvec_copy_rvec(n,R,x);
  // R=(I-alpha*h*h')*R=R-alpha*h*(h'*R)    
  for(j=0; j<nH; j++){
    // R=R-alpha[j]*(H(:,j)'*R)*H(:,j)
    l=k0+j;
    libis_rinnprod_rvec_rvec(value,n-l,&MAT(H,l,j,LDH),&R[l]);
    libis_rmul_rr(value,value,Alpha[j]);
    libis_rvec_sub_mul_rvec_rscalar(n-l,&R[l],&MAT(H,l,j,LDH),value);
  }
  libis_rhouseholder_vec(n,k,h,alpha,R);
  // free
  value=libis_rmfree(value);
  R=libis_rvec_free(n,R);
}


//EOF
