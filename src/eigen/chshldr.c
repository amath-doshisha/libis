/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_rmulti.h"
#include"is_ivec.h"
#include"is_cvec.h"
#include"is_cmat.h"
#include"is_chshldr.h"

/**
 @file  chshldr.c
 @brief 多倍長精度実数型cmultiによるハウスホルダー変換に関する関数の定義.
 @details cmulti型の関数に関する定義は @ref cmulti.c を参照のこと.
          cmulti型のベクトルの関数に関する定義は @ref cvec.c を参照のこと.
          cmulti型の行列の関数に関する定義は @ref cmat.c を参照のこと.
 */

/**
 @if en
 @brief Construct the reflector vector and coefficient from index k onward.
 @param[in] n Dimension n.
 @param[in] k Input k.
 @param[out] h Result storage for h.
 @param[out] alpha Result storage for alpha.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @details The reflector acts on the tail starting at k. Its matrix is I − α h hᴴ.
 @code{.c}
 chouseholder_vec(n, k, h, alpha, x);
 @endcode
 @see rget_prec(), cvec_get_prec_max(), rallocate_prec(), rsum_pow2_abs_cvec(), rabs2_c(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 添字 k 以降の反射ベクトルと係数を構成。
 @param[in] n 寸法 n。
 @param[in] k 入力 k。
 @param[out] h 結果 h の格納先。
 @param[out] alpha 結果 alpha の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @details 反射は添字 k 以降に作用し、行列は I − α h hᴴ。
 @code{.c}
 chouseholder_vec(n, k, h, alpha, x);
 @endcode
 @see rget_prec(), cvec_get_prec_max(), rallocate_prec(), rsum_pow2_abs_cvec(), rabs2_c(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void chouseholder_vec(int n, int k, cmulti **h, rmulti *alpha, cmulti **x)
{
  int p0,p1,prec;
  rmulti *eta=NULL,*zeta=NULL,*xi=NULL,*axk=NULL;
  // allocate
  p0=rget_prec(alpha);
  p1=cvec_get_prec_max(n,h);
  prec=MAX2(p0,p1);
  eta=rallocate_prec(prec);
  zeta=rallocate_prec(prec);
  xi=rallocate_prec(prec);
  axk=rallocate_prec(prec);
  //----------- norm
  rsum_pow2_abs_cvec(xi,n-k-1,&x[k+1]);     // xi=sum(abs(x((k+1):end)).^2);
  rabs2_c(axk,x[k]);                     // axk=|x[k]|^2
  radd_rr(eta,axk,xi);                    // eta=|x[k]|^2+...
  rsqrt_r(axk,axk);                      // axk=|x[k]|
  rsqrt_r(eta,eta);                      // eta=sqrt(|x[k]|^2+...)
  if(eq_rd(eta,0)){rsub_rr(xi,eta,axk);}  // xi=eta-|x(k)|
  else{                                // xi=xi/(|x(k)|+eta)
    radd_rr(zeta,axk,eta);
    rdiv_rr(xi,xi,zeta);
  }
  //----------- h
  cvec_set_zeros(k,h);
  cvec_copy_cvec(n-k-1,&h[k+1],&x[k+1]);      // h((k+1):end)=x((k+1):end);
  if(cis_zero(x[k])){
    cset_r(h[k],xi); cneg_c(h[k],h[k]);        //h[k]=-xi
  }else{
    rdiv_rr(zeta,xi,axk); rneg_r(zeta,zeta);    // zeta=-xi/axk;
    cmul_cr(h[k],x[k],zeta);                // h[k]=zeta*x[k];
  }
  //----------- alpha
  if(eq_rd(xi,0) || eq_rd(eta,0)){
    rset_d(alpha,0);
  }else{
    rmul_rr(alpha,xi,eta);                  // alpha=1/(xi*eta)
    rinv_r(alpha,alpha);
  }
  // free
  eta=rmfree(eta);
  zeta=rmfree(zeta);
  xi=rmfree(xi);
  axk=rmfree(axk);
}

/**
 @if en
 @brief Apply the reflector on the right, A (I − α h hᴴ).
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @param[in] h Input h.
 @param[in] alpha Input alpha.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 chouseholder_right(m, n, B, LDB, A, LDA, k, h, alpha);
 @endcode
 @see cmat_get_prec_max(), callocate_prec(), cvec_allocate_prec(), cvec_mul_cmat_cvec(), cset_r(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 右から反射を適用 A (I − α h hᴴ)。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] h 入力 h。
 @param[in] alpha 入力 alpha。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 chouseholder_right(m, n, B, LDB, A, LDA, k, h, alpha);
 @endcode
 @see cmat_get_prec_max(), callocate_prec(), cvec_allocate_prec(), cvec_mul_cmat_cvec(), cset_r(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void chouseholder_right(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, int k, cmulti **h, rmulti *alpha)
{
  int prec;
  cmulti *a=NULL,**p=NULL;
  // allocate
  prec=cmat_get_prec_max(m,n,B,LDB);
  a=callocate_prec(prec);
  p=cvec_allocate_prec(m,prec);
  // p=A*h
  cvec_mul_cmat_cvec(m,n-k,p,&COL(A,k,LDA),LDA,&h[k]);
  // B=A*H=A-alpha*(A*h)*h'=A-alpha*p*h'
  cset_r(a,alpha); cneg_c(a,a);
  cmat_rank1op(m,n-k,&COL(B,k,LDB),LDB,&COL(A,k,LDA),LDA,a,p,&h[k]);
  // done
  a=cmfree(a);
  p=cvec_free(m,p);
}

/**
 @if en
 @brief Apply the reflector on the left, (I − α h hᴴ) A.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @param[in] h Input h.
 @param[in] alpha Input alpha.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 chouseholder_left(m, n, B, LDB, A, LDA, k, h, alpha);
 @endcode
 @see cmat_get_prec_max(), callocate_prec(), cvec_allocate_prec(), cvec_lintr_ct(), cset_r(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 左から反射を適用 (I − α h hᴴ) A。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] h 入力 h。
 @param[in] alpha 入力 alpha。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 chouseholder_left(m, n, B, LDB, A, LDA, k, h, alpha);
 @endcode
 @see cmat_get_prec_max(), callocate_prec(), cvec_allocate_prec(), cvec_lintr_ct(), cset_r(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void chouseholder_left(int m, int n, cmulti **B, int LDB, cmulti **A, int LDA, int k, cmulti **h, rmulti *alpha)
{
  int prec;
  cmulti *a=NULL,**p=NULL;
  // allocate
  prec=cmat_get_prec_max(m,n,B,LDB);
  a=callocate_prec(prec);
  p=cvec_allocate_prec(m,prec);
  // p=A'*h
  cvec_lintr_ct(m-k,n,p,&MAT(A,k,0,LDA),LDA,&h[k]);
  // B=H*A=A-alpha*h*(A'*h)'=A-alpha*h*p'
  cset_r(a,alpha); cneg_c(a,a);
  cmat_rank1op(m-k,n,&MAT(B,k,0,LDB),LDB,&MAT(A,k,0,LDA),LDA,a,&h[k],p);
  // done
  a=cmfree(a);
  p=cvec_free(m,p);
}

/**
 @if en
 @brief Apply earlier reflectors before constructing the next one.
 @param[in] n Dimension n.
 @param[in] k0 Input k0.
 @param[in] nH Input nH.
 @param[in] k Input k.
 @param[out] h Result storage for h.
 @param[out] alpha Result storage for alpha.
 @param[in] H Input H.
 @param[in] LDH Leading dimension in elements.
 @param[in] Alpha Input Alpha.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 chouseholder(n, k0, nH, k, h, alpha, H, LDH, Alpha, x);
 @endcode
 @see rget_prec(), cvec_get_prec_max(), callocate_prec(), cvec_allocate_prec(), cvec_copy_cvec(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 先行する反射を適用して次の反射を生成。
 @param[in] n 寸法 n。
 @param[in] k0 入力 k0。
 @param[in] nH 入力 nH。
 @param[in] k 入力 k。
 @param[out] h 結果 h の格納先。
 @param[out] alpha 結果 alpha の格納先。
 @param[in] H 入力 H。
 @param[in] LDH 格納寸法（要素単位）。
 @param[in] Alpha 入力 Alpha。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 chouseholder(n, k0, nH, k, h, alpha, H, LDH, Alpha, x);
 @endcode
 @see rget_prec(), cvec_get_prec_max(), callocate_prec(), cvec_allocate_prec(), cvec_copy_cvec(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void chouseholder(int n, int k0, int nH, int k, cmulti **h, rmulti *alpha, cmulti **H, int LDH, rmulti **Alpha, cmulti **x)
{
  int j,l,p0,p1,prec;
  cmulti *value=NULL,**R=NULL; 
  // allocate
  p0=rget_prec(alpha);
  p1=cvec_get_prec_max(n,h);
  prec=MAX2(p0,p1);
  value=callocate_prec(prec);
  R=cvec_allocate_prec(n,prec);
  cvec_copy_cvec(n,R,x);
  // R=(I-alpha*h*h')*R=R-alpha*h*(h'*R)    
  for(j=0; j<nH; j++){
    // R=R-alpha[j]*(H(:,j)'*R)*H(:,j)
    l=k0+j;
    cinnprod_cvec_cvec(value,n-l,&MAT(H,l,j,LDH),&R[l]);
    cmul_cr(value,value,Alpha[j]);
    cvec_sub_mul_cvec_cscalar(n-l,&R[l],&MAT(H,l,j,LDH),value);
  }
  chouseholder_vec(n,k,h,alpha,R);
  // free
  value=cmfree(value);
  R=cvec_free(n,R);
}


//////////////////////////////////////////////////

/** @name QR分解に関する関数 */
/** @{ */


/**
 @if en
 @brief Store QR factors using R and compact reflector data.
 @param[in] n Dimension n.
 @param[out] R Result storage for R.
 @param[in] LDR Leading dimension in elements.
 @param[out] H Result storage for H.
 @param[out] alpha Result storage for alpha.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 chouseholder_qr(n, R, LDR, H, alpha, A, LDA);
 @endcode
 @see cmat_copy_cmat(), chouseholder_vec(), chouseholder_left(), Golub and Van Loan, Matrix Computations.
 @else
 @brief R と反射の情報を使って QR 分解を格納。
 @param[in] n 寸法 n。
 @param[out] R 結果 R の格納先。
 @param[in] LDR 格納寸法（要素単位）。
 @param[out] H 結果 H の格納先。
 @param[out] alpha 結果 alpha の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 chouseholder_qr(n, R, LDR, H, alpha, A, LDA);
 @endcode
 @see cmat_copy_cmat(), chouseholder_vec(), chouseholder_left(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void chouseholder_qr(int n, cmulti **R, int LDR, cmulti **H, rmulti **alpha, cmulti **A, int LDA)
{
  int i;
  cmat_copy_cmat(n,n,R,LDR,A,LDA);
  for(i=0; i<n-1; i++){
    chouseholder_vec(n,i,&COL(H,i,n),alpha[i],&COL(R,i,LDR));
    chouseholder_left(n,n,R,LDR,R,LDR,i,&COL(H,i,n),alpha[i]);
  }
}

/**
 @if en
 @brief Apply the specified number of stored reflectors to A.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] H Input H.
 @param[in] alpha Input alpha.
 @param[in] step Input step.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 chouseholder_qr_nstep(n, A, LDA, H, alpha, step);
 @endcode
 @see chouseholder_right(), chouseholder_left(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 指定個数の反射を A に適用。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] H 入力 H。
 @param[in] alpha 入力 alpha。
 @param[in] step 入力 step。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 chouseholder_qr_nstep(n, A, LDA, H, alpha, step);
 @endcode
 @see chouseholder_right(), chouseholder_left(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void chouseholder_qr_nstep(int n, cmulti **A, int LDA, cmulti **H, rmulti **alpha, int step)
{
  int i;
  for(i=0; i<step; i++){
    chouseholder_right(n,n,A,LDA,A,LDA,i,&COL(H,i,n),alpha[i]);
    chouseholder_left(n,n,A,LDA,A,LDA,i,&COL(H,i,n),alpha[i]);
  }
}

/** @} */


//EOF
