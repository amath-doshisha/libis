/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_zvec.h"
#include"is_zmat.h"
#include"is_zhshldr.h"


// size(x)=n
// h[0]=0; ...; h[k-1]=0; h[k]=-s*xi; h[k+1]=x[k+1]; ...; h[n-1]=x[n-1];
/**
 @if en
 @brief Construct the reflector vector and coefficient from index k onward.
 @param[in] n Dimension n.
 @param[in] k First active index, from 0 to n−1.
 @param[out] h Reflector vector of length n with k leading zeros.
 @param[out] alpha Result storage for alpha.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @details The reflector acts on the tail starting at k. Its matrix is I − α h hᴴ.
 @code{.c}
 libis_zhouseholder_vec(n, k, h, alpha, x);
 @endcode
 @see libis_dsum_pow2_abs_zvec(), libis_zvec_set_zeros(), libis_zvec_copy_zvec(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 添字 k 以降の反射ベクトルと係数を構成。
 @param[in] n 寸法 n。
 @param[in] k 対象の先頭添字（0 から n−1）。
 @param[out] h 先頭 k 要素が零の長さ n の反射ベクトル。
 @param[out] alpha 結果 alpha の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @details 反射は添字 k 以降に作用し、行列は I − α h hᴴ。
 @code{.c}
 libis_zhouseholder_vec(n, k, h, alpha, x);
 @endcode
 @see libis_dsum_pow2_abs_zvec(), libis_zvec_set_zeros(), libis_zvec_copy_zvec(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_zhouseholder_vec(int n, int k, dcomplex *h, double *alpha, dcomplex *x)
{
  // function [h,alpha]=householder_vec(x,k)
  // y=H*x, H=I-2*h*h'/(h'*h), h=x-y
  // i<k   y(i)=x(i)   h(i)=0
  // i=k   y(k)=s*eta  h(k)=x(k)-y(k)=x(k)-s*eta=-s*xi
  // i>k   y(i)=0      h(i)=x(i)
  // eta=norm2(x(k:end))
  // s=x(k)/|x(k)| for nonzero x(k), otherwise 1
  // xi=-h(k)/s=-(x(k)-s*eta)/s=eta-x(k)/s=eta-|x(k)|
  //   =(eta^2-|x(k)|^2)/(eta+|x(k)|)=(|x(k+1)|^2+..+|x(n)|^2)/(eta+|x(k)|)
  // h'*h=2*xi*eta
  // alpha=2/(h'*h)=1/(xi*eta)
  double eta,s,xi,axk;
  //----------- norm
  xi=libis_dsum_pow2_abs_zvec(n-k-1,&x[k+1]); // xi=sum(abs(x((k+1):end)).^2);
  axk=Z_ABS2(x[k]);
  eta=sqrt(axk+xi);
  axk=sqrt(axk);
  if(eta==0) xi=eta-axk;        // xi=eta-|x(k)|
  else       xi=xi/(eta+axk);   // xi=xi/(eta+|x(k)|)
  //----------- h
  libis_zvec_set_zeros(k,h);
  libis_zvec_copy_zvec(n-k-1,&h[k+1],&x[k+1]);    // h((k+1):end)=x((k+1):end);
  if(axk==0.0){
    Z_SET(h[k],-xi,0);
  }else{
    s=-xi/axk;
    Z_R(h[k])=s*Z_R(x[k]);
    Z_I(h[k])=s*Z_I(x[k]);
  }
  //----------- alpha
  if(xi==0 || eta==0) (*alpha)=0;
  else                (*alpha)=1.0/(xi*eta);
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zhouseholder(n, k0, nH, k, h, alpha, H, LDH, Alpha, x);
 @endcode
 @see libis_zvec_allocate(), libis_zvec_copy_zvec(), libis_zinnprod_zvec_zvec(), libis_zvec_add_mul_zscalar_zvec(), libis_zhouseholder_vec(), Golub and Van Loan, Matrix Computations.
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
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zhouseholder(n, k0, nH, k, h, alpha, H, LDH, Alpha, x);
 @endcode
 @see libis_zvec_allocate(), libis_zvec_copy_zvec(), libis_zinnprod_zvec_zvec(), libis_zvec_add_mul_zscalar_zvec(), libis_zhouseholder_vec(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_zhouseholder(int n, int k0, int nH, int k, dcomplex *h, double *alpha, dcomplex *H, int LDH, double *Alpha, dcomplex *x)
{
  int j,l;
  dcomplex value,*R=NULL; 
  R=libis_zvec_allocate(n);
  libis_zvec_copy_zvec(n,R,x);
  // R=(I-alpha*h*h')*R=R-alpha*h*(h'*R)    
  for(j=0; j<nH; j++){
    // R=R-alpha[j]*(H(:,j)'*R)*H(:,j)
    l=k0+j;
    value=libis_zinnprod_zvec_zvec(n-l,&MAT(H,l,j,LDH),&R[l]);
    Z_R(value)*=-Alpha[j];
    Z_I(value)*=-Alpha[j];      
    libis_zvec_add_mul_zscalar_zvec(n-l,&R[l],value,&MAT(H,l,j,LDH));
  }
  libis_zhouseholder_vec(n,k,h,alpha,R);
  R=libis_zvec_free(R);
}

// B=A*H, H=I-alpha*h*h'
/**
 @if en
 @brief Apply the reflector on the right, A (I − α h hᴴ).
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Number of leading entries to skip, from 0 to n.
 @param[in] h Reflector vector of length n.
 @param[in] alpha Input alpha.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zhouseholder_right(m, n, A, LDA, k, h, alpha);
 @endcode
 @see libis_zvec_allocate(), libis_zvec_mul_zmat_zvec(), libis_zmat_rank1op(), libis_zvec_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 右から反射を適用 A (I − α h hᴴ)。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 先頭から除外する成分数（0 から n）。
 @param[in] h 長さ n の反射ベクトル。
 @param[in] alpha 入力 alpha。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zhouseholder_right(m, n, A, LDA, k, h, alpha);
 @endcode
 @see libis_zvec_allocate(), libis_zvec_mul_zmat_zvec(), libis_zmat_rank1op(), libis_zvec_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_zhouseholder_right(int m, int n, dcomplex *A, int LDA, int k, dcomplex *h, double alpha)
{
  if(k==n) return;
  dcomplex zalpha,*p=NULL;
  p=libis_zvec_allocate(m);
  // p=A*h
  libis_zvec_mul_zmat_zvec(m,n-k,p,&COL(A,k,LDA),LDA,&h[k]);
  // B=A*H=A-alpha*(A*h)*h'=A-alpha*p*h'
  Z_SET(zalpha,-alpha,0);
  libis_zmat_rank1op(m,n-k,&COL(A,k,LDA),LDA,zalpha,p,&h[k]);
  // done
  p=libis_zvec_free(p);
}

// B=H*A, H=I-alpha*h*h'
/**
 @if en
 @brief Apply the reflector on the left, (I − α h hᴴ) A.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Number of leading entries to skip, from 0 to m.
 @param[in] h Reflector vector of length m.
 @param[in] alpha Input alpha.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_zhouseholder_left(m, n, A, LDA, k, h, alpha);
 @endcode
 @see libis_zvec_allocate(), libis_zvec_mul_zmat_ct_zvec(), libis_zmat_rank1op(), libis_zvec_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 左から反射を適用 (I − α h hᴴ) A。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 先頭から除外する成分数（0 から m）。
 @param[in] h 長さ m の反射ベクトル。
 @param[in] alpha 入力 alpha。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_zhouseholder_left(m, n, A, LDA, k, h, alpha);
 @endcode
 @see libis_zvec_allocate(), libis_zvec_mul_zmat_ct_zvec(), libis_zmat_rank1op(), libis_zvec_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_zhouseholder_left(int m, int n, dcomplex *A, int LDA, int k, dcomplex *h, double alpha)
{
  if(k==m) return;
  dcomplex zalpha,*p=NULL;
  p=libis_zvec_allocate(n);
  // p=A'*h
  libis_zvec_mul_zmat_ct_zvec(m-k,n,p,&MAT(A,k,0,LDA),LDA,&h[k]);
  // B=H*A=A-alpha*h*(A'*h)'=A-alpha*h*p'
  Z_SET(zalpha,-alpha,0);
  libis_zmat_rank1op(m-k,n,&MAT(A,k,0,LDA),LDA,zalpha,&h[k],p);
  // done
  p=libis_zvec_free(p);
}

//EOF
