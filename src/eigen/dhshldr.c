/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_dvec.h"
#include"is_dmat.h"
#include"is_dhshldr.h"

// size(x)=n
// h[0]=0; ...; h[k-1]=0; h[k]=-s*xi; h[k+1]=x[k+1]; ...; h[n-1]=x[n-1];
/**
 @if en
 @brief Construct the reflector vector and coefficient from index k onward.
 @param[in] n Dimension n.
 @param[in] k Input k.
 @param[out] h Result storage for h.
 @param[out] alpha Result storage for alpha.
 @param[in] x Input x.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Native floating-point arithmetic uses double. No return value.
 @details The reflector acts on the tail starting at k. Its matrix is I − α h hᴴ.
 @code{.c}
 dhouseholder_vec(n, k, h, alpha, x);
 @endcode
 @see dinnprod_dvec_dvec(), dvec_set_zeros(), dvec_copy_dvec(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 添字 k 以降の反射ベクトルと係数を構成。
 @param[in] n 寸法 n。
 @param[in] k 入力 k。
 @param[out] h 結果 h の格納先。
 @param[out] alpha 結果 alpha の格納先。
 @param[in] x 入力 x。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 浮動小数点演算は double 精度。 戻り値なし。
 @details 反射は添字 k 以降に作用し、行列は I − α h hᴴ。
 @code{.c}
 dhouseholder_vec(n, k, h, alpha, x);
 @endcode
 @see dinnprod_dvec_dvec(), dvec_set_zeros(), dvec_copy_dvec(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void dhouseholder_vec(int n, int k, double *h, double *alpha, double *x)
{
  // function [h,alpha]=householder_vec(x,k)
  // y=H*x, H=I-2*h*h'/(h'*h), h=x-y
  // i<k   y(i)=x(i)   h(i)=0
  // i=k   y(k)=s*eta  h(k)=x(k)-y(k)=x(k)-s*eta=-s*xi
  // i>k   y(i)=0      h(i)=x(i)
  // eta=norm2(x(k:end))
  // s=sgn(x(k))
  // xi=-h(k)/s=-(x(k)-s*eta)/s=eta-x(k)/s=eta-|x(k)|
  //   =(eta^2-|x(k)|^2)/(eta+|x(k|)=(|x(k+1)|^2+..+|x(n)|^2)/(eta+|x(k)|)
  // h'*h=2*xi*eta
  // alpha=2/(h'*h)=1/(xi*eta)
  double xi,eta,s=1;
  //----------- norm
  xi=dinnprod_dvec_dvec(n-k-1,&x[k+1],&x[k+1]); //  xi=sum(abs(x((k+1):end)).^2);
  eta=sqrt(x[k]*x[k]+xi);
  if(eta==0) xi=eta-fabs(x[k]);
  else       xi=xi/(fabs(x[k])+eta);
  if(x[k]<0) s=-1;
  //----------- h
  dvec_set_zeros(k,h);
  dvec_copy_dvec(n-k-1,&h[k+1],&x[k+1]); // h((k+1):end)=x((k+1):end);
  h[k]=-s*xi;
  //----------- alpha
  if(xi==0 || eta==0) (*alpha)=0;
  else                (*alpha)=1.0/(xi*eta);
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
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dhouseholder(n, k0, nH, k, h, alpha, H, LDH, Alpha, x);
 @endcode
 @see dvec_allocate(), dvec_copy_dvec(), dinnprod_dvec_dvec(), dvec_add_scaled(), dhouseholder_vec(), Golub and Van Loan, Matrix Computations.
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
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dhouseholder(n, k0, nH, k, h, alpha, H, LDH, Alpha, x);
 @endcode
 @see dvec_allocate(), dvec_copy_dvec(), dinnprod_dvec_dvec(), dvec_add_scaled(), dhouseholder_vec(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void dhouseholder(int n, int k0, int nH, int k, double *h, double *alpha, double *H, int LDH, double *Alpha, double *x)
{
  int j,l;
  double value,*R=NULL;
  R=dvec_allocate(n);
  dvec_copy_dvec(n,R,x);
  // R=(I-alpha*h*h')*R=R-alpha*h*(h'*R)
  for(j=0; j<nH; j++){
    // R=R-alpha[j]*(H(:,j)'*R)*H(:,j)
    l=k0+j;
    value=dinnprod_dvec_dvec(n-l,&MAT(H,l,j,LDH),&R[l]);
    dvec_add_scaled(n-l,&R[l],-Alpha[j]*value,&MAT(H,l,j,LDH));
  }
  dhouseholder_vec(n,k,h,alpha,R);
  dvec_free(R);
}

// B=A*H, H=I-alpha*h*h'
/**
 @if en
 @brief Apply the reflector on the right, A (I − α h hᴴ).
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @param[in] h Input h.
 @param[in] alpha Input alpha.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dhouseholder_right(m, n, A, LDA, k, h, alpha);
 @endcode
 @see dvec_allocate(), dvec_mul_dmat_dvec(), dmat_rank1op(), dvec_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 右から反射を適用 A (I − α h hᴴ)。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] h 入力 h。
 @param[in] alpha 入力 alpha。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dhouseholder_right(m, n, A, LDA, k, h, alpha);
 @endcode
 @see dvec_allocate(), dvec_mul_dmat_dvec(), dmat_rank1op(), dvec_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void dhouseholder_right(int m, int n, double *A, int LDA, int k, double *h, double alpha)
{
  double *p=NULL;
  p=dvec_allocate(m);
  // p=A*h
  dvec_mul_dmat_dvec(m,n-k,p,&COL(A,k,LDA),LDA,&h[k]);
  // B=A*H=A-alpha*(A*h)*h'=A-alpha*p*h'
  dmat_rank1op(m,n-k,&COL(A,k,LDA),LDA,-alpha,p,&h[k]);
  // done
  dvec_free(p);
}

// B=H*A, H=I-alpha*h*h'
/**
 @if en
 @brief Apply the reflector on the left, (I − α h hᴴ) A.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] k Input k.
 @param[in] h Input h.
 @param[in] alpha Input alpha.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 dhouseholder_left(m, n, A, LDA, k, h, alpha);
 @endcode
 @see dvec_allocate(), dvec_mul_dmat_t_dvec(), dmat_rank1op(), dvec_free(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 左から反射を適用 (I − α h hᴴ) A。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] k 入力 k。
 @param[in] h 入力 h。
 @param[in] alpha 入力 alpha。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 dhouseholder_left(m, n, A, LDA, k, h, alpha);
 @endcode
 @see dvec_allocate(), dvec_mul_dmat_t_dvec(), dmat_rank1op(), dvec_free(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void dhouseholder_left(int m, int n, double *A, int LDA, int k, double *h, double alpha)
{
  double *p=NULL;
  p=dvec_allocate(m);
  // p=A'*h
  dvec_mul_dmat_t_dvec(n,m-k,p,&MAT(A,k,0,LDA),LDA,&h[k]);
  // B=H*A=A-alpha*h*(A'*h)'=A-alpha*h*p'
  dmat_rank1op(m-k,n,&MAT(A,k,0,LDA),LDA,-alpha,&h[k],p);
  // done
  dvec_free(p);
}

//EOF
