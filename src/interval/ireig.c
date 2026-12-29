/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include"is_rmulti.h"
#include"is_rmat.h"
#include"is_rsolve.h"
#include"is_reig.h"
#include"is_irmulti.h"
#include"is_irvec.h"
#include"is_irmat.h"
#include"is_ireig.h"
#include"is_print.h"

/**
 @file  ireig.c
 @brief 多倍長精度実数型rmultiの機械区間演算の固有値計算に関する関数の定義.
 @details スカラーに関しては @ref irmulti.c を参照のこと.
          ベクトルに関しては @ref irvec.c を参照のこと.
          行列に関しては @ref irmat.c を参照のこと.
 */

#define RMA(A,M,N,P) { A=rmat_allocate_prec(M,N,P); }
#define RMF(A,M,N)   { A=rmat_free(M,N,A); }
#define RVA(X,N,P)   { X=rvec_allocate_prec(N,P); }
#define RVF(X,N)     { X=rvec_free(N,X); }
#define RA(X,P)      { X=rallocate_prec(P); }
#define RF(X)        { X=rmfree(X); }

///////////////////////////////////////

/** @name 固有値問題 */
/** @{ */

/**
 @if en
 @brief Eigenpair residual F = A X − λ X.
 @param[in] n Dimension n.
 @param[out] F0 Lower result bounds.
 @param[out] F1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] X0 Lower bounds.
 @param[in] X1 Upper bounds.
 @param[in] lambda0 Input lambda0.
 @param[in] lambda1 Input lambda1.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 ireig_residual(n, F0, F1, A0, LDA0, A1, LDA1, X0, X1, lambda0, lambda1);
 @endcode
 @see irvec_mul_irvec_irscalar(), irvec_neg_irvec(), irvec_add_lintr()
 @else
 @brief 固有対の残差 F = A X − λ X。
 @param[in] n 寸法 n。
 @param[out] F0 結果の下端。
 @param[out] F1 結果の上端。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] X0 下端。
 @param[in] X1 上端。
 @param[in] lambda0 入力 lambda0。
 @param[in] lambda1 入力 lambda1。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 ireig_residual(n, F0, F1, A0, LDA0, A1, LDA1, X0, X1, lambda0, lambda1);
 @endcode
 @see irvec_mul_irvec_irscalar(), irvec_neg_irvec(), irvec_add_lintr()
 @endif
 */
void ireig_residual(int n, rmulti **F0, rmulti **F1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **X0, rmulti **X1, rmulti *lambda0, rmulti *lambda1)
{
  irvec_mul_irvec_irscalar(n,F0,F1,X0,X1,lambda0,lambda1); // F=x*lambda
  irvec_neg_irvec(n,F0,F1,F0,F1);                         // F=-x*lambda
  irvec_add_lintr(n,n,F0,F1,A0,LDA0,A1,LDA1,X0,X1); // F=A*X-lambda*X
}

/** @} */

///////////////////////////////////////

/** @name クラフチック法 */
/** @{ */

#define NAME_KRAWCZYK "ireig_krawczyk"

/**
 @if en
 @brief Apply the Krawczyk inclusion test to k candidate eigenpairs.
 @param[in] n Dimension n.
 @param[in] k Input k.
 @param[out] E_vec Result storage for E_vec.
 @param[in] LDE Leading dimension in elements.
 @param[out] E_val Result storage for E_val.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] X Input X.
 @param[in] LDX Leading dimension in elements.
 @param[in] lambda Input lambda.
 @param[in] debug Diagnostic verbosity.
 @return 0 if the inclusion test succeeds. A nonzero result does not disprove existence.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `ret`.
 @code{.c}
 int result = ireig_krawczyk(n, k, E_vec, LDE, E_val, A, LDA, X, LDX, lambda, debug);
 @endcode
 @see rmat_get_prec_max(), rvec_get_prec_max(), rvec_allocate_prec(), ireig_1pair_krawczyk(), rvec_copy_rvec()
 @else
 @brief 候補 k 組にクラフチック法の包含検査を適用。
 @param[in] n 寸法 n。
 @param[in] k 入力 k。
 @param[out] E_vec 結果 E_vec の格納先。
 @param[in] LDE 格納寸法（要素単位）。
 @param[out] E_val 結果 E_val の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] X 入力 X。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] lambda 入力 lambda。
 @param[in] debug 診断出力の詳細度。
 @return 包含検査成功時 0。非ゼロの場合も解の不存在は結論できない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `ret`。
 @code{.c}
 int result = ireig_krawczyk(n, k, E_vec, LDE, E_val, A, LDA, X, LDX, lambda, debug);
 @endcode
 @see rmat_get_prec_max(), rvec_get_prec_max(), rvec_allocate_prec(), ireig_1pair_krawczyk(), rvec_copy_rvec()
 @endif
 */
int ireig_krawczyk(int n, int k, rmulti **E_vec, int LDE, rmulti **E_val, rmulti **A, int LDA, rmulti **X, int LDX, rmulti **lambda, int debug)
{
  int p0,p1,prec,i,ret=0,r;
  rmulti **E=NULL;
  p0=rmat_get_prec_max(n,n,E_vec,LDE);
  p1=rvec_get_prec_max(n,E_val);
  prec=MAX2(p0,p1);
  E=rvec_allocate_prec(n+1,prec);
  for(i=0; i<k; i++){
    r=ireig_1pair_krawczyk(n,E,A,LDA,&COL(X,i,LDX),lambda[i],debug-1);
    rvec_copy_rvec(n,&COL(E_vec,i,LDE),E);
    rset_r(E_val[i],E[n]);
    if(r){ ret=1; }
    if(debug>=1){
      if(r){ print_red();   printf("[%s] %d/%d failed",NAME_KRAWCZYK,i,n);  print_reset(); printf("\n"); }
      else { print_green(); printf("[%s] %d/%d success",NAME_KRAWCZYK,i,n); print_reset(); printf("\n"); }
    }
  }
  if(debug>=1){ printf("[%s] result=%s\n",NAME_KRAWCZYK,(ret?"failed":"success"));  }
  E=rvec_free(n+1,E);
  return ret;
}


/**
 @if en
 @brief Test one eigenpair with the Krawczyk operator.
 @param[in] n Dimension n.
 @param[out] e Result storage for e.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @param[in] lambda Input lambda.
 @param[in] debug Diagnostic verbosity.
 @return 0 if the inclusion test succeeds. A nonzero result does not disprove existence.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Failure path: LIBIS_FAIL. Return expressions include `ret`.
 @code{.c}
 int result = ireig_1pair_krawczyk(n, e, A, LDA, x, lambda, debug);
 @endcode
 @see rvec_get_prec_max(), rmat_set_zeros(), rmat_copy_rmat(), rvec_neg_rvec(), rmat_transpose_rmat()
 @else
 @brief 一つの固有対をクラフチック作用素で検査。
 @param[in] n 寸法 n。
 @param[out] e 結果 e の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @param[in] lambda 入力 lambda。
 @param[in] debug 診断出力の詳細度。
 @return 包含検査成功時 0。非ゼロの場合も解の不存在は結論できない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `ret`。
 @code{.c}
 int result = ireig_1pair_krawczyk(n, e, A, LDA, x, lambda, debug);
 @endcode
 @see rvec_get_prec_max(), rmat_set_zeros(), rmat_copy_rmat(), rvec_neg_rvec(), rmat_transpose_rmat()
 @endif
 */
int ireig_1pair_krawczyk(int n, rmulti **e, rmulti **A, int LDA, rmulti **x, rmulti *lambda, int debug)
{
  int prec,info,ret=1,m;
  double alpha=4.0; // e=alpha*|R*F|
  rmulti **J=NULL,**J0=NULL,**J1=NULL;
  rmulti **R=NULL;
  rmulti **F=NULL,**F0=NULL,**F1=NULL;
  rmulti **X0=NULL,**X1=NULL;
  rmulti **M0=NULL,**M1=NULL,**H0=NULL,**H1=NULL;
  // begin
  (void)debug;
  m=n+1;
  prec=rvec_get_prec_max(m,e);
  RMA(J,m,m,prec); RMA(J0,m,m,prec); RMA(J1,m,m,prec); RMA(R,m,m,prec); RMA(M0,m,m,prec); RMA(M1,m,m,prec);
  RVA(F,m,prec); RVA(F0,m,prec); RVA(F1,m,prec); RVA(X0,m,prec); RVA(X1,m,prec); RVA(H0,m,prec); RVA(H1,m,prec);
  // J=[A -x; x' 0]
  rmat_set_zeros(m,m,J,m);              // J=zeors(m,m)
  rmat_copy_rmat(n,n,J,m,A,LDA);             // J(1:n,1:m)=A
  rvec_neg_rvec(n,&COL(J,n,m),x);            // J(:,m)=-x
  rmat_transpose_rmat(n,1,&MAT(J,n,0,m),m,x,n); // J(n,:)=x'
  // [J0,J1]=[A -x; x' 0]
  irmat_set_zeros(m,m,J0,m,J1,m);                              // J=zeors(m,m)
  irmat_copy_irmat(n,n,J0,m,J1,m,A,LDA,A,LDA);                       // J(1:n,1:m)=A
  irvec_neg_irvec(n,&COL(J0,n,m),&COL(J1,n,m),x,x);                  // J(:,m)=-x
  irmat_transpose_irmat(n,1,&MAT(J0,n,0,m),m,&MAT(J1,n,0,m),m,x,n,x,n); // J(n,:)=x'
  // R=inv(J)
  rmat_set_eye(m,m,R,m);
  rsolve(m,m,R,m,J,m,&info);
  if(info){ printf("Error info=%d, rsolve() in ireig_1pair_krawczyk()\n",info); LIBIS_FAIL(); }
  // F=[A*x-lambda*x; (sum(x.^2)-1)/2]
  reig_residual(n,F,A,LDA,x,lambda); // F(1:n)=A*x-lambda*x
  rsum_pow2_abs_rvec(F[n],n,x);           // F(m)=(sum(x.^2)-1)/2
  rsub_rd(F[n],F[n],1);
  rmul_rd(F[n],F[n],0.5);
  // [F0,F1]=[A*x-lambda*x; (sum(x.^2)-1)/2]
  ireig_residual(n,F0,F1,A,LDA,A,LDA,x,x,lambda,lambda); // F(1:n)=A*x-lambda*x
  irsum_pow2_abs_irvec(F0[n],F1[n],n,x,x);                     // F(m)=(sum(x.^2)-1)/2
  irsub_rd(F0[n],F1[n],F0[n],F1[n],1,1);
  irmul_rd(F0[n],F1[n],F0[n],F1[n],0.5,0.5);
  // e=abs(R*F)
  rvec_mul_rmat_rvec(m,m,e,R,m,F);
  rvec_abs_rvec(m,e,e);
  rvec_mul_rvec_dscalar(m,e,e,alpha);
  // [X0,X1]=[-e,e]
  irvec_pm_irvec(m,X0,X1,e);
  // [M0,M1]=I-R*[J0,J1]
  rmat_set_eye(m,m,M0,m); rmat_set_eye(m,m,M1,m);
  irmat_sub_mmul_irmat_irmat(m,m,m,M0,m,M1,m,R,m,R,m,J0,m,J1,m);
  // [H0,H1]=-R*[F0,F1]+[M0,M1]*[X0,X1]
  rvec_set_zeros(m,H0); rvec_set_zeros(m,H1);
  irvec_sub_lintr(m,m,H0,H1,R,m,R,m,F0,F1);
  irvec_add_lintr(m,m,H0,H1,M0,m,M1,m,X0,X1);
  // check X0<=H0 and H1<=X1
  if(!rvec_has_nan(m,X0) && !rvec_has_nan(m,X1) &&
     !rvec_has_nan(m,H0) && !rvec_has_nan(m,H1) &&
     rvec_le(m,X0,H0) && rvec_le(m,H1,X1)){ ret=0; }
  else                                    { ret=1; }
  // done
  RMF(J,m,m); RMF(J0,m,m); RMF(J1,m,m); RMF(R,m,m); RMF(M0,m,m); RMF(M1,m,m);
  RVF(F,m); RVF(F0,m); RVF(F1,m); RVF(X0,m); RVF(X1,m); RVF(H0,m); RVF(H1,m);
  return ret;
}

/** @} */

//EOF
