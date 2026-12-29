/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include"is_macros.h"
#include"is_print.h"
#include"is_rmulti.h"
#include"is_ivec.h"
#include"is_rvec.h"
#include"is_cvec.h"
#include"is_cmat.h"
#include"is_csolve.h"
#include"is_ceig.h"
#include"is_chshldr.h"
#include"is_chpeig.h"
#include"is_icmulti.h"
#include"is_iceig.h"
#include"mt19937ar.h"


/////////////////////////////////////////////////////////

#define RA(X,P) ((X)=rallocate_prec(prec))
#define RF(X)   ((X)=rmfree(X))
#define CA(X,P) ((X)=callocate_prec(prec))
#define CF(X)   ((X)=cmfree(X))
#define RVA(X,N,P){ X=rvec_allocate_prec(N,P); }
#define RVF(X,N)  { X=rvec_free(N,X); }
#define CVA(X,N,P){ X=cvec_allocate_prec(N,P); }
#define CVF(X,N)  { X=cvec_free(N,X); }

/////////////////////////////////////////////////////////

// enum { CHPEIG_NONE=0, CHPEIG_CONVERGENT, CHPEIG_DIVERGENT, CHPEIG_SINGULAR, CHPEIG_RECOMPUTE, CHPEIG_NUM };
const char *chpeig_str[]={ "    ", "conv", "divr", "sing", NULL };

/**
 @if en
 @brief Form the eigenpair Jacobian A − λI − x wᴴ/C.
 @param[in] n Dimension n.
 @param[out] JM Result storage for JM.
 @param[in] LDJM Leading dimension in elements.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Input x.
 @param[in] w Input w.
 @param[in] lambda Input lambda.
 @param[in] C Input C.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 chpeig_jacobi_mat(n, JM, LDJM, A, LDA, x, w, lambda, C);
 @endcode
 @see callocate_prec(), cmat_get_prec_max(), cmat_diag_sub_c(), cinv_c(), cneg_c()
 @else
 @brief 固有対のヤコビ行列 A − λI − x wᴴ/C を構成。
 @param[in] n 寸法 n。
 @param[out] JM 結果 JM の格納先。
 @param[in] LDJM 格納寸法（要素単位）。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 入力 x。
 @param[in] w 入力 w。
 @param[in] lambda 入力 lambda。
 @param[in] C 入力 C。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 chpeig_jacobi_mat(n, JM, LDJM, A, LDA, x, w, lambda, C);
 @endcode
 @see callocate_prec(), cmat_get_prec_max(), cmat_diag_sub_c(), cinv_c(), cneg_c()
 @endif
 */
void chpeig_jacobi_mat(int n, cmulti **JM, int LDJM, cmulti **A, int LDA, cmulti **x, cmulti **w, cmulti *lambda, cmulti *C)
{
  cmulti *a=NULL;
  a=callocate_prec(cmat_get_prec_max(n,n,JM,LDJM));
  cmat_diag_sub_c(n,n,JM,LDJM,A,LDA,lambda); // JM=A-lambda*I
  cinv_c(a,C); cneg_c(a,a);                      // a=-1/C
  cmat_rank1op(n,n,JM,LDJM,JM,LDJM,a,x,w);   // JM=A-lambda*I-(1/C)*x*w'
  a=cmfree(a);
}

enum { CHPEIG_STATUS_PRE=0, CHPEIG_STATUS_CONV, CHPEIG_STATUS_END };
const char *chpeig_status[]={" ", "o", "." };

// hyperplane constrained method for a pair
/**
 @if en
 @brief Refine a single eigenpair and record the iteration count.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[in,out] lambda Initial data and updated result.
 @param[out] E Result storage for E.
 @param[out] Step Iteration count.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] z Input z.
 @param[in] debug Diagnostic verbosity.
 @return Iteration status from the CHPEIG constants.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Failure path: LIBIS_FAIL. Return expressions include `done`.
 @code{.c}
 int result = chpeig_1pair(n, x, lambda, E, Step, A, LDA, z, debug);
 @endcode
 @see mpfr_printf(), cvec_get_prec_max(), cget_prec(), cmat_allocate_prec(), rmepsilon()
 @else
 @brief 一つの固有対を改良し反復回数を記録。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[in,out] lambda 初期値と更新後の値。
 @param[out] E 結果 E の格納先。
 @param[out] Step 反復回数。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] z 入力 z。
 @param[in] debug 診断出力の詳細度。
 @return CHPEIG の定数で表す反復状態。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `done`。
 @code{.c}
 int result = chpeig_1pair(n, x, lambda, E, Step, A, LDA, z, debug);
 @endcode
 @see mpfr_printf(), cvec_get_prec_max(), cget_prec(), cmat_allocate_prec(), rmepsilon()
 @endif
 */
int chpeig_1pair(int n, cmulti **x, cmulti *lambda, rmulti *E, int *Step, cmulti **A, int LDA, cmulti **z, int debug)
{
#define PUT_1PAIR { mpfr_printf("[%s] status=%s done=%s step=%03d lambda=%+.16Re %+.16Re  E=%.0Re eta=%.0Re mu=%.0Re\n",fname,chpeig_status[status],chpeig_str[done],step,C_R(lambda),C_I(lambda),E,eta,mu); }
  char fname[]="chpeig_1pair";
  int p0,p1,prec,status=CHPEIG_STATUS_PRE,step=0,step_max=0,info=-1,done=0,LDJM;
  cmulti **w=NULL,**F=NULL,**JM=NULL,*C=NULL;
  rmulti *eps=NULL,*eps_half=NULL,*eta=NULL,*eta0=NULL,*mu=NULL;
  // precision
  p0=cvec_get_prec_max(n,x);
  p1=cget_prec(lambda);
  prec=MAX2(p0,p1);
  // allocation
  LDJM=n; JM=cmat_allocate_prec(LDJM,n,prec);
  CVA(w,n,prec); CVA(F,n,prec); CA(C,prec); RA(eta,prec); RA(eta0,prec); RA(mu,prec);
  eps=rmepsilon(prec); eps_half=rmepsilon(prec*0.4);
  // constants
  rset_nan(eta); rset_nan(eta0); rset_nan(mu);
  step_max=CHPEIG_STEP_MAX;
  cvec_lintr_ct(n,n,w,A,LDA,z); // w=A'*z
  if(debug>=1){
    mpfr_printf("[%s] prec=%d\n",fname,prec);
    mpfr_printf("[%s] eps=%.1Re=2^%d\n",fname,eps,(int)(log(fabs(rget_d(eps)))/log(2)));
    mpfr_printf("[%s] eps_half=%.1Re=2^%d\n",fname,eps_half,(int)(log(fabs(rget_d(eps_half)))/log(2)));
    mpfr_printf("[%s] step_max=%d\n",fname,step_max);
  }
  // initial vector
  step=0;
  cvec_normalize_sgn_cvec(n,x,x);           // x=x/sqrt(x'*x)
  cinnprod_cvec_cvec(C,n,z,x);               // C=z'*x
  cinnprod_cvec_cvec(lambda,n,w,x);          // lambda=w'*x
  cdiv_cc(lambda,lambda,C);               // lambda=(w'*x)/C
  ceig_residual(n,F,A,LDA,x,lambda);   // F=A*x-lambda*x
  rmax_abs_cvec(E,n,F);                 // E=max(abs(F))
  if(ris_zero(E)){ done=CHPEIG_CONVERGENT; } // convergent?
  else { done=CHPEIG_NONE; }                 // not convergent?
  if(debug>=1) { PUT_1PAIR; }
  // compute
  step=1;
  while(done==CHPEIG_NONE){
    chpeig_jacobi_mat(n,JM,LDJM,A,LDA,x,w,lambda,C); // JM=A-lambda*I-x*w'/C
    csolve_lu(n,1,F,n,JM,LDJM,&info);                // F=JM\F;
    if(info<0)      { ERROR_EXIT("Error in chpeig_1pair(), csolve, info=%d.\n",info); }
    else if(info>0) { done=CHPEIG_SINGULAR; }
    else{
      rmax_abs_cvec(eta,n,F);             // eta=max(abs(F))
      cvec_sub_cvec_cvec(n,x,x,F);                 // x=x-F
      cvec_normalize_sgn_cvec(n,x,x);         // x=x/sqrt(x'*x)
      cinnprod_cvec_cvec(C,n,z,x);             // C=z'*x
      cinnprod_cvec_cvec(lambda,n,w,x);        // lambda=w'*x
      cdiv_cc(lambda,lambda,C);             // lambda=(w'*x)/C
      ceig_residual(n,F,A,LDA,x,lambda); // F=A*x-lambda*x
      rmax_abs_cvec(E,n,F);               // E=max(abs(F))
    }
    if(done!=CHPEIG_NONE) break;
    if(mpfr_zero_p(eta) && mpfr_zero_p(E)){ done=CHPEIG_CONVERGENT; break; }
    if(mpfr_zero_p(eta0)) mpfr_set_inf(mu,1);
    else { rdiv_rr(mu,eta,eta0); rmul_rd(mu,mu,2); }  // mu=2*eta/eta0
    if     (status==CHPEIG_STATUS_PRE && lt_rr(eta,eps_half)){ status=CHPEIG_STATUS_CONV; } // start to convergent
    else if(status==CHPEIG_STATUS_CONV && gt_rd(mu,1.0))  { status=CHPEIG_STATUS_END; }  // end to convergent
    else if(status==CHPEIG_STATUS_CONV && rget_exp(E)-cget_exp(lambda)<prec){ status=CHPEIG_STATUS_END; }  // end to convergent
    if     (status==CHPEIG_STATUS_END){ done=CHPEIG_CONVERGENT; }    // convergent or not?
    else if(step>=step_max)   { done=CHPEIG_DIVERGENT; }     // divergent or not?
    if(debug>0) { PUT_1PAIR; }
    if(done==CHPEIG_NONE) { step++; rset_r(eta0,eta); } // next step
  }
  // free
  w=cvec_free(n,w);  
  F=cvec_free(n,F); 
  JM=cmat_free(LDJM,n,JM);
  CF(C); RF(eta); RF(eta0); RF(mu); RF(eps); RF(eps_half);
  // done
  (*Step)=step;
  return done;
}

/**
 @if en
 @brief Iteratively extract eigenpairs.
 @param[in] n Dimension n.
 @param[out] X Eigenvectors in columns, space for n by n entries.
 @param[in] LDX Leading dimension in elements.
 @param[out] Lambda Eigenvalue storage for n entries.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] debug Diagnostic verbosity.
 @return Final pair count k. Do not assume a full basis.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `ret`.
 @code{.c}
 int result = chpeig(n, X, LDX, Lambda, A, LDA, debug);
 @endcode
 @see cvec_get_prec_max(), cmat_get_prec_max(), cmat_allocate_prec(), rvec_allocate_prec(), cvec_allocate_prec()
 @else
 @brief 反復により固有対を抽出。
 @param[in] n 寸法 n。
 @param[out] X 固有ベクトルを列ごとに格納する n 行 n 列の領域。
 @param[in] LDX 格納寸法（要素単位）。
 @param[out] Lambda 固有値 n 個の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] debug 診断出力の詳細度。
 @return 最終組数 k。全基底が得られるとは限らない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `ret`。
 @code{.c}
 int result = chpeig(n, X, LDX, Lambda, A, LDA, debug);
 @endcode
 @see cvec_get_prec_max(), cmat_get_prec_max(), cmat_allocate_prec(), rvec_allocate_prec(), cvec_allocate_prec()
 @endif
 */
int chpeig(int n, cmulti **X, int LDX, cmulti **Lambda, cmulti **A, int LDA, int debug)
{
#define Qk COL(Q,k,LDQ)
#define Xk COL(X,k,LDX)
#define Hk COL(H,k,LDH)
  char msg,fname[]="chpeig";
  int p0,p1,prec,ret=0,conv,t,k,step,LDQ,LDH,fail,info=0,done,fail_max,itr=0;
  cmulti **z=NULL,**Q=NULL,**H=NULL;
  rmulti **alpha=NULL,*E=NULL;
  // precision
  p0=cvec_get_prec_max(n,Lambda);
  p1=cmat_get_prec_max(n,n,X,LDX);
  prec=MAX2(p0,p1);
  // allocation
  LDQ=n; Q=cmat_allocate_prec(LDQ,n,prec);
  LDH=n; H=cmat_allocate_prec(LDH,n,prec);
  alpha=rvec_allocate_prec(n,prec);
  z=cvec_allocate_prec(n,prec);
  E=rallocate_prec(prec);
  // constants
  fail_max=n;
  if(debug>1){
    printf("[%s] matrix size is %d.\n",fname,n);
    printf("[%s] max of fails is %d.\n",fname,fail_max);
  }
  // init 
  if(cmat_has_nan(n,n,X,LDX)){ cmat_set_nan(n,n,X,LDX); }
  cmat_set_zeros(n,n,H,LDH);
  cvec_set_zeros(n,Lambda);
  rvec_set_zeros(n,alpha);
  cmat_set_eye(n,n,Q,LDQ);
  // initialize MT
  init_genrand(0);
  // loop
  t=0; done=0;
  for(k=0; !done && k<n; k++){
    cvec_copy_cvec(n,z,&Qk);                                                      // set normal vector z as Q(:,k).
    if(cvec_has_nan(n,&Xk)){
      if(k==0) { cvec_set_rand(n,&Xk,2,-1); cvec_normalize_sgn_cvec(n,&Xk,&Xk); } // set initial vector X(:,k) as unit random vecot if k=0.
      else     { cvec_copy_cvec(n,&Xk,z); }                                       // set initial vector X(:,k) as z if k!=0.
    }
    fail=0; conv=0; rset_d(E,1);
    for(fail=0; !conv && fail<fail_max; fail++){
      info=chpeig_1pair(n,&Xk,Lambda[k],E,&step,A,LDA,z,debug-1); // compute one of eigenpairs
      t++;
      itr+=step;
      if(info==CHPEIG_CONVERGENT) { conv=1; msg='o'; } // convergent
      else                        { conv=0; msg='x'; } // divergent
      if(debug>0){
	if(msg=='x' && fail==fail_max-1) print_light_red(); else if(msg=='x') print_red(); else print_green();
	mpfr_printf("[%s] trial=%03d %03d/%03d [%c] ",fname,t,k+1,n,msg);
	if(msg=='x') mpfr_printf("fail=%03d ",fail+1); else printf("         ");
	mpfr_printf("step=%03d log2(E)=%+6.1f lambda=%+.16Re %+.16Re\n",step,log(fabs(rget_d(E)))/log(2),C_R(Lambda[k]),C_I(Lambda[k]));
	print_reset();
      }
      if(!conv) { cvec_set_rand(n,&Xk,2,-1); cvec_normalize_sgn_cvec(n,&Xk,&Xk); } // reset initial vector X(:,k) as unit random vecot
    }
    if(!conv){ done=1; }
    if(!done){
      chouseholder(n,0,k,k,&Hk,alpha[k],H,LDH,alpha,&Xk); // create R and create Householder vector and normalize constant
      chouseholder_right(n,n,Q,LDH,Q,LDH,k,&Hk,alpha[k]); // Q=Q*H; H=I-alpha*h*h'
    }
  }
  if(done){
    k--;
    cmat_set_zeros(n,n-k,&Xk,LDX);
    cvec_set_zeros(n-k,&Lambda[k]);
  }
  ret=k;
  if(debug>1){
    if(done) printf("[%s] failed.\n",fname); else printf("[%s] succeeded.\n",fname);
    printf("[%s] computed vetros is %d.\n",fname,k);
    printf("[%s] total trials is %d.\n",fname,t);
    printf("[%s] sum of iterations is %d.\n",fname,itr);
    printf("[%s] average of iterations is %.2f.\n",fname,(double)itr/n);
  }
  // free
  Q=cmat_free(LDQ,n,Q);
  H=cmat_free(LDH,n,H);
  z=cvec_free(n,z); 
  alpha=rvec_free(n,alpha);
  E=rmfree(E);
  // done 
  return ret;
}

/**
 @if en
 @brief Select 53 bits for prec ≤ 24, 128 for 25 to 53, otherwise twice prec.
 @param[in] prec Valid significand precision in bits.
 @return New precision in bits.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. No MPFR rounding is requested here. Return expressions include `53`, `128`, `prec*2`.
 @code{.c}
 int result = get_next_prec(prec);
 @endcode
 @see chpeig.c
 @else
 @brief prec が 24 以下なら 53、25～53 なら 128、それより大きければ 2 倍のビット数を選択。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 次の精度（ビット）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 この関数では MPFR の丸めを指定しない。 戻り式の例は `53`, `128`, `prec*2`。
 @code{.c}
 int result = get_next_prec(prec);
 @endcode
 @see chpeig.c
 @endif
 */
int get_next_prec(int prec)
{
  if     (prec<=24){ return 53; }
  else if(prec<=53){ return 128; }
  else             { return prec*2; }
}

/**
 @if en
 @brief Refine eigenpairs and check their error bounds at the specified precisions.
 @param[in] n Dimension n.
 @param[out] X Eigenvectors in columns, space for n by n entries.
 @param[in] LDX Leading dimension in elements.
 @param[out] Lambda Eigenvalue storage for n entries.
 @param[out] XE Result storage for XE.
 @param[in] LDXE Leading dimension in elements.
 @param[out] LE Result storage for LE.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] prec_verify Input prec_verify.
 @param[in] prec Valid significand precision in bits.
 @param[in] kprec Input kprec.
 @param[in] debug Diagnostic verbosity.
 @return Final counter k, with −1 on the failure branch.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Failure path: LIBIS_FAIL. Return expressions include `ret`.
 @code{.c}
 int result = chpeig_verify(n, X, LDX, Lambda, XE, LDXE, LE, A, LDA, prec_verify, prec, kprec, debug);
 @endcode
 @see cvec_get_prec_max(), cmat_get_prec_max(), get_next_prec(), cmat_allocate_prec(), rvec_allocate_prec()
 @else
 @brief 指定精度で固有対を改良して誤差限界を検査。
 @param[in] n 寸法 n。
 @param[out] X 固有ベクトルを列ごとに格納する n 行 n 列の領域。
 @param[in] LDX 格納寸法（要素単位）。
 @param[out] Lambda 固有値 n 個の格納先。
 @param[out] XE 結果 XE の格納先。
 @param[in] LDXE 格納寸法（要素単位）。
 @param[out] LE 結果 LE の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] prec_verify 入力 prec_verify。
 @param[in] prec 有効な仮数精度（ビット）。
 @param[in] kprec 入力 kprec。
 @param[in] debug 診断出力の詳細度。
 @return 最終カウンタ k。失敗分岐では −1。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `ret`。
 @code{.c}
 int result = chpeig_verify(n, X, LDX, Lambda, XE, LDXE, LE, A, LDA, prec_verify, prec, kprec, debug);
 @endcode
 @see cvec_get_prec_max(), cmat_get_prec_max(), get_next_prec(), cmat_allocate_prec(), rvec_allocate_prec()
 @endif
 */
int chpeig_verify(int n, cmulti **X, int LDX, cmulti **Lambda, cmulti **XE, int LDXE, cmulti **LE, cmulti **A, int LDA, int prec_verify, int *prec, int *kprec, int debug)
{
#define Qk COL(Q,k,LDQ)
#define Xk COL(X,k,LDX)
#define Hk COL(H,k,LDH)
  char msg,fname[]="chpeig-verify";
  int p0,p1,ret=0,conv,t,k,step,LDQ,LDH,fail,info=0,done,fail_max,itr=0,kfalse=0;
  cmulti **z=NULL,**Q=NULL,**H=NULL,**E_K=NULL;
  rmulti **alpha=NULL,*E=NULL,*XEmax=NULL,*LEmax=NULL,*LEmaxRel=NULL,*L=NULL;
  // precision
  p0=cvec_get_prec_max(n,Lambda);
  p1=cmat_get_prec_max(n,n,X,LDX);
  (*prec)=MAX2(p0,p1);
  (*kprec)=get_next_prec(*prec);
  // allocation
  LDQ=n; Q=cmat_allocate_prec(LDQ,n,(*prec));
  LDH=n; H=cmat_allocate_prec(LDH,n,(*prec));
  alpha=rvec_allocate_prec(n,(*prec));
  z=cvec_allocate_prec(n,(*prec));
  E=rallocate_prec(*prec);
  L=rallocate_prec((*prec));
  E_K=cvec_allocate_prec(n+1,(*kprec));
  XEmax=rallocate_prec((*kprec));
  LEmax=rallocate_prec((*kprec));
  LEmaxRel=rallocate_prec((*kprec));
  // constants
  fail_max=n;
  if(debug>1){
    printf("[%s] matrix size is %d.\n",fname,n);
    printf("[%s] max of fails is %d.\n",fname,fail_max);
  }
  // init 
  if(cmat_has_nan(n,n,X,LDX)){ cmat_set_nan(n,n,X,LDX); }
  cmat_set_zeros(n,n,H,LDH);
  cvec_set_zeros(n,Lambda);
  rvec_set_zeros(n,alpha);
  cmat_set_eye(n,n,Q,LDQ);
  // initialize MT
  init_genrand(0);
  // loop
  t=0; done=0;
  for(k=0; !done && k<n; k++){
    cvec_copy_cvec(n,z,&Qk);                                                      // set normal vector z as Q(:,k).
    if(cvec_has_nan(n,&Xk)){
      if(k==0) { cvec_set_rand(n,&Xk,2,-1); cvec_normalize_sgn_cvec(n,&Xk,&Xk); } // set initial vector X(:,k) as unit random vecot if k=0.
      else     { cvec_copy_cvec(n,&Xk,z); }                                       // set initial vector X(:,k) as z if k!=0.
    }
    fail=0; conv=CHPEIG_DIVERGENT; rset_d(E,1);
    for(fail=0; conv!=CHPEIG_CONVERGENT && fail<fail_max; fail++){
      info=chpeig_1pair(n,&Xk,Lambda[k],E,&step,A,LDA,z,debug-1); // compute one of eigenpairs
      t++;
      itr+=step;
      if(info==CHPEIG_CONVERGENT){
	// convergent
	conv=CHPEIG_CONVERGENT;
	msg='o';
      }else{
	// divergent
	conv=CHPEIG_DIVERGENT;
	msg='x';
      }
      if(debug>0){
	if(msg=='x' && fail==fail_max-1) print_light_red(); else if(msg=='x') print_red(); else print_green();
	mpfr_printf("[%s] trial=%03d %03d/%03d [%c] prec=%4d ",fname,t,k+1,n,msg,(*prec));
	if(msg=='x') mpfr_printf("fail=%03d ",fail+1); else printf("         ");
	mpfr_printf("step=%03d F=%8.1Re L=%+18.10Re %+18.10Re",step,E,C_R(Lambda[k]),C_I(Lambda[k]));
	print_reset(); if(msg=='x'){ printf("\n"); }
      }
      if(conv==CHPEIG_DIVERGENT){
	// gain prec
	(*prec)=get_next_prec(*prec);
	(*kprec)=get_next_prec(*prec);
	cmat_round(n,LDX,X,LDX,(*prec));
	cmat_round(n,LDXE,XE,LDXE,(*kprec));
	cvec_round_cvec(n,Lambda,(*prec));
	cvec_round_cvec(n,LE,(*kprec));
	cmat_round(LDQ,n,Q,LDQ,(*prec));
	cmat_round(LDH,n,H,LDH,(*prec));
	rvec_round_rvec(n,alpha,(*prec));
	cvec_round_cvec(n,z,(*prec));
	rround(E,*prec);
	rround(L,(*prec));
	cvec_round_cvec(n+1,E_K,(*kprec));
	rround(XEmax,(*kprec));
	rround(LEmax,(*kprec)); 
	rround(LEmaxRel,(*kprec)); 
	// reset initial vector X(:,k) as unit random vecot
	cvec_set_rand(n,&Xk,2,-1); cvec_normalize_sgn_cvec(n,&Xk,&Xk); 
      }
    }
    if(conv==CHPEIG_DIVERGENT){
      // terminate
      done=1;
    }else if(conv==CHPEIG_CONVERGENT){
      // convergent
      kfalse=iceig_1pair_krawczyk(n,E_K,A,LDA,&Xk,Lambda[k],debug-1);
      cvec_clone_cvec(n,&COL(XE,k,LDXE),E_K);
      cclone_c(LE[k],E_K[n]);
      rmax_max_absc_cvec(XEmax,n,&COL(XE,k,LDXE)); // absolute error
      rmax_absc_c(LEmax,LE[k]); // absolute error
      rmax_absc_c(L,Lambda[k]); rdiv_2exp(LEmaxRel,LEmax,rget_exp(L)); // relative error
      if(!kfalse && rget_exp(XEmax)<-prec_verify && rget_exp(LEmaxRel)<-prec_verify){
	conv=CHPEIG_CONVERGENT; msg='o';
      }else if(!kfalse && rget_exp(XEmax)<-prec_verify && rget_exp(LEmax)<-prec_verify && ic_in_icpm(Lambda[k],Lambda[k],LE[k])){
	conv=CHPEIG_CONVERGENT; msg='0';
      }else{
	conv=CHPEIG_RECOMPUTE; msg='x';
      }
      if(conv==CHPEIG_RECOMPUTE){
	(*prec)=get_next_prec(*prec);
	(*kprec)=get_next_prec(*prec);
	cmat_round(n,LDX,X,LDX,(*prec));
	cmat_round(n,LDXE,XE,LDXE,(*kprec));
	cvec_round_cvec(n,Lambda,(*prec));
	cvec_round_cvec(n,LE,(*kprec));
	cmat_round(LDQ,n,Q,LDQ,(*prec));
	cmat_round(LDH,n,H,LDH,(*prec));
	rvec_round_rvec(n,alpha,(*prec));
	cvec_round_cvec(n,z,(*prec));
	rround(E,*prec);
	rround(L,(*prec));
	cvec_round_cvec(n+1,E_K,(*kprec));
	rround(XEmax,(*kprec));
	rround(LEmax,(*kprec)); 
	rround(LEmaxRel,(*kprec)); 
      }
      if(debug>=1){
	if(msg=='x'){ print_red();   mpfr_printf(" failed  LE=%8.1Re LEr=%8.1Re XE=%8.1Re [%c]",LEmax,LEmaxRel,XEmax,msg); print_reset(); printf("\n"); }
	else        { print_green(); mpfr_printf(" success LE=%8.1Re LEr=%8.1Re XE=%8.1Re [%c]",LEmax,LEmaxRel,XEmax,msg); print_reset(); printf("\n"); }
      }
    }else{ ERROR_AT; LIBIS_FAIL(); }
    // continue if succeeded and not done
    if(conv==CHPEIG_CONVERGENT){
      chouseholder(n,0,k,k,&Hk,alpha[k],H,LDH,alpha,&Xk); // create R and create Householder vector and normalize constant
      chouseholder_right(n,n,Q,LDH,Q,LDH,k,&Hk,alpha[k]); // Q=Q*H; H=I-alpha*h*h'
    }else if(conv==CHPEIG_RECOMPUTE){
      // restart
      k=-1;
      cmat_set_eye(n,n,Q,LDQ); // Q=eye(n)
    }else{ ERROR_AT; LIBIS_FAIL(); }
  }
  // failed?
  if(done){
    k--;
    cmat_set_zeros(n,n-k,&Xk,LDX);
    cvec_set_zeros(n-k,&Lambda[k]);
  }
  ret=k;
  if(debug>1){
    if(done) printf("[%s] failed.\n",fname); else printf("[%s] succeeded.\n",fname);
    printf("[%s] computed vetros is %d.\n",fname,k);
    printf("[%s] total trials is %d.\n",fname,t);
    printf("[%s] sum of iterations is %d.\n",fname,itr);
    printf("[%s] average of iterations is %.2f.\n",fname,(double)itr/n);
  }
  // free
  Q=cmat_free(LDQ,n,Q);
  H=cmat_free(LDH,n,H);
  E_K=cvec_free(n+1,E_K);
  z=cvec_free(n,z); 
  alpha=rvec_free(n,alpha);
  E=rmfree(E);
  L=rmfree(L);
  XEmax=rmfree(XEmax);
  LEmax=rmfree(LEmax);
  LEmaxRel=rmfree(LEmaxRel);
  // done 
  return ret;
}

//EOF
