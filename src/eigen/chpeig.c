/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<limits.h>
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

#define RA(X,P) ((X)=libis_rallocate_prec(prec))
#define RF(X)   ((X)=libis_rmfree(X))
#define CA(X,P) ((X)=libis_callocate_prec(prec))
#define CF(X)   ((X)=libis_cmfree(X))
#define RVA(X,N,P){ X=libis_rvec_allocate_prec(N,P); }
#define RVF(X,N)  { X=libis_rvec_free(N,X); }
#define CVA(X,N,P){ X=libis_cvec_allocate_prec(N,P); }
#define CVF(X,N)  { X=libis_cvec_free(N,X); }

/////////////////////////////////////////////////////////

// enum { CHPEIG_NONE=0, CHPEIG_CONVERGENT, CHPEIG_DIVERGENT, CHPEIG_SINGULAR, CHPEIG_RECOMPUTE, CHPEIG_NUM };
const char *chpeig_str[]={ "    ", "conv", "divr", "sing", NULL };

/**
 @if en
 @brief Form the eigenpair Jacobian A − λI − x wᴴ/C.
 @param[in] n Dimension n.
 @param[out] JM Storage for the n-by-n Jacobian.
 @param[in] LDJM Leading dimension in elements.
 @param[in] A Square matrix of order n.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Candidate eigenvector of length n.
 @param[in] w Vector of length n used in the rank-one correction.
 @param[in] lambda Candidate eigenvalue.
 @param[in] C Nonzero divisor of the rank-one term.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_chpeig_jacobi_mat(n, JM, LDJM, A, LDA, x, w, lambda, C);
 @endcode
 @see libis_callocate_prec(), libis_cmat_get_prec_max(), libis_cmat_diag_sub_c(), libis_cinv_c(), libis_cneg_c()
 @else
 @brief 固有対のヤコビ行列 A − λI − x wᴴ/C を構成。
 @param[in] n 寸法 n。
 @param[out] JM n 行 n 列のヤコビ行列の格納先。
 @param[in] LDJM 格納寸法（要素単位）。
 @param[in] A n 次正方行列。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ n の固有ベクトル候補。
 @param[in] w 階数 1 の補正に用いる長さ n のベクトル。
 @param[in] lambda 固有値候補。
 @param[in] C 階数 1 の項の非零の分母。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_chpeig_jacobi_mat(n, JM, LDJM, A, LDA, x, w, lambda, C);
 @endcode
 @see libis_callocate_prec(), libis_cmat_get_prec_max(), libis_cmat_diag_sub_c(), libis_cinv_c(), libis_cneg_c()
 @endif
 */
void libis_chpeig_jacobi_mat(int n, cmulti **JM, int LDJM, cmulti **A, int LDA, cmulti **x, cmulti **w, cmulti *lambda, cmulti *C)
{
  cmulti *a=NULL;
  a=libis_callocate_prec(libis_cmat_get_prec_max(n,n,JM,LDJM));
  libis_cmat_diag_sub_c(n,n,JM,LDJM,A,LDA,lambda); // JM=A-lambda*I
  libis_cinv_c(a,C); libis_cneg_c(a,a);                      // a=-1/C
  libis_cmat_rank1op(n,n,JM,LDJM,JM,LDJM,a,x,w);   // JM=A-lambda*I-(1/C)*x*w'
  a=libis_cmfree(a);
}

enum { CHPEIG_STATUS_PRE=0, CHPEIG_STATUS_CONV, CHPEIG_STATUS_END };
const char *chpeig_status[]={" ", "o", "." };

// hyperplane constrained method for a pair
/**
 @if en
 @brief Refine a single eigenpair and report the iteration number. Pass initialized storage for lambda. Its precision is used and the initial eigenvalue is computed from x.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[out] lambda Refined eigenvalue. Its storage precision contributes to the working precision.
 @param[out] E Maximum absolute entry of the final residual vector.
 @param[out] Step One-based iteration number. Also 1 if the initial residual is zero.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] z Length n. Its inner product with the normalized iterate must be nonzero.
 @param[in] debug Diagnostic verbosity.
 @return Iteration status from the CHPEIG constants.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Failure path: LIBIS_FAIL.
 @code{.c}
 int result = libis_chpeig_1pair(n, x, lambda, E, Step, A, LDA, z, debug);
 @endcode
 @see mpfr_printf(), libis_cvec_get_prec_max(), libis_cget_prec(), libis_cmat_allocate_prec(), libis_rmepsilon()
 @else
 @brief 一つの固有対を改良し反復番号を記録。 lambda は初期化済み領域を渡す。精度を参照し、初期固有値は x から求める。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] lambda 改良した固有値。格納先の精度を作業精度の決定に使う。
 @param[out] E 最終残差ベクトルの各成分の絶対値の最大値。
 @param[out] Step 1 始まりの反復番号。初期残差が零の場合も 1。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] z 長さ n。正規化した反復ベクトルとの内積は非零とする。
 @param[in] debug 診断出力の詳細度。
 @return CHPEIG の定数で表す反復状態。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = libis_chpeig_1pair(n, x, lambda, E, Step, A, LDA, z, debug);
 @endcode
 @see mpfr_printf(), libis_cvec_get_prec_max(), libis_cget_prec(), libis_cmat_allocate_prec(), libis_rmepsilon()
 @endif
 */
int libis_chpeig_1pair(int n, cmulti **x, cmulti *lambda, rmulti *E, int *Step, cmulti **A, int LDA, cmulti **z, int debug)
{
#define PUT_1PAIR { mpfr_printf("[%s] status=%s done=%s step=%03d lambda=%+.16Re %+.16Re  E=%.0Re eta=%.0Re mu=%.0Re\n",fname,chpeig_status[status],chpeig_str[done],step,C_R(lambda),C_I(lambda),E,eta,mu); }
  char fname[]="libis_chpeig_1pair";
  int p0,p1,prec,status=CHPEIG_STATUS_PRE,step=0,step_max=0,info=-1,done=0,LDJM;
  cmulti **w=NULL,**F=NULL,**JM=NULL,*C=NULL;
  rmulti *eps=NULL,*eps_half=NULL,*eta=NULL,*eta0=NULL,*mu=NULL;
  // precision
  p0=libis_cvec_get_prec_max(n,x);
  p1=libis_cget_prec(lambda);
  prec=MAX2(p0,p1);
  // allocation
  LDJM=n; JM=libis_cmat_allocate_prec(LDJM,n,prec);
  CVA(w,n,prec); CVA(F,n,prec); CA(C,prec); RA(eta,prec); RA(eta0,prec); RA(mu,prec);
  eps=libis_rmepsilon(prec); eps_half=libis_rmepsilon(prec*0.4);
  // constants
  libis_rset_nan(eta); libis_rset_nan(eta0); libis_rset_nan(mu);
  step_max=CHPEIG_STEP_MAX;
  libis_cvec_mul_cmat_ct_cvec(n,n,w,A,LDA,z); // w=A'*z
  if(debug>=1){
    mpfr_printf("[%s] prec=%d\n",fname,prec);
    mpfr_printf("[%s] eps=%.1Re=2^%d\n",fname,eps,libis_rget_exp(eps)-1);
    mpfr_printf("[%s] eps_half=%.1Re=2^%d\n",fname,eps_half,libis_rget_exp(eps_half)-1);
    mpfr_printf("[%s] step_max=%d\n",fname,step_max);
  }
  // initial vector
  step=0;
  libis_cvec_normalize_sgn_cvec(n,x,x);           // x=x/sqrt(x'*x)
  libis_cinnprod_cvec_cvec(C,n,z,x);               // C=z'*x
  libis_cinnprod_cvec_cvec(lambda,n,w,x);          // lambda=w'*x
  libis_cdiv_cc(lambda,lambda,C);               // lambda=(w'*x)/C
  libis_ceig_residual(n,F,A,LDA,x,lambda);   // F=A*x-lambda*x
  libis_rmax_abs_cvec(E,n,F);                 // E=max(abs(F))
  if(libis_ris_zero(E)){ done=CHPEIG_CONVERGENT; } // convergent?
  else { done=CHPEIG_NONE; }                 // not convergent?
  if(debug>=1) { PUT_1PAIR; }
  // compute
  step=1;
  while(done==CHPEIG_NONE){
    libis_chpeig_jacobi_mat(n,JM,LDJM,A,LDA,x,w,lambda,C); // JM=A-lambda*I-x*w'/C
    libis_csolve_lu(n,1,F,n,JM,LDJM,&info);                // F=JM\F;
    if(info<0)      { ERROR_EXIT("Error in libis_chpeig_1pair(), libis_csolve, info=%d.\n",info); }
    else if(info>0) { done=CHPEIG_SINGULAR; }
    else{
      libis_rmax_abs_cvec(eta,n,F);             // eta=max(abs(F))
      libis_cvec_sub_cvec_cvec(n,x,x,F);                 // x=x-F
      libis_cvec_normalize_sgn_cvec(n,x,x);         // x=x/sqrt(x'*x)
      libis_cinnprod_cvec_cvec(C,n,z,x);             // C=z'*x
      libis_cinnprod_cvec_cvec(lambda,n,w,x);        // lambda=w'*x
      libis_cdiv_cc(lambda,lambda,C);             // lambda=(w'*x)/C
      libis_ceig_residual(n,F,A,LDA,x,lambda); // F=A*x-lambda*x
      libis_rmax_abs_cvec(E,n,F);               // E=max(abs(F))
    }
    if(done!=CHPEIG_NONE) break;
    if(mpfr_zero_p(eta) && mpfr_zero_p(E)){ done=CHPEIG_CONVERGENT; break; }
    if(mpfr_zero_p(eta0)) mpfr_set_inf(mu,1);
    else { libis_rdiv_rr(mu,eta,eta0); libis_rmul_rd(mu,mu,2); }  // mu=2*eta/eta0
    if     (status==CHPEIG_STATUS_PRE && libis_lt_rr(eta,eps_half)){ status=CHPEIG_STATUS_CONV; } // start to convergent
    else if(status==CHPEIG_STATUS_CONV && libis_gt_rd(mu,1.0))  { status=CHPEIG_STATUS_END; }  // end to convergent
    else if(status==CHPEIG_STATUS_CONV && (libis_ris_zero(E) || (long long)libis_rget_exp(E)-libis_cget_exp(lambda)<=1LL-prec)){ status=CHPEIG_STATUS_END; }  // end to convergent
    if     (status==CHPEIG_STATUS_END){ done=CHPEIG_CONVERGENT; }    // convergent or not?
    else if(step>=step_max)   { done=CHPEIG_DIVERGENT; }     // divergent or not?
    if(debug>0) { PUT_1PAIR; }
    if(done==CHPEIG_NONE) { step++; libis_rset_r(eta0,eta); } // next step
  }
  // free
  if(!libis_cis_number(lambda) || !libis_ris_number(E) ||
     !libis_cvec_is_number(n,x) || !libis_cvec_is_number(n,F)) done=CHPEIG_DIVERGENT;
  w=libis_cvec_free(n,w);
  F=libis_cvec_free(n,F);
  JM=libis_cmat_free(LDJM,n,JM);
  CF(C); RF(eta); RF(eta0); RF(mu); RF(eps); RF(eps_half);
  // done
  (*Step)=step;
  return done;
}

/**
 @if en
 @brief Iteratively extract eigenpairs.
 @param[in] n Dimension n.
 @param[in,out] X Starting vectors and results. Any NaN triggers reinitialization of all columns.
 @param[in] LDX Leading dimension in elements.
 @param[out] Lambda Eigenvalue storage for n entries.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] debug Diagnostic verbosity.
 @return Final pair count k. Do not assume a full basis.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @note Resets the random generator. Use only the first k output columns and eigenvalues.
 @code{.c}
 int result = libis_chpeig(n, X, LDX, Lambda, A, LDA, debug);
 @endcode
 @see libis_cvec_get_prec_max(), libis_cmat_get_prec_max(), libis_cmat_allocate_prec(), libis_rvec_allocate_prec(), libis_cvec_allocate_prec()
 @else
 @brief 反復により固有対を抽出。
 @param[in] n 寸法 n。
 @param[in,out] X 初期近似と結果。NaN があれば全列を初期化し直す。
 @param[in] LDX 格納寸法（要素単位）。
 @param[out] Lambda 固有値 n 個の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] debug 診断出力の詳細度。
 @return 最終組数 k。全基底が得られるとは限らない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @note 乱数生成器を再初期化する。出力の先頭 k 列と固有値 k 個のみを使用する。
 @code{.c}
 int result = libis_chpeig(n, X, LDX, Lambda, A, LDA, debug);
 @endcode
 @see libis_cvec_get_prec_max(), libis_cmat_get_prec_max(), libis_cmat_allocate_prec(), libis_rvec_allocate_prec(), libis_cvec_allocate_prec()
 @endif
 */
int libis_chpeig(int n, cmulti **X, int LDX, cmulti **Lambda, cmulti **A, int LDA, int debug)
{
#define Qk COL(Q,k,LDQ)
#define Xk COL(X,k,LDX)
#define Hk COL(H,k,LDH)
  char msg,fname[]="libis_chpeig";
  int p0,p1,prec,ret=0,conv,t,k,step,LDQ,LDH,fail,info=0,done,fail_max,itr=0;
  cmulti **z=NULL,**Q=NULL,**H=NULL;
  rmulti **alpha=NULL,*E=NULL;
  // precision
  p0=libis_cvec_get_prec_max(n,Lambda);
  p1=libis_cmat_get_prec_max(n,n,X,LDX);
  prec=MAX2(p0,p1);
  // allocation
  LDQ=n; Q=libis_cmat_allocate_prec(LDQ,n,prec);
  LDH=n; H=libis_cmat_allocate_prec(LDH,n,prec);
  alpha=libis_rvec_allocate_prec(n,prec);
  z=libis_cvec_allocate_prec(n,prec);
  E=libis_rallocate_prec(prec);
  // constants
  fail_max=n;
  if(debug>1){
    printf("[%s] matrix size is %d.\n",fname,n);
    printf("[%s] max of fails is %d.\n",fname,fail_max);
  }
  // init 
  if(libis_cmat_has_nan(n,n,X,LDX)){ libis_cmat_set_nan(n,n,X,LDX); }
  libis_cmat_set_zeros(n,n,H,LDH);
  libis_cvec_set_zeros(n,Lambda);
  libis_rvec_set_zeros(n,alpha);
  libis_cmat_set_eye(n,n,Q,LDQ);
  // initialize MT
  libis_init_genrand(0);
  // loop
  t=0; done=0;
  for(k=0; !done && k<n; k++){
    libis_cvec_copy_cvec(n,z,&Qk);                                                      // set normal vector z as Q(:,k).
    if(libis_cvec_has_nan(n,&Xk)){
      if(k==0) { libis_cvec_set_rand(n,&Xk,2,-1); libis_cvec_normalize_sgn_cvec(n,&Xk,&Xk); } // set initial vector X(:,k) as unit random vector if k=0.
      else     { libis_cvec_copy_cvec(n,&Xk,z); }                                       // set initial vector X(:,k) as z if k!=0.
    }
    fail=0; conv=0; libis_rset_d(E,1);
    for(fail=0; !conv && fail<fail_max; fail++){
      info=libis_chpeig_1pair(n,&Xk,Lambda[k],E,&step,A,LDA,z,debug>0 ? debug-1 : 0); // compute one of eigenpairs
      t++;
      itr+=step;
      if(info==CHPEIG_CONVERGENT) { conv=1; msg='o'; } // convergent
      else                        { conv=0; msg='x'; } // divergent
      if(debug>0){
	if(msg=='x' && fail==fail_max-1) libis_print_light_red(); else if(msg=='x') libis_print_red(); else libis_print_green();
	mpfr_printf("[%s] trial=%03d %03d/%03d [%c] ",fname,t,k+1,n,msg);
	if(msg=='x') mpfr_printf("fail=%03d ",fail+1); else printf("         ");
	mpfr_printf("step=%03d log2(E)=%+6.1f lambda=%+.16Re %+.16Re\n",step,log(fabs(libis_rget_d(E)))/log(2),C_R(Lambda[k]),C_I(Lambda[k]));
	libis_print_reset();
      }
      if(!conv) { libis_cvec_set_rand(n,&Xk,2,-1); libis_cvec_normalize_sgn_cvec(n,&Xk,&Xk); } // reset initial vector X(:,k) as unit random vector
    }
    if(!conv){ done=1; }
    if(!done){
      libis_chouseholder(n,0,k,k,&Hk,alpha[k],H,LDH,alpha,&Xk); // create R and create Householder vector and normalize constant
      libis_chouseholder_right(n,n,Q,LDH,Q,LDH,k,&Hk,alpha[k]); // Q=Q*H; H=I-alpha*h*h'
    }
  }
  if(done){
    k--;
    libis_cmat_set_zeros(n,n-k,&Xk,LDX);
    libis_cvec_set_zeros(n-k,&Lambda[k]);
  }
  ret=k;
  if(debug>1){
    if(done) printf("[%s] failed.\n",fname); else printf("[%s] succeeded.\n",fname);
    printf("[%s] computed eigenvectors is %d.\n",fname,k);
    printf("[%s] total trials is %d.\n",fname,t);
    printf("[%s] sum of iterations is %d.\n",fname,itr);
    printf("[%s] average of iterations is %.2f.\n",fname,(double)itr/n);
  }
  // free
  Q=libis_cmat_free(LDQ,n,Q);
  H=libis_cmat_free(LDH,n,H);
  z=libis_cvec_free(n,z);
  alpha=libis_rvec_free(n,alpha);
  E=libis_rmfree(E);
  // done 
  return ret;
}

/**
 @if en
 @brief Select 53 bits for prec ≤ 24, 128 for 25 to 53, otherwise twice prec capped at INT_MAX.
 @param[in] prec Valid significand precision in bits.
 @return New precision in bits.
 @details The result saturates before integer overflow.
 @code{.c}
 int result = libis_get_next_prec(prec);
 @endcode
 @see chpeig.c
 @else
 @brief prec が 24 以下なら 53、25～53 なら 128、それより大きければ INT_MAX を上限に 2 倍のビット数を選択。
 @param[in] prec 有効な仮数精度（ビット）。
 @return 次の精度（ビット）。
 @details 整数オーバーフローを防ぐため上限で打ち切る。
 @code{.c}
 int result = libis_get_next_prec(prec);
 @endcode
 @see chpeig.c
 @endif
 */
int libis_get_next_prec(int prec)
{
  if     (prec<=24){ return 53; }
  else if(prec<=53){ return 128; }
  else             { return prec>INT_MAX/2 ? INT_MAX : prec*2; }
}

/**
 @if en
 @brief Refine eigenpairs and check their error bounds at the specified precisions.
 @param[in] n Dimension n.
 @param[in,out] X Starting and verified eigenvectors.
 @param[in] LDX Leading dimension in elements.
 @param[out] Lambda Eigenvalue storage for n entries.
 @param[out] XE n by n array of componentwise eigenvector error bounds.
 @param[in] LDXE Leading dimension in elements.
 @param[out] LE n componentwise eigenvalue error bounds.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] prec_verify Requested accuracy in bits for the error tests.
 @param[out] prec Working precision in bits.
 @param[out] kprec Verification precision in bits.
 @param[in] debug Diagnostic verbosity.
 @return Number of verified pairs. After at most eight precision increases, clear unverified columns on failure.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Failure path: LIBIS_FAIL.
 @note Resets the random generator. Use only the first k output columns and eigenvalues.
 @code{.c}
 int result = libis_chpeig_verify(n, X, LDX, Lambda, XE, LDXE, LE, A, LDA, prec_verify, prec, kprec, debug);
 @endcode
 @see libis_cvec_get_prec_max(), libis_cmat_get_prec_max(), libis_get_next_prec(), libis_cmat_allocate_prec(), libis_rvec_allocate_prec()
 @else
 @brief 指定精度で固有対を改良して誤差限界を検査。
 @param[in] n 寸法 n。
 @param[in,out] X 初期近似と検証後の固有ベクトル。
 @param[in] LDX 格納寸法（要素単位）。
 @param[out] Lambda 固有値 n 個の格納先。
 @param[out] XE 固有ベクトルの成分別誤差上限を格納する n 行 n 列の配列。
 @param[in] LDXE 格納寸法（要素単位）。
 @param[out] LE 固有値の成分別誤差上限 n 個。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] prec_verify 誤差判定で要求する精度（ビット）。
 @param[out] prec 計算精度（ビット）。
 @param[out] kprec 検証精度（ビット）。
 @param[in] debug 診断出力の詳細度。
 @return 検証できた固有対の数。精度の引き上げは最大 8 回。失敗時は残りの列をクリアする。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @note 乱数生成器を再初期化する。出力の先頭 k 列と固有値 k 個のみを使用する。
 @code{.c}
 int result = libis_chpeig_verify(n, X, LDX, Lambda, XE, LDXE, LE, A, LDA, prec_verify, prec, kprec, debug);
 @endcode
 @see libis_cvec_get_prec_max(), libis_cmat_get_prec_max(), libis_get_next_prec(), libis_cmat_allocate_prec(), libis_rvec_allocate_prec()
 @endif
 */
int libis_chpeig_verify(int n, cmulti **X, int LDX, cmulti **Lambda, cmulti **XE, int LDXE, cmulti **LE, cmulti **A, int LDA, int prec_verify, int *prec, int *kprec, int debug)
{
#define Qk COL(Q,k,LDQ)
#define Xk COL(X,k,LDX)
#define Hk COL(H,k,LDH)
  char msg,fname[]="libis_chpeig-verify";
  int p0,p1,ret=0,conv,t,k,step,LDQ,LDH,fail,info=0,done,fail_max,itr=0,kfalse=0,increases=0;
  cmulti **z=NULL,**Q=NULL,**H=NULL,**E_K=NULL;
  rmulti **alpha=NULL,*E=NULL,*XEmax=NULL,*LEmax=NULL,*LEmaxRel=NULL,*L=NULL;
  // precision
  p0=libis_cvec_get_prec_max(n,Lambda);
  p1=libis_cmat_get_prec_max(n,n,X,LDX);
  (*prec)=MAX2(p0,p1);
  (*kprec)=libis_get_next_prec(*prec);
  // allocation
  LDQ=n; Q=libis_cmat_allocate_prec(LDQ,n,(*prec));
  LDH=n; H=libis_cmat_allocate_prec(LDH,n,(*prec));
  alpha=libis_rvec_allocate_prec(n,(*prec));
  z=libis_cvec_allocate_prec(n,(*prec));
  E=libis_rallocate_prec(*prec);
  L=libis_rallocate_prec((*prec));
  E_K=libis_cvec_allocate_prec(n+1,(*kprec));
  XEmax=libis_rallocate_prec((*kprec));
  LEmax=libis_rallocate_prec((*kprec));
  LEmaxRel=libis_rallocate_prec((*kprec));
  // constants
  fail_max=n;
  if(debug>1){
    printf("[%s] matrix size is %d.\n",fname,n);
    printf("[%s] max of fails is %d.\n",fname,fail_max);
  }
  // init 
  if(libis_cmat_has_nan(n,n,X,LDX)){ libis_cmat_set_nan(n,n,X,LDX); }
  libis_cmat_set_zeros(n,n,H,LDH);
  libis_cvec_set_zeros(n,Lambda);
  libis_rvec_set_zeros(n,alpha);
  libis_cmat_set_eye(n,n,Q,LDQ);
  // initialize MT
  libis_init_genrand(0);
  // loop
  t=0; done=0;
  for(k=0; !done && k<n; k++){
    libis_cvec_copy_cvec(n,z,&Qk);                                                      // set normal vector z as Q(:,k).
    if(libis_cvec_has_nan(n,&Xk)){
      if(k==0) { libis_cvec_set_rand(n,&Xk,2,-1); libis_cvec_normalize_sgn_cvec(n,&Xk,&Xk); } // set initial vector X(:,k) as unit random vector if k=0.
      else     { libis_cvec_copy_cvec(n,&Xk,z); }                                       // set initial vector X(:,k) as z if k!=0.
    }
    fail=0; conv=CHPEIG_DIVERGENT; libis_rset_d(E,1);
    for(fail=0; conv!=CHPEIG_CONVERGENT && fail<fail_max; fail++){
      info=libis_chpeig_1pair(n,&Xk,Lambda[k],E,&step,A,LDA,z,debug>0 ? debug-1 : 0); // compute one of eigenpairs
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
	if(msg=='x' && fail==fail_max-1) libis_print_light_red(); else if(msg=='x') libis_print_red(); else libis_print_green();
	mpfr_printf("[%s] trial=%03d %03d/%03d [%c] prec=%4d ",fname,t,k+1,n,msg,(*prec));
	if(msg=='x') mpfr_printf("fail=%03d ",fail+1); else printf("         ");
	mpfr_printf("step=%03d F=%8.1Re L=%+18.10Re %+18.10Re",step,E,C_R(Lambda[k]),C_I(Lambda[k]));
	libis_print_reset(); if(msg=='x'){ printf("\n"); }
      }
      if(conv==CHPEIG_DIVERGENT){
        if(fail+1==fail_max || increases++>=8) break;
	// gain prec
	(*prec)=libis_get_next_prec(*prec);
	(*kprec)=libis_get_next_prec(*prec);
	libis_cmat_round(n,n,X,LDX,(*prec));
	libis_cmat_round(n,n,XE,LDXE,(*kprec));
	libis_cvec_round_cvec(n,Lambda,(*prec));
	libis_cvec_round_cvec(n,LE,(*kprec));
	libis_cmat_round(LDQ,n,Q,LDQ,(*prec));
	libis_cmat_round(LDH,n,H,LDH,(*prec));
	libis_rvec_round_rvec(n,alpha,(*prec));
	libis_cvec_round_cvec(n,z,(*prec));
	libis_rround(E,*prec);
	libis_rround(L,(*prec));
	libis_cvec_round_cvec(n+1,E_K,(*kprec));
	libis_rround(XEmax,(*kprec));
	libis_rround(LEmax,(*kprec));
	libis_rround(LEmaxRel,(*kprec));
	// reset initial vector X(:,k) as unit random vector
	libis_cvec_set_rand(n,&Xk,2,-1); libis_cvec_normalize_sgn_cvec(n,&Xk,&Xk);
      }
    }
    if(conv==CHPEIG_DIVERGENT){
      // terminate
      done=1;
    }else if(conv==CHPEIG_CONVERGENT){
      // convergent
      kfalse=libis_iceig_1pair_krawczyk(n,E_K,A,LDA,&Xk,Lambda[k],debug>0 ? debug-1 : 0);
      libis_cvec_clone_cvec(n,&COL(XE,k,LDXE),E_K);
      libis_cclone_c(LE[k],E_K[n]);
      libis_rmax_absc_cvec(XEmax,n,&COL(XE,k,LDXE)); // absolute error
      libis_rmax_absc_c(LEmax,LE[k]); // absolute error
      libis_rmax_absc_c(L,Lambda[k]); libis_rdiv_2exp(LEmaxRel,LEmax,libis_rget_exp(L)); // relative error
      if(!kfalse && (mpfr_zero_p(XEmax) || (long long)libis_rget_exp(XEmax)<-(long long)prec_verify) && (mpfr_zero_p(LEmaxRel) || (long long)libis_rget_exp(LEmaxRel)<-(long long)prec_verify)){
	conv=CHPEIG_CONVERGENT; msg='o';
      }else if(!kfalse && (mpfr_zero_p(XEmax) || (long long)libis_rget_exp(XEmax)<-(long long)prec_verify) && (mpfr_zero_p(LEmax) || (long long)libis_rget_exp(LEmax)<-(long long)prec_verify) && libis_ic_in_icpm(Lambda[k],Lambda[k],LE[k])){
	conv=CHPEIG_CONVERGENT; msg='0';
      }else{
	conv=CHPEIG_RECOMPUTE; msg='x';
      }
      if(conv==CHPEIG_RECOMPUTE){
        if(increases++>=8){ done=1; continue; }
	(*prec)=libis_get_next_prec(*prec);
	(*kprec)=libis_get_next_prec(*prec);
	libis_cmat_round(n,n,X,LDX,(*prec));
	libis_cmat_round(n,n,XE,LDXE,(*kprec));
	libis_cvec_round_cvec(n,Lambda,(*prec));
	libis_cvec_round_cvec(n,LE,(*kprec));
	libis_cmat_round(LDQ,n,Q,LDQ,(*prec));
	libis_cmat_round(LDH,n,H,LDH,(*prec));
	libis_rvec_round_rvec(n,alpha,(*prec));
	libis_cvec_round_cvec(n,z,(*prec));
	libis_rround(E,*prec);
	libis_rround(L,(*prec));
	libis_cvec_round_cvec(n+1,E_K,(*kprec));
	libis_rround(XEmax,(*kprec));
	libis_rround(LEmax,(*kprec));
	libis_rround(LEmaxRel,(*kprec));
      }
      if(debug>=1){
	if(msg=='x'){ libis_print_red();   mpfr_printf(" failed  LE=%8.1Re LEr=%8.1Re XE=%8.1Re [%c]",LEmax,LEmaxRel,XEmax,msg); libis_print_reset(); printf("\n"); }
	else        { libis_print_green(); mpfr_printf(" success LE=%8.1Re LEr=%8.1Re XE=%8.1Re [%c]",LEmax,LEmaxRel,XEmax,msg); libis_print_reset(); printf("\n"); }
      }
    }else{ ERROR_AT; LIBIS_FAIL(); }
    if(done) continue;
    if(conv==CHPEIG_CONVERGENT){
      libis_chouseholder(n,0,k,k,&Hk,alpha[k],H,LDH,alpha,&Xk); // create R and create Householder vector and normalize constant
      libis_chouseholder_right(n,n,Q,LDH,Q,LDH,k,&Hk,alpha[k]); // Q=Q*H; H=I-alpha*h*h'
    }else if(conv==CHPEIG_RECOMPUTE){
      // restart
      k=-1;
      libis_cmat_set_eye(n,n,Q,LDQ); // Q=eye(n)
    }else{ ERROR_AT; LIBIS_FAIL(); }
  }
  // failed?
  if(done){
    k--;
    libis_cmat_set_zeros(n,n-k,&Xk,LDX);
    libis_cvec_set_zeros(n-k,&Lambda[k]);
    libis_cmat_set_zeros(n,n-k,&COL(XE,k,LDXE),LDXE);
    libis_cvec_set_zeros(n-k,&LE[k]);
  }
  ret=k;
  if(debug>1){
    if(done) printf("[%s] failed.\n",fname); else printf("[%s] succeeded.\n",fname);
    printf("[%s] computed eigenvectors is %d.\n",fname,k);
    printf("[%s] total trials is %d.\n",fname,t);
    printf("[%s] sum of iterations is %d.\n",fname,itr);
    printf("[%s] average of iterations is %.2f.\n",fname,(double)itr/n);
  }
  // free
  Q=libis_cmat_free(LDQ,n,Q);
  H=libis_cmat_free(LDH,n,H);
  E_K=libis_cvec_free(n+1,E_K);
  z=libis_cvec_free(n,z);
  alpha=libis_rvec_free(n,alpha);
  E=libis_rmfree(E);
  L=libis_rmfree(L);
  XEmax=libis_rmfree(XEmax);
  LEmax=libis_rmfree(LEmax);
  LEmaxRel=libis_rmfree(LEmaxRel);
  // done 
  return ret;
}

//EOF
