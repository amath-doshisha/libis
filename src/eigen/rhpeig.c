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
#include"is_rmat.h"
#include"is_rsolve.h"
#include"is_reig.h"
#include"is_rhshldr.h"
#include"is_rhpeig.h"
#include"mt19937ar.h"

// enum { RHPEIG_NONE=0, RHPEIG_CONVERGENT, RHPEIG_DIVERGENT, RHPEIG_SINGULAR, RHPEIG_NUM };
const char *rhpeig_str[]={ "    ", "conv", "divr", "sing", NULL };

/**
 @if en
 @brief Form the eigenpair Jacobian A − λI − x wᵀ/C.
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
 libis_rhpeig_jacobi_mat(n, JM, LDJM, A, LDA, x, w, lambda, C);
 @endcode
 @see libis_rallocate_prec(), libis_rmat_get_prec_max(), libis_rmat_diag_sub_r(), libis_rinv_r(), libis_rneg_r()
 @else
 @brief 固有対のヤコビ行列 A − λI − x wᵀ/C を構成。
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
 libis_rhpeig_jacobi_mat(n, JM, LDJM, A, LDA, x, w, lambda, C);
 @endcode
 @see libis_rallocate_prec(), libis_rmat_get_prec_max(), libis_rmat_diag_sub_r(), libis_rinv_r(), libis_rneg_r()
 @endif
 */
void libis_rhpeig_jacobi_mat(int n, rmulti **JM, int LDJM, rmulti **A, int LDA, rmulti **x, rmulti **w, rmulti *lambda, rmulti *C)
{
  rmulti *a=NULL;
  a=libis_rallocate_prec(libis_rmat_get_prec_max(n,n,JM,LDJM));
  libis_rmat_diag_sub_r(n,n,JM,LDJM,A,LDA,lambda); // JM=A-lambda*I
  libis_rinv_r(a,C); libis_rneg_r(a,a);                      // a=-1/C
  libis_rmat_rank1op(n,n,JM,LDJM,JM,LDJM,a,x,w);   // JM=A-lambda*I-(1/C)*x*w'
  a=libis_rmfree(a);
}

enum { RHPEIG_STATUS_PRE=0, RHPEIG_STATUS_CONV, RHPEIG_STATUS_END };
const char *rhpeig_status[]={" ", "o", "." };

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
 @return Iteration status from the RHPEIG constants.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Failure path: LIBIS_FAIL.
 @code{.c}
 int result = libis_rhpeig_1pair(n, x, lambda, E, Step, A, LDA, z, debug);
 @endcode
 @see mpfr_printf(), libis_rvec_get_prec_max(), libis_rget_prec(), libis_rvec_allocate_prec(), libis_rmat_allocate_prec()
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
 @return RHPEIG の定数で表す反復状態。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = libis_rhpeig_1pair(n, x, lambda, E, Step, A, LDA, z, debug);
 @endcode
 @see mpfr_printf(), libis_rvec_get_prec_max(), libis_rget_prec(), libis_rvec_allocate_prec(), libis_rmat_allocate_prec()
 @endif
 */
int libis_rhpeig_1pair(int n, rmulti **x, rmulti *lambda, rmulti *E, int *Step, rmulti **A, int LDA, rmulti **z, int debug)
{
#define PUT_1PAIR { mpfr_printf("[%s] status=%s done=%s step=%03d lambda=%+.16Re  E=%.0Re eta=%.0Re mu=%.0Re\n",fname,rhpeig_status[status],rhpeig_str[done],step,lambda,E,eta,mu); }
  char fname[]="libis_rhpeig_1pair";
  int p0,p1,prec,status=RHPEIG_STATUS_PRE,step=0,step_max=0,info=-1,done=0,LDJM;
  rmulti **w=NULL,**F=NULL,**JM=NULL,*C=NULL;
  rmulti *eps=NULL,*eps_half=NULL,*eta=NULL,*eta0=NULL,*mu=NULL;
  // precision
  p0=libis_rvec_get_prec_max(n,x);
  p1=libis_rget_prec(lambda);
  prec=MAX2(p0,p1);
  // allocation
  w=libis_rvec_allocate_prec(n,prec);
  F=libis_rvec_allocate_prec(n,prec);
  LDJM=n; JM=libis_rmat_allocate_prec(LDJM,n,prec);
  C=libis_rallocate_prec(prec);
  eta=libis_rallocate_prec(prec);
  eta0=libis_rallocate_prec(prec);
  mu=libis_rallocate_prec(prec);
  eps=libis_rmepsilon(prec);
  eps_half=libis_rmepsilon(prec/2);
  // constants
  libis_rset_nan(eta); libis_rset_nan(eta0); libis_rset_nan(mu);
  step_max=RHPEIG_STEP_MAX;  
  libis_rvec_mul_rmat_t_rvec(n,n,w,A,LDA,z); // w=A'*z
  if(debug>=1){
    mpfr_printf("[%s] prec=%d\n",fname,prec);
    mpfr_printf("[%s] eps=%.1Re=2^%d\n",fname,eps,libis_rget_exp(eps)-1);
    mpfr_printf("[%s] eps_half=%.1Re=2^%d\n",fname,eps_half,libis_rget_exp(eps_half)-1);
    mpfr_printf("[%s] step_max=%d\n",fname,step_max);
  }
  // initial vector
  step=0;
  libis_rvec_normalize_sgn_rvec(n,x,x);          // x=x/sqrt(x'*x)
  libis_rinnprod_rvec_rvec(C,n,z,x);              // C=z'*x
  libis_rinnprod_rvec_rvec(lambda,n,w,x);         // lambda=w'*x
  libis_rdiv_rr(lambda,lambda,C);              // lambda=(w'*x)/C
  libis_reig_residual(n,F,A,LDA,x,lambda);  // F=A*x-lambda*x
  libis_rmax_abs_rvec(E,n,F);                // E=max(abs(F))
  if(libis_ris_zero(E)) { done=RHPEIG_CONVERGENT; } else { done=RHPEIG_NONE; } // convergent or not?
  if(debug>0) { PUT_1PAIR; }
  // compute
  step=1;
  while(done==RHPEIG_NONE){
    libis_rhpeig_jacobi_mat(n,JM,LDJM,A,LDA,x,w,lambda,C); // JM=A-lambda*I-x*w'/C
    libis_rsolve_lu(n,1,F,n,JM,LDJM,&info);                // F=JM\F;
    if(info<0)      { ERROR_EXIT("Error in libis_rhpeig_1pair(), libis_rsolve, info=%d.\n",info); }
    else if(info>0) { done=RHPEIG_SINGULAR; }
    else{
      libis_rmax_abs_rvec(eta,n,F);              // eta=max(abs(F))
      libis_rvec_sub_rvec_rvec(n,x,x,F);                  // x=x-F
      libis_rvec_normalize_sgn_rvec(n,x,x);          // x=x/sqrt(x'*x)
      libis_rinnprod_rvec_rvec(C,n,z,x);              // C=z'*x
      libis_rinnprod_rvec_rvec(lambda,n,w,x);         // lambda=w'*x
      libis_rdiv_rr(lambda,lambda,C);              // lambda=(w'*x)/C
      libis_reig_residual(n,F,A,LDA,x,lambda);  // F=A*x-lambda*x
      libis_rmax_abs_rvec(E,n,F);                // E=max(abs(F))
    }
    if(done!=RHPEIG_NONE) break;
    if(mpfr_zero_p(eta) && mpfr_zero_p(E)){ done=RHPEIG_CONVERGENT; break; }
    if(mpfr_zero_p(eta0)) mpfr_set_inf(mu,1);
    else { libis_rdiv_rr(mu,eta,eta0); libis_rmul_rd(mu,mu,2); }   // mu=2*eta/eta0
    if     (status==RHPEIG_STATUS_PRE && libis_lt_rr(eta,eps_half)){ status=RHPEIG_STATUS_CONV; } // start to convergent
    else if(status==RHPEIG_STATUS_CONV && libis_gt_rd(mu,1.0))  { status=RHPEIG_STATUS_END; }  // end to convergent
    else if(status==RHPEIG_STATUS_CONV && (libis_ris_zero(E) || (long long)libis_rget_exp(E)-libis_rget_exp(lambda)<=1LL-prec)){ status=RHPEIG_STATUS_END; }  // end to convergent
    if     (status==RHPEIG_STATUS_END)                     { done=RHPEIG_CONVERGENT; }    // convergent or not?
    else if(step>=step_max)   { done=RHPEIG_DIVERGENT; }     // divergent or not?
    if(debug>0) { PUT_1PAIR; }
    if(done==RHPEIG_NONE) { step++; libis_rset_r(eta0,eta); }  // next step
  }
  // free
  if(!libis_ris_number(lambda) || !libis_ris_number(E) ||
     !libis_rvec_is_number(n,x) || !libis_rvec_is_number(n,F)) done=RHPEIG_DIVERGENT;
  w=libis_rvec_free(n,w);
  F=libis_rvec_free(n,F);
  JM=libis_rmat_free(LDJM,n,JM);
  C=libis_rmfree(C);
  eta=libis_rmfree(eta);
  eta0=libis_rmfree(eta0);
  mu=libis_rmfree(mu);
  eps=libis_rmfree(eps);
  eps_half=libis_rmfree(eps_half);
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
 int result = libis_rhpeig(n, X, LDX, Lambda, A, LDA, debug);
 @endcode
 @see libis_rvec_get_prec_max(), libis_rmat_get_prec_max(), libis_rmat_allocate_prec(), libis_rvec_allocate_prec(), libis_rallocate_prec()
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
 int result = libis_rhpeig(n, X, LDX, Lambda, A, LDA, debug);
 @endcode
 @see libis_rvec_get_prec_max(), libis_rmat_get_prec_max(), libis_rmat_allocate_prec(), libis_rvec_allocate_prec(), libis_rallocate_prec()
 @endif
 */
int libis_rhpeig(int n, rmulti **X, int LDX, rmulti **Lambda, rmulti **A, int LDA, int debug)
{
#define Qk COL(Q,k,LDQ)
#define Xk COL(X,k,LDX)
#define Hk COL(H,k,LDH)
  char msg,fname[]="libis_rhpeig";
  int p0=0,p1=0,prec=53,ret=0,conv,t,k,step,LDQ,LDH,fail,info=0,done,fail_max,itr=0;
  rmulti **z=NULL,**Q=NULL,**H=NULL;
  rmulti **alpha=NULL,*E=NULL;
  // precision
  p0=libis_rvec_get_prec_max(n,Lambda);
  p1=libis_rmat_get_prec_max(n,n,X,LDX);
  prec=MAX2(p0,p1);
  // allocation
  LDQ=n; Q=libis_rmat_allocate_prec(LDQ,n,prec);
  LDH=n; H=libis_rmat_allocate_prec(LDH,n,prec);
  alpha=libis_rvec_allocate_prec(n,prec);
  z=libis_rvec_allocate_prec(n,prec);
  E=libis_rallocate_prec(prec);
  // constants
  fail_max=n;
  if(debug>1){
    printf("[%s] matrix size is %d.\n",fname,n);
    printf("[%s] max of fails is %d.\n",fname,fail_max);
  }
  // init 
  if(libis_rmat_has_nan(n,n,X,LDX)){ libis_rmat_set_nan(n,n,X,LDX); }
  libis_rmat_set_zeros(n,n,H,LDH);
  libis_rvec_set_zeros(n,Lambda);
  libis_rvec_set_zeros(n,alpha);
  libis_rmat_set_eye(n,n,Q,LDQ);
  // initialize MT
  libis_init_genrand(0);
  // loop
  t=0; done=0;
  for(k=0; !done && k<n; k++){
    libis_rvec_copy_rvec(n,z,&Qk);                                                    // set normal vector z as Q(:,k).
    if(libis_rvec_has_nan(n,&Xk)){
      if(k==0){ libis_rvec_set_rand(n,&Xk,2,-1); libis_rvec_normalize_sgn_rvec(n,&Xk,&Xk); } // set initial vector X(:,k) as unit random vector if k=0.
      else    { libis_rvec_copy_rvec(n,&Xk,z); }                                       // set initial vector X(:,k) as z if k!=0.
    }
    fail=0; conv=0; libis_rset_one(E);
    for(fail=0; !conv && fail<fail_max; fail++){
      info=libis_rhpeig_1pair(n,&Xk,Lambda[k],E,&step,A,LDA,z,debug>0 ? debug-1 : 0); // compute one of eigenpairs
      t++;
      itr+=step;
      if(info==RHPEIG_CONVERGENT) { conv=1; msg='o'; } // convergent
      else                        { conv=0; msg='x'; } // divergent
      if(debug>0){
	if(msg=='x' && fail==fail_max-1) libis_print_light_red(); else if(msg=='x') libis_print_red(); else libis_print_green();
	mpfr_printf("[%s] trial=%03d %03d/%03d [%c] ",fname,t,k+1,n,msg);
	if(msg=='x') mpfr_printf("fail=%03d ",fail+1); else printf("         ");
	mpfr_printf("step=%03d log2(E)=%+6.1f lambda=%+.16Re\n",step,log(fabs(libis_rget_d(E)))/log(2),Lambda[k]);
	libis_print_reset();
      }
      if(!conv) { libis_rvec_set_rand(n,&Xk,2,-1); libis_rvec_normalize_sgn_rvec(n,&Xk,&Xk); } // reset initial vector X(:,k) as unit random vector
    }
    if(!conv){ done=1; }
    if(!done){
      libis_rhouseholder(n,0,k,k,&Hk,alpha[k],H,LDH,alpha,&Xk); // create R and create Householder vector and normalize constant
      libis_rhouseholder_right(n,n,Q,LDH,Q,LDH,k,&Hk,alpha[k]); // Q=Q*H; H=I-alpha*h*h'
    }
  }
  if(done){
    k--;
    libis_rmat_set_zeros(n,n-k,&Xk,LDX);
    libis_rvec_set_zeros(n-k,&Lambda[k]);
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
  Q=libis_rmat_free(LDQ,n,Q);
  H=libis_rmat_free(LDH,n,H);
  z=libis_rvec_free(n,z);
  alpha=libis_rvec_free(n,alpha);
  E=libis_rmfree(E);
  // done 
  return ret;
}


//EOF
