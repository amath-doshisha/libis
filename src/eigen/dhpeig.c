/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<float.h>
#include<stdarg.h>
#include"mt19937ar.h"
#include"is_macros.h"
#include"is_print.h"
#include"is_ivec.h"
#include"is_dvec.h"
#include"is_dmat.h"
#include"is_dsolve.h"
#include"is_deig.h"
#include"is_dhshldr.h"
#include"is_dhpeig.h"

// enum { DHPEIG_NONE=0, DHPEIG_CONVERGENT, DHPEIG_DIVERGENT, DHPEIG_SINGULAR, DHPEIG_NUM };
char *dhpeig_str[]={ "    ", "conv", "divr", "sing", NULL };

// JM=A-lambda*I-x*w'/C
/**
 @if en
 @brief Form the eigenpair Jacobian A − λI − X Wᵀ/C.
 @param[in] n Dimension n.
 @param[out] JM Storage for the n-by-n Jacobian.
 @param[in] LDJM Leading dimension in elements.
 @param[in] A Square matrix of order n.
 @param[in] LDA Leading dimension in elements.
 @param[in] X Candidate eigenvector of length n.
 @param[in] W Vector of length n used in the rank-one correction.
 @param[in] lambda Candidate eigenvalue.
 @param[in] C Nonzero divisor of the rank-one term.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. No return value.
 @code{.c}
 libis_dhpeig_jacobi_mat(n, JM, LDJM, A, LDA, X, W, lambda, C);
 @endcode
 @see libis_dmat_copy(), libis_dmat_diag_sub_scalar(), libis_dmat_rank1op()
 @else
 @brief 固有対のヤコビ行列 A − λI − X Wᵀ/C を構成。
 @param[in] n 寸法 n。
 @param[out] JM n 行 n 列のヤコビ行列の格納先。
 @param[in] LDJM 格納寸法（要素単位）。
 @param[in] A n 次正方行列。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] X 長さ n の固有ベクトル候補。
 @param[in] W 階数 1 の補正に用いる長さ n のベクトル。
 @param[in] lambda 固有値候補。
 @param[in] C 階数 1 の項の非零の分母。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 戻り値なし。
 @code{.c}
 libis_dhpeig_jacobi_mat(n, JM, LDJM, A, LDA, X, W, lambda, C);
 @endcode
 @see libis_dmat_copy(), libis_dmat_diag_sub_scalar(), libis_dmat_rank1op()
 @endif
 */
void libis_dhpeig_jacobi_mat(int n, double *JM, int LDJM, double *A, int LDA, double *X, double *W, double lambda, double C)
{
  libis_dmat_copy(n,n,JM,LDJM,A,LDA);
  libis_dmat_diag_sub_scalar(n,JM,LDJM,lambda);
  libis_dmat_rank1op(n,n,JM,LDJM,(-1.0/C),X,W);
}

enum { DHPEIG_STATUS_PRE=0, DHPEIG_STATUS_CONV, DHPEIG_STATUS_END };
char *dhpeig_status[]={" ", "o", "." };

// hyperplane constrained method for a pair
/**
 @if en
 @brief Refine a single eigenpair and report the iteration number.
 @param[in] n Dimension n.
 @param[in,out] x Initial data and updated result.
 @param[out] lambda Compute the initial estimate from x and store the refined eigenvalue.
 @param[out] E Maximum absolute entry of the final residual vector.
 @param[out] Step One-based iteration number. Also 1 if the initial residual is zero.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] z Length n. Its inner product with the normalized iterate must be nonzero.
 @param[in] debug Diagnostic verbosity.
 @return Iteration status from the DHPEIG constants.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Native floating-point arithmetic uses double. Failure path: LIBIS_FAIL.
 @code{.c}
 int result = libis_dhpeig_1pair(n, x, lambda, E, Step, A, LDA, z, debug);
 @endcode
 @see libis_dvec_allocate(), libis_dmat_allocate(), libis_dvec_mul_dmat_t_dvec(), libis_dvec_normalize_sgn_dvec(), libis_dinnprod_dvec_dvec()
 @else
 @brief 一つの固有対を改良し反復番号を記録。
 @param[in] n 寸法 n。
 @param[in,out] x 初期値と更新後の値。
 @param[out] lambda 初期値は x から計算し、更新した固有値を格納する。
 @param[out] E 最終残差ベクトルの各成分の絶対値の最大値。
 @param[out] Step 1 始まりの反復番号。初期残差が零の場合も 1。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] z 長さ n。正規化した反復ベクトルとの内積は非零とする。
 @param[in] debug 診断出力の詳細度。
 @return DHPEIG の定数で表す反復状態。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 浮動小数点演算は double 精度。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = libis_dhpeig_1pair(n, x, lambda, E, Step, A, LDA, z, debug);
 @endcode
 @see libis_dvec_allocate(), libis_dmat_allocate(), libis_dvec_mul_dmat_t_dvec(), libis_dvec_normalize_sgn_dvec(), libis_dinnprod_dvec_dvec()
 @endif
 */
int libis_dhpeig_1pair(int n, double *x, double *lambda, double *E, int *Step, double *A, int LDA, double *z, int debug)
{
#define PUT_1PAIR { printf("[%s] status=%s done=%s step=%03d lambda=%+.16e  E=2^%+04d eta=2^%+04d=%.0e mu=%.0e\n",fname,dhpeig_status[status],dhpeig_str[done],step,(*lambda),(isfinite(*E) && *E!=0 ? (int)log2(fabs(*E)) : INT_MIN),(isfinite(eta) && eta!=0 ? (int)log2(fabs(eta)) : INT_MIN),eta,mu); }
  char fname[]="libis_dhpeig_1pair";
  int status=DHPEIG_STATUS_PRE,step=0,step_max=0,info=-1,done=0,LDJM;
  double *w=NULL,*F=NULL,*JM=NULL,C;
  double eps,eps_half,eta=0,eta0=0,mu=0;
  // allocation
  w=libis_dvec_allocate(n);
  F=libis_dvec_allocate(n);
  LDJM=n; JM=libis_dmat_allocate(LDJM,n);
  // constants
  eps=pow(2,-53);
  eps_half=pow(2,-26);
  step_max=DHPEIG_STEP_MAX;  
  libis_dvec_mul_dmat_t_dvec(n,n,w,A,LDA,z); // w=A'*z
  if(debug>1){
    printf("[%s] eps=%.1e=2^%d\n",fname,eps,(int)(log(eps)/log(2)));
    printf("[%s] eps_half=%.1e=2^%d\n",fname,eps_half,(int)(log(eps_half)/log(2)));
    printf("[%s] max of itr steps is %d.\n",fname,step_max);
  }
  // initial vector
  step=0;
  libis_dvec_normalize_sgn_dvec(n,x,x);            // x=x/sqrt(x'*x)
  C=libis_dinnprod_dvec_dvec(n,z,x);                    // C=z'*x
  (*lambda)=libis_dinnprod_dvec_dvec(n,w,x)/C;          // lambda=(w'*x)/C
  libis_deig_residual(n,F,A,LDA,x,(*lambda)); // F=A*x-lambda*x;
  (*E)=libis_dnorm_max_dvec(n,F);              // E=max(abs(F));
  if((*E)==0) { done=DHPEIG_CONVERGENT; } else { done=DHPEIG_NONE; } // convergent or not?
  if(debug>0) { PUT_1PAIR; }
  // compute
  step=1;
  while(done==DHPEIG_NONE){
    libis_dhpeig_jacobi_mat(n,JM,LDJM,A,LDA,x,w,(*lambda),C); // JM=A-lambda*I-x*w'/C
    info=libis_dsolve(n,1,F,n,JM,LDJM);                       // F=JM\F;
    if(info<0)      { ERROR_EXIT("Error in libis_dhpeig_1pair(), libis_dsolve, info=%d.\n",info); }
    else if(info>0) { done=DHPEIG_SINGULAR; }
    else{
      eta=libis_dnorm_max_dvec(n,F);               // h=norm_max(F);
      libis_dvec_sub_dvec_dvec(n,x,x,F);               // x=x-F
      libis_dvec_normalize_sgn_dvec(n,x,x);            // x=x/sqrt(x'*x)
      C=libis_dinnprod_dvec_dvec(n,z,x);                    // C=z'*x
      (*lambda)=libis_dinnprod_dvec_dvec(n,w,x)/C;          // lambda=(w'*x)/C
      libis_deig_residual(n,F,A,LDA,x,(*lambda)); // F=A*x-lambda*x;
      (*E)=libis_dnorm_max_dvec(n,F);              // E=max(abs(F));
    }
    if(done!=DHPEIG_NONE) break;
    /* A stationary exact pair needs no ratio of two zero corrections. */
    if(eta==0 && *E==0 && isfinite(*lambda)){ done=DHPEIG_CONVERGENT; break; }
    mu=eta0==0 ? INFINITY : 2*eta/eta0; // mu=2*eta/eta0
    if(status==DHPEIG_STATUS_PRE && eta<eps_half)        { status=DHPEIG_STATUS_CONV; } // start to convergent
    else if(status==DHPEIG_STATUS_CONV && mu>1.0)        { status=DHPEIG_STATUS_END; }  // end to convergent
    if(status==DHPEIG_STATUS_END)                        { done=DHPEIG_CONVERGENT; }    // convergent or not?
    else if(step>=step_max) { done=DHPEIG_DIVERGENT; }     // divergent or not?
    if(debug>0) { PUT_1PAIR; }
    if(done==DHPEIG_NONE) { step++; eta0=eta; } // next step
  }
  /* Stagnating corrections alone do not establish convergence.  Check
     the residual of the normalized vector against the scale of A and
     lambda, including the early exit for a stationary pair. */
  if(done==DHPEIG_CONVERGENT){
    double scale=fabs(*lambda);
    for(int j=0;j<n;j++){
      scale=fmax(scale,libis_dnorm_max_dvec(n,A+j*(size_t)LDA));
    }
    if(!isfinite(*lambda) || !isfinite(scale) || !isfinite(*E) ||
       !libis_dvec_is_finite(n,x) || !libis_dvec_is_finite(n,F) ||
       *E > (32.0*n*DBL_EPSILON)*scale){
      done=DHPEIG_DIVERGENT;
    }
  }
  // free
  libis_dvec_free(w);
  libis_dvec_free(F);
  libis_dmat_free(JM);
  // done
  (*Step)=step;
  return done;
}

/**
 @if en
 @brief Compute real eigenpairs A x = lambda x.
 @param[in] n Matrix order.
 @param[out] X Eigenvectors in columns. Initial contents are overwritten.
 @param[in] LDX Column stride of X, at least n.
 @param[out] Lambda Array of n eigenvalues.
 @param[in] A Coefficient matrix in column-major order.
 @param[in] LDA Column stride of A, at least n.
 @param[in] debug Zero for quiet execution.
 @return Number k of converged real eigenpairs (0 <= k <= n).
 The hyperplane constrained method may find fewer than n pairs, even zero,
 for repeated eigenvalues. Use only the first k columns of X and first k
 entries of Lambda. Check the residual of each returned pair.
 Use separate caller-owned buffers. Native double arithmetic has no interval guarantee.
 The routine resets the random generator. See LAPACK Users' Guide on residuals and samples/c/eigen.c.
 @code{.c}
 int result = libis_dhpeig(n, X, LDX, Lambda, A, LDA, debug);
 @endcode
 @else
 @brief 実固有対 A x = lambda x を計算する。
 @param[in] n 次数。
 @param[out] X 固有ベクトルを列に格納。初期値は上書きする。
 @param[in] LDX X の列間隔。n 以上。
 @param[out] Lambda 長さ n の固有値配列。
 @param[in] A 列優先の係数行列。
 @param[in] LDA A の列間隔。n 以上。
 @param[in] debug 0 で診断表示を抑制。
 @return 収束した実固有対の個数 k（0 ≤ k ≤ n）。
 超平面制約法では重複固有値がある場合、すべての固有対が求まる保証はなく、
 0 個の場合もある。X の先頭 k 列と Lambda の先頭 k 要素のみを有効とし、
 各固有対の残差を確認する。
 配列は呼出側所有で重複不可。倍精度の通常演算で区間保証なし。乱数生成器を再初期化する。
 LAPACK Users' Guide の残差評価と samples/c/eigen.c 参照。
 @code{.c}
 int result = libis_dhpeig(n, X, LDX, Lambda, A, LDA, debug);
 @endcode
 @endif
 */
int libis_dhpeig(int n, double *X, int LDX, double *Lambda, double *A, int LDA, int debug)
{
#define Qk COL(Q,k,LDQ)
#define Xk COL(X,k,LDX)
#define Hk COL(H,k,LDH)
  char msg,fname[]="libis_dhpeig";
  int ret=0,conv,t,k,step,LDQ,LDH,fail,info=0,done,fail_max,itr=0;
  double *z=NULL,*Q=NULL,*r=NULL,*H=NULL,E,*alpha=NULL;
  // allocation
  LDQ=n; Q=libis_dmat_allocate(LDQ,n);
  LDH=n; H=libis_dmat_allocate(LDH,n);
  alpha=libis_dvec_allocate(n);
  z=libis_dvec_allocate(n);
  r=libis_dvec_allocate(n);
  // constants
  fail_max=n;
  if(debug>1){
    printf("[%s] matrix size is %d.\n",fname,n);
    printf("[%s] max of fails is %d.\n",fname,fail_max);
  }
  // init 
  libis_dmat_set_zeros(n,n,X,LDX);
  libis_dmat_set_zeros(n,n,H,LDH);
  libis_dvec_set_zeros(n,Lambda);
  libis_dvec_set_zeros(n,alpha);
  libis_dmat_set_eye(n,n,Q,LDQ);
  // initialize MT
  libis_init_genrand(0);
  // loop
  t=0; done=0;
  for(k=0; !done && k<n; k++){
    libis_dvec_copy_dvec(n,z,&Qk);                                              // set normal vector z as Q(:,k).
    if(k==0) { libis_dvec_set_rand(n,&Xk,2,-1); libis_dvec_normalize_dvec(n,&Xk,&Xk); } // set initial vector X(:,k) as unit random vector if k=0.
    else     { libis_dvec_copy_dvec(n,&Xk,z); }                                 // set initial vector X(:,k) as z if k!=0.
    fail=0; conv=0; E=1;
    for(fail=0; !conv && fail<fail_max; fail++){
      info=libis_dhpeig_1pair(n, &Xk, &Lambda[k], &E, &step, A, LDA, z, debug>0 ? debug-1 : 0);
      t++;
      itr+=step;
      if(info==DHPEIG_CONVERGENT) { conv=1; msg='o'; } // convergent
      else                        { conv=0; msg='x'; } // divergent
      if(debug>0){
	if(msg=='x' && fail==fail_max-1) libis_print_light_red(); else if(msg=='x') libis_print_red(); else libis_print_green();
	printf("[%s] trial=%03d %03d/%03d [%c] ",fname,t,k+1,n,msg);
	if(msg=='x') printf("fail=%03d ",fail+1); else printf("         ");
	printf("step=%03d log2(E)=%+6.1f lambda=%+.16e\n",step,log(fabs(E))/log(2),Lambda[k]);
	libis_print_reset();
      }
      if(!conv) { libis_dvec_set_rand(n,&Xk,2,-1); libis_dvec_normalize_sgn_dvec(n,&Xk,&Xk); } // reset initial vector X(:,k) as unit random vector
    }
    if(!conv){ done=1; }
    if(!done){
      libis_dhouseholder(n,0,k,k,&Hk,&alpha[k],H,LDH,alpha,&Xk); // create R and create Householder vector and normalize constant
      libis_dhouseholder_right(n,n,Q,LDH,k,&Hk,alpha[k]);        // Q=Q*H; H=I-alpha*h*h'
    }
  }
  if(done){
    k--;
    libis_dmat_set_zeros(n,n-k,&Xk,LDX);
    libis_dvec_set_zeros(n-k,&Lambda[k]);
  }
  ret=k;
  if(debug>1){
    printf("[%s] converged real eigenpairs: %d of %d.\n",fname,k,n);
    printf("[%s] total trials is %d.\n",fname,t);
    printf("[%s] sum of iterations is %d.\n",fname,itr);
    printf("[%s] average of iterations is %.2f.\n",fname,(double)itr/n);
  }
  // free
  libis_dmat_free(Q);
  libis_dmat_free(H);
  libis_dvec_free(z);
  libis_dvec_free(alpha);
  libis_dvec_free(r);
  // done
  return ret;
}

//EOF
