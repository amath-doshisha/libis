/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<isys.h>
#include <limits.h>

static int bounded_exponent(long long e)
{
  return e>INT_MAX ? INT_MAX : e<INT_MIN ? INT_MIN : (int)e;
}

#define FLT_EPSILON         1.19209290E-07F
#define DBL_EPSILON         2.2204460492503131E-16
#define LDBL_EPSILON        1.084202172485504434e-019L

#define RMA(A,M,N) { A=libis_rmat_allocate(M,N); }
#define RMF(A,M,N) { A=libis_rmat_free(M,N,A); }
#define RVA(X,N)   { X=libis_rvec_allocate(N); }
#define RVF(X,N)   { X=libis_rvec_free(N,X); }
#define IVA(X,N)   { X=libis_ivec_allocate(N); }
#define IVF(X)     { X=libis_ivec_free(X); }
#define RA(X)      { X=libis_rallocate(); }
#define RF(X)      { X=libis_rmfree(X); }
#define CMA(A,M,N) { A=libis_cmat_allocate(M,N); }
#define CMF(A,M,N) { A=libis_cmat_free(M,N,A); }
#define CMR(M,N,A,LDA,B) { libis_cmat_round((M),(N),(A),(LDA),(B)); }
#define CVA(X,N)   { X=libis_cvec_allocate(N); }
#define CVF(X,N)   { X=libis_cvec_free(N,X); }
#define CVR(N,X,B) { libis_cvec_round_cvec((N),(X),(B)); }
#define CA(X)      { X=libis_callocate(); }
#define CF(X)      { X=libis_cmfree(X); }
#define RR(X,B)    { libis_rround((X),(B)); }


///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Adjust working precision during Newton iteration.
 @param[in] m Number of equations and unknowns.
 @param[in,out] x Initial data and updated result.
 @param[in] fF Expression list defining F.
 @param[in] xt Optional reference solution for diagnostics.
 @param[in] eps Input eps.
 @param[in] nmax Number of iteration slots. A negative value selects 100.
 @param[in] mu_start Minimum ratio for starting a fit.
 @param[in] l Number of ratios used to estimate beta.
 @param[in] kappa Input kappa.
 @param[in] debug Diagnostic verbosity.
 @return Selected b[n] estimate, or zero for m <= 0, l <= 0 or nmax = 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Failure path: LIBIS_FAIL.
 @code{.c}
 int result = libis_csolve_newton_adjust(m, x, fF, xt, eps, nmax, mu_start, l, kappa, debug);
 @endcode
 @see libis_get_default_prec(), libis_ivec_set_all(), libis_func_grad(), libis_func_retain(), libis_func_var1_list()
 @else
 @brief ニュートン反復中に作業精度を調整。
 @param[in] m 方程式と未知数の個数。
 @param[in,out] x 初期値と更新後の値。
 @param[in] fF 関数 F を定義する式のリスト。
 @param[in] xt 診断表示用の参照解。省略時は NULL。
 @param[in] eps 入力 eps。
 @param[in] nmax 反復記録の長さ。負なら 100。
 @param[in] mu_start 推定開始に必要な比の下限。
 @param[in] l beta の推定に使う比の個数。
 @param[in] kappa 入力 kappa。
 @param[in] debug 診断出力の詳細度。
 @return 採用した推定値 b[n]。m または l が非正、または nmax が零なら 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 int result = libis_csolve_newton_adjust(m, x, fF, xt, eps, nmax, mu_start, l, kappa, debug);
 @endcode
 @see libis_get_default_prec(), libis_ivec_set_all(), libis_func_grad(), libis_func_retain(), libis_func_var1_list()
 @endif
 */
int libis_csolve_newton_adjust(int m, cmulti **x, func_t *fF, cmulti **xt, rmulti *eps, int nmax, double mu_start, int l, int kappa, int debug)
{
  char *name="libis_csolve_newton_adjust",status=' ';
  int kappa_gain=26;
  int info=0,t=0,n=0,n0=0,n1=0,n2=0,ret=0,nofit=1,k=0,kmax=4,gamma_exp=-1;
  int prec=-1,bmax=30000,*b=NULL,*tau=NULL;
  func_t *fJ=NULL;
  cmulti **F=NULL,**y=NULL,**dx=NULL,**J=NULL,**X=NULL;
  rmulti *theta_min=NULL;
  rmulti **eta=NULL,**mu=NULL,**beta=NULL,**theta=NULL,**theta0=NULL;
  rmulti **F_norm=NULL,**x_norm=NULL,**Ek=NULL,**Et=NULL,**eb=NULL,**em=NULL,**e=NULL,**c=NULL;
  if(m<=0 || l<=0 || nmax==0) return 0;
  // backup default prec
  prec=libis_get_default_prec();
  // check step max
  if(nmax<0){ nmax=100; }
  // allocate
  IVA(b,nmax); IVA(tau,nmax);
  CVA(F,m); CVA(y,m); CVA(dx,m); CMA(J,m,m); CMA(X,m,kmax);
  RA(theta_min);
  RVA(eta,nmax); RVA(mu,nmax); RVA(beta,nmax); RVA(theta,nmax); RVA(theta0,nmax);
  RVA(F_norm,nmax); RVA(x_norm,nmax); RVA(Ek,nmax); RVA(Et,nmax); RVA(eb,nmax); RVA(em,nmax); RVA(e,nmax); RVA(c,nmax);
  // set starting prec
  libis_ivec_set_all(nmax,b,prec);
  // Jacobi matrix
  fJ=libis_func_grad(libis_func_retain(fF),libis_func_var1_list(m));
  // debug
  if(debug>0){
    mpfr_printf("[%s] nmax=%d\n",name,nmax);
    mpfr_printf("[%s] eps=%.2Re\n",name,eps);
    printf("[%s] mu_start=%.2e\n",name,mu_start);
    printf("[%s] l=%d\n",name,l);
    printf("[%s] kappa=%d\n",name,kappa);
    printf("[%s] F(x)=",name); libis_func_print(fF); printf("\n");
    printf("[%s] F'(x)=",name); libis_func_print(fJ); printf("\n");
  }
  // set theta
  libis_rset_d(theta_min,1);
  // set initial vector
  n=0;
  if(libis_cvec_has_nan(m,x)){ libis_cvec_set_rand(m,x,2,-1); }
  if(debug>0){ mpfr_printf("[%s] begin with x%d\n",name,n,n); }
  // compute
  do{
    // tau=exponent(x)
    tau[n]=libis_cvec_get_exp_max(m,x);
    // estimate theta
    if(n>=2 && libis_ris_number(beta[n-2])){ libis_csolve_newton_theta_estimate(theta0[n-1],theta_min); }
    else if(n>=1){ libis_rset_nan(theta0[n-1]); }
    // set precision
    if(n>=2 && libis_ris_number(beta[n-2])){
      libis_csolve_newton_beta_by_recur(3,&beta[n-2]);
      b[n]=libis_csolve_newton_prec_from_beta(eta[n-1],beta[n-1],beta[n],theta0[n-1],gamma_exp,kappa,tau[n]);
    }else if(n>=2){
      b[n]=libis_csolve_newton_prec_from_eta(eta[n-2],eta[n-1],gamma_exp,kappa,tau[n]);
    }
    if(n>=1 && b[n]<=b[n-1]){ b[n]=b[n-1]; }
    if(b[n]>bmax){ status='P'; break; }
    // rounding with prec
    libis_set_default_prec(b[n]);
    CVR(m,F,b[n]); CVR(m,x,b[n]); CVR(m,y,b[n]); CVR(m,dx,b[n]); CMR(m,m,J,m,b[n]);
    RR(theta_min,b[n]); RR(eta[n],b[n]); RR(F_norm[n],b[n]); RR(x_norm[n],b[n]);
    RR(Ek[n],b[n]); RR(Et[n],b[n]); RR(eb[n],b[n]); RR(em[n],b[n]); RR(e[n],b[n]); RR(c[n],b[n]);
    if(n>=1){ RR(mu[n-1],b[n]); RR(beta[n-1],b[n]); RR(theta[n-1],b[n]); RR(theta0[n-1],b[n]); }
    // x_norm=|x|
    libis_rmax_abs_cvec(x_norm[n],m,x);
    // F=F(x)
    libis_cvec_func_list(m,F,fF,m,x);
    // F_norm=|F|
    libis_rmax_abs_cvec(F_norm[n],m,F);
    if(libis_eq_rd(F_norm[n],0)){ libis_csolve_func_residual(m,F_norm[n],F,x,fF); }
    // if exactly F=0
    if(libis_eq_rd(F_norm[n],0)){
      status='=';
      libis_rset_d(eta[n],0);
      if(n>=1){ libis_rset_inf(mu[n-1],1); libis_rset_nan(beta[n-1]); libis_rset_nan(theta[n-1]); }
    }else{
      // if not exactly F=0
      // J=J(x)
      libis_cmat_func_list2(m,m,J,m,fJ,m,x);
      // F=J\F
      libis_csolve(m,1,F,m,J,m,&info);
      if(debug>1){ libis_cvec_clone_cvec(m,dx,F); }
      // if J is singular
      if(info){
	status='J';
	libis_rset_nan(eta[n]);
	if(n>=1){ libis_rset_nan(mu[n-1]); libis_rset_nan(beta[n-1]); libis_rset_nan(theta[n-1]); }
      }else{
	// if J is not singular
	// y=x-J\F
	libis_cvec_sub_cvec_cvec(m,y,x,F);
	// eta=max(abs(y-x))
	libis_rmax_abs_sub_cvec_cvec(eta[n],m,y,x);
	// mu[n-1]=eta[n-1]/(2*eta[n])
	if(n>=1){ libis_rdiv_rr(mu[n-1],eta[n-1],eta[n]); libis_rdiv_2exp(mu[n-1],mu[n-1],1); }
      }
    }
    // set beta
    if(status==' ' && n>=l && libis_ris_number(mu[n-l]) && libis_ge_rd(mu[n-l],mu_start)){
      // set as quadratic convergence
      nofit=libis_csolve_newton_beta_from_mu(l,&beta[n-l],&mu[n-l],debug>2 ? debug-2 : 0);
      if(!nofit){
	// set theta
	libis_csolve_newton_theta(l,&theta[n-l],theta_min,&mu[n-l],&beta[n-l]);
	// set gamma
	gamma_exp=libis_csolve_newton_gamma_exp(beta[n-1],mu[n-1]);
      }
    }else if(n>=2 && libis_ris_number(beta[n-2]) && !libis_ris_number(beta[n-1])){
      // set by recursion
      nofit=1; libis_csolve_newton_beta_by_recur(2,&beta[n-2]);
    }else if(n>=1 && libis_ris_number(beta[n-1])){
      // keep
      nofit=1;
    }else if(n>=1){
      // reset
      nofit=1; libis_rset_nan(beta[n-1]);
    }
    // set theta
    if(n>=1 && libis_ris_number(mu[n-1]) && libis_ris_number(beta[n-1])){ libis_csolve_newton_theta(1,&theta[n-1],theta_min,&mu[n-1],&beta[n-1]); }
    else if(n>=1 && status=='='){ libis_rset_d(theta[n-1],0); }
    else if(n>=1){ libis_rset_nan(theta[n-1]); }
    // set status
    if     (status==' ' && n>=1 && libis_ris_number(beta[n-1])){ status='o'; n0=n-l; n1=n; } // starting
    else if((status=='o' || status=='^') && n>=1 && !libis_csolve_newton_condition_conv(m,&COL(X,0,m),x,y,beta[n-1])){ status='x'; } // not satisfy
    else if((status=='x' || status=='^') && n>=1 &&  libis_csolve_newton_condition_conv(m,&COL(X,0,m),x,y,beta[n-1])){ status='o'; } // satisfy
    if(status=='o' && n>=1 && libis_ris_number(beta[n-1]) && libis_ris_number(theta[n-1]) && libis_ris_number(theta0[n-1]) && libis_gt_rr(theta0[n-1],theta[n-1])){ status='^';  }
    if     (status=='=')                    { status='='; }
    else if(status=='J')                    { status='J'; }
    else if(status=='o' && libis_csolve_newton_condition_done(m,x,y,eps)){ status='.';  } // succeeded if 2*eta_{n}<=eps
    else if(status=='o' && b[n]>bmax)       { status=','; }
    else if(status=='o' && n>=nmax-1)       { status=';';  }
    else if(n>=nmax-1)                      { status='N';  }
    else if(b[n]>bmax)                      { status='P'; }
    // debug
    if(debug>0){
      if     (status=='x')                              { libis_print_light_red(); }
      else if(status=='^')                              { libis_print_purple(); }
      else if(status=='=' || status==',' || status==';'){ libis_print_brown(); }
      else if(status=='J' || status=='N' || status=='P'){ libis_print_red(); }
      else if(status=='o' && n-n2<=-3){ libis_print_cyan(); }
      else if(status=='o' && n-n2<=-2){ libis_print_yellow(); }
      else if(status=='o' && n-n2<=-1){ libis_print_green(); }
      mpfr_printf("[%s:%03d:%2d] n=%3d [%c] κ=%d b=%5d ",name,t,n-n2,n,status,kappa,b[n]);
      if(debug>1){
	// e=[Phi(x)]_b-Phi(x)
	libis_csolve_newton_e_norm(e[n],m,y,x,fF,fJ,b[n]*4);
	// c=b-tau+log2(e)
	libis_rlog2_r(c[n],e[n]); libis_rsub_rd(c[n],c[n],tau[n]); libis_radd_rd(c[n],c[n],b[n]);
	// 2^(-b+tau+kappa)
	libis_csolve_newton_emax(em[n],b[n],kappa,tau[n]);
	// gamma*eta/(8*beta)
	libis_csolve_newton_e_border(eb[n],eta[n],beta[n],gamma_exp);
	mpfr_printf("e=%7.0Re ",e[n]);
	if(libis_ris_nan(e[n]) || libis_ris_nan(em[n])){ printf("  "); }else if(libis_le_rr(e[n],em[n])){ printf("< "); }else{ libis_print_yellow(); printf("> "); libis_print_reset(); }
	mpfr_printf("em=%7.0Re ",em[n]);
	if(libis_ris_nan(e[n]) || libis_ris_nan(eb[n])){ printf("  "); }else if(libis_le_rr(e[n],eb[n])){ printf("e<"); }else{ libis_print_yellow(); printf("e>"); libis_print_reset(); }
	mpfr_printf("eb=%7.0Re ",eb[n]);
	mpfr_printf("c=%5.1Rf ",c[n]);
	// x
	mpfr_printf("|x|=%5.0Re=2^%-2d ",x_norm[n],tau[n]);
	// krawczyk
	libis_cvec_absc_cvec(m,dx,dx); libis_cvec_mul_cvec_dscalar(m,dx,dx,2);
	info=libis_csolve_krawczyk(m,dx,x,fF,0);
	if(info){ libis_rset_nan(Ek[n]); }else{ libis_rmax_abs_cvec(Ek[n],m,dx); }
	mpfr_printf("Ek=%7.0Re ",Ek[n]);
	// true error
	if(xt!=NULL){
	  libis_rmax_abs_sub_cvec_cvec(Et[n],m,x,xt);
	  mpfr_printf("Et=%7.0Re",Et[n]);
          if(libis_ris_number(Ek[n])) printf(libis_le_rr(Et[n],Ek[n]) ? "(O) " : "(X) ");
	}
      }
      mpfr_printf("|F|=%7.0Re ",F_norm[n]);
      mpfr_printf("η=%7.0Re ",eta[n]);
      if(n>=1){
	mpfr_printf("n=%3d μ=%8.0Re β=%8.0Re ",n-1,mu[n-1],beta[n-1]);
	//	if(debug>1 && !nofit){ for(i=1; i<l; i++){ mpfr_printf("%.0Re ",beta[n-i-1]); } }
	mpfr_printf("θ=%5.0Re (θ)=%5.0Re",theta[n-1],theta0[n-1]);
	if     (libis_ris_nan(theta[n-1]) || libis_ris_nan(theta0[n-1])){ printf("    "); }
	else if(libis_le_rr(theta0[n-1],theta[n-1])){ printf("(O) "); }
	else                                { printf("(X) "); }
	if(!nofit){ printf("γ=2^%d ",gamma_exp); }
      }
      libis_print_reset();
      printf("\n");
    }
    // update x
    if(status==' ' || status=='o'){
      // restore x to backup
      libis_cmat_cols_rotate_right(m,kmax,X,m); libis_cvec_clone_cvec(m,&COL(X,0,m),x); if(++k>kmax){ k=kmax; }
      // x=y
      libis_cvec_clone_cvec(m,x,y);
      // next step
      n++;
      // newest step
      if(n>n2){ n2=n; }
    }else if(status=='^'){
      // redo same step
    }else if(status=='x'){
      // restore x from backup
      if(k<=0){ ERROR_AT; printf("No backup.\n"); LIBIS_FAIL(); }
      libis_cvec_clone_cvec(m,x,&COL(X,0,m)); libis_cmat_cols_rotate_left(m,kmax,X,m); --k;
      // back step
      n--;
      // set previous precision
      kappa=bounded_exponent((long long)kappa+kappa_gain);
    }
    // next trial
    t++;
    // continue, or break loop
  }while(status==' ' || status=='o' || status=='x' || status=='^');
  // restore x from backup
  while(n>n2){
    if(k<=0){ ERROR_AT; printf("No backup.\n"); LIBIS_FAIL(); }
    libis_cvec_clone_cvec(m,x,&COL(X,0,m)); libis_cmat_cols_rotate_left(m,kmax,X,m); --k;
    n--;
  }
  // set return value
  ret=b[n];
  if(debug>0){
    mpfr_printf("[%s] return x%d, n0=%d, n1=%d, n2=%d, κ=%d, ret=%d\n",name,n,n0,n1,n2,kappa,ret);
    for(n=n0; n<=n2; n++){
      mpfr_printf("[%s] n=%3d b=%5d ",name,n,b[n]);
      if(debug>1){ mpfr_printf("|x|=%6.0Re ",x_norm[n]); }
      mpfr_printf("|F|=%7.0Re η=%7.0Re ",F_norm[n],eta[n]);
      if(n>=1 && n-1>=n0){
	mpfr_printf("   n=%3d μ=%8.0Re β=%8.0Re θ=%5.0Re ",n-1,mu[n-1],beta[n-1],theta[n-1]);
      }
      if(n>n1){
	mpfr_printf("(θ)=%5.0Re",theta0[n-1]);
	if(libis_ris_number(theta[n-1]) && libis_ris_number(theta0[n-1]) && libis_le_rr(theta0[n-1],theta[n-1])){ printf("(O) "); }else{ printf("(X) "); }
      }
      printf("\n");
    }
  }
  // done
  IVF(b); IVF(tau);
  CVF(F,m); CVF(y,m); CVF(dx,m); CMF(J,m,m); CMF(X,m,kmax);
  RF(theta_min);
  RVF(eta,nmax); RVF(mu,nmax); RVF(beta,nmax); RVF(theta,nmax); RVF(theta0,nmax); 
  RVF(F_norm,nmax); RVF(x_norm,nmax); RVF(Ek,nmax); RVF(Et,nmax); RVF(eb,nmax); RVF(em,nmax); RVF(e,nmax); RVF(c,nmax);
  fJ=libis_func_del(fJ);
  libis_set_default_prec(prec);
  return ret;
}

////////////////////////////////

/**
 @if en
 @brief Compute y = x − J(x)⁻¹ F(x), writing NaN on solve failure.
 @param[in] m Number of equations and unknowns.
 @param[out] y Vector of m updated values.
 @param[in] x Input x.
 @param[in] fF Expression list defining F.
 @param[in] fJ Expression matrix for the Jacobian.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_csolve_newton_map(m, y, x, fF, fJ);
 @endcode
 @see libis_cvec_func_list(), libis_cmat_func_list2(), libis_csolve(), libis_cvec_set_nan(), libis_cvec_sub_cvec_cvec()
 @else
 @brief y = x − J(x)⁻¹ F(x) を計算し求解失敗時は NaN を格納。
 @param[in] m 方程式と未知数の個数。
 @param[out] y 更新後の m 成分のベクトル。
 @param[in] x 入力 x。
 @param[in] fF 関数 F を定義する式のリスト。
 @param[in] fJ ヤコビ行列の式。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_csolve_newton_map(m, y, x, fF, fJ);
 @endcode
 @see libis_cvec_func_list(), libis_cmat_func_list2(), libis_csolve(), libis_cvec_set_nan(), libis_cvec_sub_cvec_cvec()
 @endif
 */
void libis_csolve_newton_map(int m, cmulti **y, cmulti **x, func_t *fF, func_t *fJ)
{
  int info;
  cmulti **F=NULL,**J=NULL;
  // allocate
  CVA(F,m); CMA(J,m,m);
  // F=F(x)
  libis_cvec_func_list(m,F,fF,m,x);
  // J=J(x)
  libis_cmat_func_list2(m,m,J,m,fJ,m,x);
  // F=J\F
  libis_csolve(m,1,F,m,J,m,&info);
  // if J is singular, or not
  if(info){ libis_cvec_set_nan(m,y); }
  else{
    // y=x-J\F
    libis_cvec_sub_cvec_cvec(m,y,x,F);
  }
  // free
  CVF(F,m); CMF(J,m,m);
  return;
}

/**
 @if en
 @brief Measure the Newton update discrepancy at precision prec.
 @param[out] e_norm Maximum absolute component of the difference from y0, or NaN if the solve fails.
 @param[in] m Number of equations and unknowns.
 @param[in] y0 Input y0.
 @param[in] x Input x.
 @param[in] fF Expression list defining F.
 @param[in] fJ Expression matrix for the Jacobian.
 @param[in] prec Valid significand precision in bits.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_csolve_newton_e_norm(e_norm, m, y0, x, fF, fJ, prec);
 @endcode
 @see libis_get_default_prec(), libis_set_default_prec(), libis_cvec_func_list(), libis_cmat_func_list2(), libis_csolve()
 @else
 @brief 指定精度 prec でニュートン更新の差を測定。
 @param[out] e_norm y0 との差の各成分の絶対値の最大値。求解失敗時は NaN。
 @param[in] m 方程式と未知数の個数。
 @param[in] y0 入力 y0。
 @param[in] x 入力 x。
 @param[in] fF 関数 F を定義する式のリスト。
 @param[in] fJ ヤコビ行列の式。
 @param[in] prec 有効な仮数推定ビット数を int の範囲に制限して返す。入力検査で失敗すると 0。精度の設定前に値を確認する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_csolve_newton_e_norm(e_norm, m, y0, x, fF, fJ, prec);
 @endcode
 @see libis_get_default_prec(), libis_set_default_prec(), libis_cvec_func_list(), libis_cmat_func_list2(), libis_csolve()
 @endif
 */
void libis_csolve_newton_e_norm(rmulti *e_norm, int m, cmulti **y0, cmulti **x, func_t *fF, func_t *fJ, int prec)
{
  int prec0,info;
  cmulti **y=NULL,**F=NULL,**J=NULL;
  // backup prec
  prec0=libis_get_default_prec();
  // set prec
  libis_set_default_prec(prec);
  // allocate
  CVA(F,m); CVA(y,m); CMA(J,m,m);
  // F=F(x)
  libis_cvec_func_list(m,F,fF,m,x);
  // J=J(x)
  libis_cmat_func_list2(m,m,J,m,fJ,m,x);
  // F=J\F
  libis_csolve(m,1,F,m,J,m,&info);
  // if J is singular, or not
  if(info){ libis_rset_nan(e_norm); }
  else{
    // y=x-J\F
    libis_cvec_sub_cvec_cvec(m,y,x,F);
    // e_norm=max(abs(y-y0))
    libis_rmax_abs_sub_cvec_cvec(e_norm,m,y,y0);
  }
  // free
  CVF(F,m); CVF(y,m); CMF(J,m,m);
  // set backup prec
  libis_set_default_prec(prec0);
  return;
}

// gamma*eta_{n}/(8*beta_{n})
/**
 @if en
 @brief Set the threshold to 2^gamma_exp times eta/(8 beta). Nonfinite inputs, eta > 1 or beta < 1 give NaN.
 @param[out] border Result storage for border.
 @param[in] eta Input eta.
 @param[in] beta Input beta.
 @param[in] gamma_exp Input gamma_exp.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_csolve_newton_e_border(border, eta, beta, gamma_exp);
 @endcode
 @see libis_ris_number(), libis_le_rd(), libis_rset_nan(), libis_ge_rd(), libis_rset_d()
 @else
 @brief しきい値を 2^gamma_exp と eta/(8 beta) の積とする。非有限の入力、eta > 1 または beta < 1 では NaN。
 @param[out] border 結果 border の格納先。
 @param[in] eta 入力 eta。
 @param[in] beta 入力 beta。
 @param[in] gamma_exp 入力 gamma_exp。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_csolve_newton_e_border(border, eta, beta, gamma_exp);
 @endcode
 @see libis_ris_number(), libis_le_rd(), libis_rset_nan(), libis_ge_rd(), libis_rset_d()
 @endif
 */
void libis_csolve_newton_e_border(rmulti *border, rmulti *eta, rmulti *beta, int gamma_exp)
{
  if(!(libis_ris_number(eta) && libis_le_rd(eta,1))){ libis_rset_nan(border); return; }
  if(!(libis_ris_number(beta) && libis_ge_rd(beta,1))){ libis_rset_nan(border); return; }
  libis_rset_d(border,1);
  libis_rmul_2exp(border,border,gamma_exp);
  libis_rmul_rr(border,border,eta);
  libis_rdiv_2exp(border,border,3);
  libis_rdiv_rr(border,border,beta);
}

// 2^(-b+tau+kappa)
/**
 @if en
 @brief Compute 2^(tau+kappa−b) after clamping the exponent to the int range.
 @param[out] border Result storage for border.
 @param[in] b Input b.
 @param[in] kappa Input kappa.
 @param[in] tau Input tau.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_csolve_newton_emax(border, b, kappa, tau);
 @endcode
 @see libis_rset_d(), libis_rmul_2exp()
 @else
 @brief 指数を int の範囲に制限し、2^(tau+kappa−b) を計算。
 @param[out] border 結果 border の格納先。
 @param[in] b 入力 b。
 @param[in] kappa 入力 kappa。
 @param[in] tau 入力 tau。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_csolve_newton_emax(border, b, kappa, tau);
 @endcode
 @see libis_rset_d(), libis_rmul_2exp()
 @endif
 */
void libis_csolve_newton_emax(rmulti *border, int b, int kappa, int tau)
{
  libis_rset_d(border,1);
  libis_rmul_2exp(border,border,bounded_exponent(-(long long)b+tau+kappa));
}

//////////////////////////////////////////////////////////

// ||e_{n}|| <= 2^(-b+tau+kappa) <= gamma*theta_{n-1}*eta_{n-1}/(8*beta_{n}*beta_{n-1})
/**
 @if en
 @brief Estimate Newton working precision from beta.
 @param[in] eta0 Input eta0.
 @param[in] beta0 Input beta0.
 @param[in] beta1 Input beta1.
 @param[in] theta0 Input theta0.
 @param[in] gamma_exp Input gamma_exp.
 @param[in] kappa Input kappa.
 @param[in] tau Input tau.
 @return Estimated bit count clamped to the int range. Invalid inputs give 0. Check the result before setting precision.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_csolve_newton_prec_from_beta(eta0, beta0, beta1, theta0, gamma_exp, kappa, tau);
 @endcode
 @see libis_ris_number(), libis_le_rd(), libis_ge_rd(), libis_rget_exp()
 @else
 @brief beta からニュートン反復の作業精度を推定。
 @param[in] eta0 入力 eta0。
 @param[in] beta0 入力 beta0。
 @param[in] beta1 入力 beta1。
 @param[in] theta0 入力 theta0。
 @param[in] gamma_exp 入力 gamma_exp。
 @param[in] kappa 入力 kappa。
 @param[in] tau 入力 tau。
 @return 推定ビット数を int の範囲に制限して返す。入力検査で失敗すると 0。精度の設定前に値を確認する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_csolve_newton_prec_from_beta(eta0, beta0, beta1, theta0, gamma_exp, kappa, tau);
 @endcode
 @see libis_ris_number(), libis_le_rd(), libis_ge_rd(), libis_rget_exp()
 @endif
 */
int libis_csolve_newton_prec_from_beta(rmulti *eta0, rmulti *beta0, rmulti *beta1, rmulti *theta0, int gamma_exp, int kappa, int tau)
{
  int prec=0;   
  if(!(libis_ris_number(eta0) && libis_le_rd(eta0,1))){ return prec; }
  if(!(libis_ris_number(theta0) && libis_le_rd(theta0,1))){ return prec; }
  if(!(libis_ris_number(beta0) && libis_ge_rd(beta0,1))){ return prec; }
  if(!(libis_ris_number(beta1) && libis_ge_rd(beta1,1))){ return prec; }
  prec=bounded_exponent((long long)kappa+tau-((long long)gamma_exp+((long long)libis_rget_exp(theta0)-1)+((long long)libis_rget_exp(eta0)-1)-3-(long long)libis_rget_exp(beta0)-(long long)libis_rget_exp(beta1)));
  return prec;
}

// ||e_{n}|| <= 2^(-b+tau+kappa) <= gamma*eta_{n-1}^7/(2*eta_{n-2}^6)
/**
 @if en
 @brief Estimate Newton working precision from eta.
 @param[in] eta0 Input eta0.
 @param[in] eta1 Input eta1.
 @param[in] gamma_exp Input gamma_exp.
 @param[in] kappa Input kappa.
 @param[in] tau Input tau.
 @return Estimated bit count clamped to the int range. Invalid inputs give 0. Check the result before setting precision.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_csolve_newton_prec_from_eta(eta0, eta1, gamma_exp, kappa, tau);
 @endcode
 @see libis_ris_number(), libis_le_rd(), libis_rget_exp()
 @else
 @brief eta からニュートン反復の作業精度を推定。
 @param[in] eta0 入力 eta0。
 @param[in] eta1 入力 eta1。
 @param[in] gamma_exp 入力 gamma_exp。
 @param[in] kappa 入力 kappa。
 @param[in] tau 入力 tau。
 @return 推定ビット数を int の範囲に制限して返す。入力検査で失敗すると 0。精度の設定前に値を確認する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_csolve_newton_prec_from_eta(eta0, eta1, gamma_exp, kappa, tau);
 @endcode
 @see libis_ris_number(), libis_le_rd(), libis_rget_exp()
 @endif
 */
int libis_csolve_newton_prec_from_eta(rmulti *eta0, rmulti *eta1, int gamma_exp, int kappa, int tau)
{
  int prec=0;
  if(!(libis_ris_number(eta0) && libis_le_rd(eta0,1) && libis_ris_number(eta1) && libis_le_rd(eta1,1))){ return prec; }
  prec=bounded_exponent((long long)kappa+tau-((long long)gamma_exp+7*((long long)libis_rget_exp(eta1)-1)-1-6*((long long)libis_rget_exp(eta0))));
  return prec;
}

// ||e_{n}|| <= 2^(-b+tau+kappa) <= gamma*eta_{n-1}/(128*mu_{n-2}^6)
/**
 @if en
 @brief Estimate Newton working precision from mu.
 @param[in] mu0 Input mu0.
 @param[in] eta0 Input eta0.
 @param[in] gamma_exp Input gamma_exp.
 @param[in] kappa Input kappa.
 @param[in] tau Input tau.
 @return Estimated bit count clamped to the int range. Invalid inputs give 0. Check the result before setting precision.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_csolve_newton_prec_from_mu(mu0, eta0, gamma_exp, kappa, tau);
 @endcode
 @see libis_ris_number(), libis_ge_rd(), libis_le_rd(), libis_rpow_ri(), libis_rmul_2exp()
 @else
 @brief mu からニュートン反復の作業精度を推定。
 @param[in] mu0 入力 mu0。
 @param[in] eta0 入力 eta0。
 @param[in] gamma_exp 入力 gamma_exp。
 @param[in] kappa 入力 kappa。
 @param[in] tau 入力 tau。
 @return 推定ビット数を int の範囲に制限して返す。入力検査で失敗すると 0。精度の設定前に値を確認する。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_csolve_newton_prec_from_mu(mu0, eta0, gamma_exp, kappa, tau);
 @endcode
 @see libis_ris_number(), libis_ge_rd(), libis_le_rd(), libis_rpow_ri(), libis_rmul_2exp()
 @endif
 */
int libis_csolve_newton_prec_from_mu(rmulti *mu0, rmulti *eta0, int gamma_exp, int kappa, int tau)
{
  int prec=0;   
  rmulti *eps=NULL;
  if(!(libis_ris_number(mu0) && libis_ge_rd(mu0,1) && libis_ris_number(eta0) && libis_le_rd(eta0,1))){ return prec; }
  RA(eps);
  libis_rpow_ri(eps,mu0,6); libis_rmul_2exp(eps,eps,7); libis_rdiv_rr(eps,eta0,eps);
  prec=bounded_exponent((long long)kappa+tau-((long long)libis_rget_exp(eps)-1+(long long)gamma_exp));
  RF(eps);
  return prec;
}

//////////////////////////////////////////////////////////

/**
 @if en
 @brief Set theta[i] = beta[i]/mu[i] and update the running minimum.
 @param[in] n Dimension n.
 @param[out] theta Result storage for theta.
 @param[in,out] theta_min Initial data and updated result.
 @param[in] mu Input mu.
 @param[in] beta Input beta.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_csolve_newton_theta(n, theta, theta_min, mu, beta);
 @endcode
 @see libis_rdiv_rr(), libis_lt_rr(), libis_rclone_r()
 @else
 @brief theta[i] = beta[i]/mu[i] として最小値を更新。
 @param[in] n 寸法 n。
 @param[out] theta 結果 theta の格納先。
 @param[in,out] theta_min 初期値と更新後の値。
 @param[in] mu 入力 mu。
 @param[in] beta 入力 beta。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_csolve_newton_theta(n, theta, theta_min, mu, beta);
 @endcode
 @see libis_rdiv_rr(), libis_lt_rr(), libis_rclone_r()
 @endif
 */
void libis_csolve_newton_theta(int n, rmulti **theta, rmulti *theta_min, rmulti **mu, rmulti **beta)
{
  int i;
  for(i=0; i<n; i++){
    libis_rdiv_rr(theta[i],beta[i],mu[i]);
    if(libis_lt_rr(theta[i],theta_min)){ libis_rclone_r(theta_min,theta[i]); }
  }
}

/**
 @if en
 @brief Set theta_est to theta_min squared divided by four.
 @param[out] theta_est Result storage for theta_est.
 @param[in] theta_min Input theta_min.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_csolve_newton_theta_estimate(theta_est, theta_min);
 @endcode
 @see libis_rpow_ri(), libis_rdiv_2exp()
 @else
 @brief theta_min の二乗を 4 で割った値を theta_est に格納する。
 @param[out] theta_est 結果 theta_est の格納先。
 @param[in] theta_min 入力 theta_min。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_csolve_newton_theta_estimate(theta_est, theta_min);
 @endcode
 @see libis_rpow_ri(), libis_rdiv_2exp()
 @endif
 */
void libis_csolve_newton_theta_estimate(rmulti *theta_est, rmulti *theta_min)
{
  libis_rpow_ri(theta_est,theta_min,2); libis_rdiv_2exp(theta_est,theta_est,2); // theta_est=(theta_min)^2/4
}

//////////////////////////////////////////////////////////

/**
 @if en
 @brief Return libis_rget_exp(1−beta/mu) minus one.
 @param[in] beta Input beta.
 @param[in] mu Input mu.
 @return Estimate the exponent of gamma (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_csolve_newton_gamma_exp(beta, mu);
 @endcode
 @see libis_rdiv_rr(), libis_rsub_rd(), libis_rneg_r(), libis_rget_exp(), libis_rset_d()
 @else
 @brief 1−beta/mu の多倍長指数から 1 を引いた整数を返す。
 @param[in] beta 入力 beta。
 @param[in] mu 入力 mu。
 @return gamma の指数を推定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_csolve_newton_gamma_exp(beta, mu);
 @endcode
 @see libis_rdiv_rr(), libis_rsub_rd(), libis_rneg_r(), libis_rget_exp(), libis_rset_d()
 @endif
 */
int libis_csolve_newton_gamma_exp(rmulti *beta, rmulti *mu)
{
  rmulti *gamma=NULL;
  int gamma_exp=0;
  RA(gamma);
  libis_rdiv_rr(gamma,beta,mu); libis_rsub_rd(gamma,gamma,1); libis_rneg_r(gamma,gamma); // gamma=1-(beta/mu)
  gamma_exp=bounded_exponent((long long)libis_rget_exp(gamma)-1);
  libis_rset_d(gamma,1);
  libis_rmul_2exp(gamma,gamma,gamma_exp);
  RF(gamma);
  return gamma_exp;
}

//////////////////////////////////////////////////////////

// 2*||x1-x0||<=eps
/**
 @if en
 @brief Test the Newton stopping condition using eps.
 @param[in] m Number of equations and unknowns.
 @param[in] x0 Iteration value x0.
 @param[in] x1 Iteration value x1.
 @param[in] eps Input eps.
 @return 1 if 4 times the squared infinity norm of x1−x0 is at most eps², otherwise 0. Nonfinite eps or NaN entries give 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_csolve_newton_condition_done(m, x0, x1, eps);
 @endcode
 @see libis_ris_number(), libis_cvec_has_nan(), libis_rmul_rr(), libis_rmax_pow2_abs_sub_cvec_cvec(), libis_rmul_2exp()
 @else
 @brief eps を基準にニュートン反復の停止条件を判定。
 @param[in] m 方程式と未知数の個数。
 @param[in] x0 反復値 x0。
 @param[in] x1 反復値 x1。
 @param[in] eps 入力 eps。
 @return x1−x0 の無限大ノルムの二乗の 4 倍が eps² 以下なら 1、それ以外は 0。eps が非有限または反復値に NaN があれば 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_csolve_newton_condition_done(m, x0, x1, eps);
 @endcode
 @see libis_ris_number(), libis_cvec_has_nan(), libis_rmul_rr(), libis_rmax_pow2_abs_sub_cvec_cvec(), libis_rmul_2exp()
 @endif
 */
int libis_csolve_newton_condition_done(int m, cmulti **x0, cmulti **x1, rmulti *eps)
{
  int value=0;
  rmulti *a=NULL,*b=NULL;
  if(!libis_ris_number(eps)){ return value; }
  if(libis_cvec_has_nan(m,x0)){ return value; }
  if(libis_cvec_has_nan(m,x1)){ return value; }
  RA(a); RA(b);
  // eps^2-4*||x1-x0||^2>=0
  libis_rmul_rr(a,eps,eps);
  libis_rmax_pow2_abs_sub_cvec_cvec(b,m,x1,x0); libis_rmul_2exp(b,b,2);
  libis_rsub_rr(a,a,b);
  if(libis_ge_rd(a,0)){ value=1; }else{ value=0; }
  RF(a); RF(b);
  return value;
}

// ||x2-x1||/||x1-x0||<=1/(2*beta)
/**
 @if en
 @brief Test convergence with three successive iterates.
 @param[in] m Number of equations and unknowns.
 @param[in] x0 Iteration value x0.
 @param[in] x1 Iteration value x1.
 @param[in] x2 Iteration value x2.
 @param[in] beta Input beta.
 @return 1 if 4β² times the squared infinity norm of x2−x1 does not exceed that of x1−x0, otherwise 0. Nonfinite beta or NaN entries give 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_csolve_newton_condition_conv(m, x0, x1, x2, beta);
 @endcode
 @see libis_ris_number(), libis_cvec_has_nan(), libis_rmax_pow2_abs_sub_cvec_cvec(), libis_rmul_rr(), libis_rmul_2exp()
 @else
 @brief 連続する 3 回の反復値で収束を判定。
 @param[in] m 方程式と未知数の個数。
 @param[in] x0 反復値 x0。
 @param[in] x1 反復値 x1。
 @param[in] x2 反復値 x2。
 @param[in] beta 入力 beta。
 @return x2−x1 の無限大ノルムの二乗に 4β² を掛けた値が x1−x0 の無限大ノルムの二乗以下なら 1、それ以外は 0。beta が非有限または反復値に NaN があれば 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_csolve_newton_condition_conv(m, x0, x1, x2, beta);
 @endcode
 @see libis_ris_number(), libis_cvec_has_nan(), libis_rmax_pow2_abs_sub_cvec_cvec(), libis_rmul_rr(), libis_rmul_2exp()
 @endif
 */
int libis_csolve_newton_condition_conv(int m, cmulti **x0, cmulti **x1, cmulti **x2, rmulti *beta)
{
  int value=0;
  rmulti *a=NULL,*b=NULL;
  if(!libis_ris_number(beta)){ return value; }
  if(libis_cvec_has_nan(m,x0)){ return value; }
  if(libis_cvec_has_nan(m,x1)){ return value; }
  if(libis_cvec_has_nan(m,x2)){ return value; }
  RA(a); RA(b);
  // ||x1-x0||^2-(2*beta)^2*||x2-x1||^2>=0
  libis_rmax_pow2_abs_sub_cvec_cvec(a,m,x1,x0);
  libis_rmax_pow2_abs_sub_cvec_cvec(b,m,x2,x1);
  libis_rmul_rr(b,b,beta); libis_rmul_rr(b,b,beta); libis_rmul_2exp(b,b,2);
  libis_rsub_rr(a,a,b);
  if(libis_ge_rd(a,0)){ value=1; }else{ value=0; }
  RF(a); RF(b);
  return value;
}

//////////////////////////////////////////////////////////

// beta[i]=2*beta[i-1]^2-1
/**
 @if en
 @brief Keep beta[0] and set beta[i] = 2 beta[i−1]² − 1 for i from 1 to n−1.
 @param[in] n Dimension n.
 @param[in,out] beta Initial data and updated result.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_csolve_newton_beta_by_recur(n, beta);
 @endcode
 @see libis_rmul_rr(), libis_rmul_rd(), libis_radd_rd()
 @else
 @brief beta[0] を保ち、i が 1 から n−1 まで beta[i] = 2 beta[i−1]² − 1 とする。
 @param[in] n 寸法 n。
 @param[in,out] beta 初期値と更新後の値。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_csolve_newton_beta_by_recur(n, beta);
 @endcode
 @see libis_rmul_rr(), libis_rmul_rd(), libis_radd_rd()
 @endif
 */
void libis_csolve_newton_beta_by_recur(int n, rmulti **beta)
{
  int i;
  for(i=1; i<n; i++){ libis_rmul_rr(beta[i],beta[i-1],beta[i-1]); libis_rmul_rd(beta[i],beta[i],2); libis_radd_rd(beta[i],beta[i],-1); }
}

/**
 @if en
 @brief Estimate beta from the sequence mu. If mu contains NaN or any entry is below one, fill beta with NaN and return 1. Otherwise return 0 even at the iteration limit. Round 0.9 times beta[0] down to hundredths and apply the recurrence.
 @param[in] n Dimension n.
 @param[in,out] beta Initial data and updated result.
 @param[in] mu Input mu.
 @param[in] debug Diagnostic verbosity.
 @return 1 for nonpositive n or rejected input, 0 otherwise. A nonpositive n leaves beta unchanged.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_csolve_newton_beta_from_mu(n, beta, mu, debug);
 @endcode
 @see libis_rvec_has_nan(), libis_rvec_ge_d2(), libis_rvec_set_nan(), libis_rset_d(), libis_rset_r()
 @else
 @brief 数列 mu から beta を推定。 入力検査で mu に NaN があるか全要素が 1 以上という条件を満たさなければ beta を NaN にして 1 を返す。その他は反復上限到達時も 0。末尾は beta[0] を 0.9 倍し小数第2位まで切り下げ、漸化式を適用。
 @param[in] n 寸法 n。
 @param[in,out] beta 初期値と更新後の値。
 @param[in] mu 入力 mu。
 @param[in] debug 診断出力の詳細度。
 @return n が非正または入力検査で失敗なら 1、それ以外は 0。n が非正のとき beta は変更しない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_csolve_newton_beta_from_mu(n, beta, mu, debug);
 @endcode
 @see libis_rvec_has_nan(), libis_rvec_ge_d2(), libis_rvec_set_nan(), libis_rset_d(), libis_rset_r()
 @endif
 */
int libis_csolve_newton_beta_from_mu(int n, rmulti **beta, rmulti **mu, int debug)
{
  char *name="libis_csolve_newton_beta_from_mu";
  int i=0,imax=1000,done=0,value=1;
  double beta_min=1.0,eps=1e-15;
  //  double theta_border=1.1;
  rmulti *left=NULL,*right=NULL,*delta=NULL,*theta=NULL;
  // mu>=1?
  if(n<=0) return 1;
  if(libis_rvec_has_nan(n,mu) || !libis_rvec_ge_d2(n,mu,beta_min)){
    libis_rvec_set_nan(n,beta);
    if(debug>0){ printf("[%s] return 1\n",name); }
    return value;
  }
  // begin with [1,mu0], beta0=mu0
  RA(left); RA(right); RA(delta); RA(theta);
  libis_rset_d(left,beta_min); libis_rset_r(right,mu[0]); libis_rset_r(beta[0],right);
  // loop
  do{
    // compute
    libis_csolve_newton_beta_by_recur(n,beta);                                        // set beta with beta0
    if(libis_rvec_ge(n,mu,beta)){ libis_rset_r(left,beta[0]); }else{ libis_rset_r(right,beta[0]); } // shrink
    libis_rsub_rr(delta,right,left); libis_rdiv_rr(delta,delta,right);                            // delta=(right-left)/right
    libis_rmax_div_abs_rvec_rvec(theta,n,mu,beta);                                          // theta=max(mu./beta)
    if(debug>0){ mpfr_printf("[%s] i=%d beta=%.3Re left=%.3Re right=%.3Re delta=%.3Re theta=%.3Re\n",name,i,beta[0],left,right,delta,theta); }
    // next
    i++;
    if(i>=imax){ done=-1;}    
    else if(libis_le_rd(delta,eps)){ done=1; }
    else{ libis_radd_rr(beta[0],left,right); libis_rmul_rd(beta[0],beta[0],0.5); } // beta[0]=(left+right)/2
  }while(!done);
  // round the reduced first term down to hundredths
  libis_rmul_rd(beta[0],beta[0],0.9);
  libis_rmul_rd(beta[0],beta[0],100); libis_rfloor_r(beta[0],beta[0]); libis_rdiv_rd(beta[0],beta[0],100);
  libis_csolve_newton_beta_by_recur(n,beta);
  value=0;
  // done
  if(debug>0){ printf("[%s] return 0\n",name); }
  RF(left); RF(right); RF(delta); RF(theta);
  return value;
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Compare the point residual and the two endpoint vectors obtained by interval evaluation at x.
 @param[in] m Number of equations and unknowns.
 @param[out] norm Largest of the three computed infinity norms.
 @param[out] F Residual vector corresponding to the selected norm.
 @param[in] x Input x.
 @param[in] fF Expression list defining F.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_csolve_func_residual(m, norm, F, x, fF);
 @endcode
 @see libis_cvec_func_list(), libis_icvec_func_list(), libis_rmax_abs_cvec(), libis_gt_rr(), libis_rswap()
 @else
 @brief x での点評価と、区間評価で得た下端・上端の各残差ベクトルを比較する。
 @param[in] m 方程式と未知数の個数。
 @param[out] norm 三つのベクトルについて計算した無限大ノルムの最大値。
 @param[out] F 選択したノルムに対応する残差ベクトル。
 @param[in] x 入力 x。
 @param[in] fF 関数 F を定義する式のリスト。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_csolve_func_residual(m, norm, F, x, fF);
 @endcode
 @see libis_cvec_func_list(), libis_icvec_func_list(), libis_rmax_abs_cvec(), libis_gt_rr(), libis_rswap()
 @endif
 */
void libis_csolve_func_residual(int m, rmulti *norm, cmulti **F, cmulti **x, func_t *fF)
{
  cmulti **F0=NULL,**F1=NULL;
  rmulti *norm0=NULL,*norm1=NULL;
  RA(norm0); RA(norm1); CVA(F0,m); CVA(F1,m);
  // F=F(x)
  libis_cvec_func_list(m,F,fF,m,x);
  // [F0,F1]=F(x)
  libis_icvec_func_list(m,F0,F1,fF,m,x,x);
  // |F|
  libis_rmax_abs_cvec(norm,m,F);
  libis_rmax_abs_cvec(norm0,m,F0);
  libis_rmax_abs_cvec(norm1,m,F1);
  // check
  if(libis_gt_rr(norm1,norm)){ libis_rswap(norm1,norm); libis_cvec_swap(m,F,F1); }
  if(libis_gt_rr(norm0,norm)){ libis_rswap(norm0,norm); libis_cvec_swap(m,F,F0); }
  // done
  RF(norm0); RF(norm1); CVF(F0,m); CVF(F1,m);
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


/**
 @if en
 @brief Update x by Newton iteration for F(x) = 0. A negative step_max selects 100. If any initial component is NaN, replace the entire initial vector with random values.
 @param[in] m Number of equations and unknowns.
 @param[in,out] x Initial data and updated result.
 @param[in] fF Expression list defining F.
 @param[in] step_max Iteration limit.
 @param[in] debug Diagnostic verbosity.
 @return 0 for a zero residual or when the correction norm ratio reaches 1 or more after falling to 0.01 or less. Check the residual separately. A failed solve returns 1, and exhaustion of the update limit returns 1.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_csolve_newton(m, x, fF, step_max, debug);
 @endcode
 @see libis_func_grad(), libis_func_retain(), libis_func_var1_list(), mpfr_printf(), libis_func_print()
 @else
 @brief F(x) = 0 に対するニュートン反復で x を更新する。step_max が負なら 100。初期値に NaN があれば全成分を乱数に置き換える。
 @param[in] m 方程式と未知数の個数。
 @param[in,out] x 初期値と更新後の値。
 @param[in] fF 関数 F を定義する式のリスト。
 @param[in] step_max 反復回数の上限。
 @param[in] debug 診断出力の詳細度。
 @return 残差がゼロ、または補正量のノルムの前回比が 0.01 以下になった後に 1 以上になると 0。残差は別途確認する。求解失敗は 1、更新回数の上限到達は 1。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_csolve_newton(m, x, fF, step_max, debug);
 @endcode
 @see libis_func_grad(), libis_func_retain(), libis_func_var1_list(), mpfr_printf(), libis_func_print()
 @endif
 */
int libis_csolve_newton(int m, cmulti **x, func_t *fF, int step_max, int debug)
{
  char *name="libis_csolve_newton",status=' ';
  int info,n,ret;
  func_t *fJ=NULL;
  cmulti **F=NULL,**J=NULL,**e=NULL;
  rmulti *eta=NULL,*eta_pre=NULL,*mu=NULL,*b=NULL,*a=NULL,*emax=NULL;
  // init
  CVA(F,m); CMA(J,m,m); RA(eta); RA(eta_pre); RA(mu); RA(b); RA(a);
  // begin
  if(step_max<0){ step_max=100; }
  fJ=libis_func_grad(libis_func_retain(fF),libis_func_var1_list(m));
  if(debug>0){
    mpfr_printf("[%s] step_max=%d\n",name,step_max);
    printf("[%s] F(x)=",name); libis_func_print(fF); printf("\n");
    printf("[%s] F'(x)=",name); libis_func_print(fJ); printf("\n");
  }
  // compute
  if(libis_cvec_has_nan(m,x)){ libis_cvec_set_rand(m,x,2,-1); }
  n=0; libis_rset_d(eta_pre,0);
  if(debug>0){ mpfr_printf("[%s] begin x[%d]\n",name,n,n); }
  do{
    // a=|x|
    libis_rmax_abs_cvec(a,m,x);
    // F=F(x)
    libis_cvec_func_list(m,F,fF,m,x);
    // b=|F|
    libis_rmax_abs_cvec(b,m,F);
    // exactly F=0?
    if(libis_eq_rd(b,0)){ libis_csolve_func_residual(m,b,F,x,fF); }
    // if F=0, then...
    if(libis_eq_rd(b,0)){ status='='; }
    else{
      // J=J(x)
      libis_cmat_func_list2(m,m,J,m,fJ,m,x);
      // F=J\F
      libis_csolve(m,1,F,m,J,m,&info);
      if(info){
	// set status
	status='J';
	libis_rset_nan(eta); libis_rset_nan(mu);
      }else{
	// eta=|J\F|
	libis_rmax_abs_cvec(eta,m,F);
	// mu=eta/eta_pre
	libis_rdiv_rr(mu,eta,eta_pre);
	// set status
	if     (n>=step_max)                   { status='/'; }
	else if(status==' ' && libis_le_rd(mu,1e-2)){ status='o'; }
	else if(status=='o' && libis_ge_rd(mu,1))   { status='x'; }
      }
    }
    if(debug>0){
      CVA(e,m); RA(emax);
      info=libis_csolve_krawczyk(m,e,x,fF,0);
      libis_rmax_abs_cvec(emax,m,e);
      if(info){ mpfr_printf("[%s] n=%d [%c]         |x[%d]|=%.1Re |F(x[%d])|=%.1Re |x[%d]-x[%d]|=%.1Re mu=%.1Re\n",name,n,status,n,a,n,b,n+1,n,eta,mu); }
      else    {	mpfr_printf("[%s] n=%d [%c] e=%.0Re |x[%d]|=%.1Re |F(x[%d])|=%.1Re |x[%d]-x[%d]|=%.1Re mu=%.1Re\n",name,n,status,emax,n,a,n,b,n+1,n,eta,mu); }
      CVF(e,m); RF(emax);
    }
    // update x
    if(status==' ' || status=='o'){
      // x=x-J\F
      libis_cvec_sub_cvec_cvec(m,x,x,F);
      // next
      n++;
      libis_rswap(eta,eta_pre);
    }
  }while(status==' ' || status=='o');
  // value
  if     (status=='=' || status=='x'){ ret=0; }
  else if(status=='o' || status==' ' || status=='J'){ ret=1; }
  else                                              { ret=1; }
  if(debug>0){ mpfr_printf("[%s] return x[%d] ret=%d\n",name,n,ret); }
  // done
  CVF(F,m); CMF(J,m,m); RF(eta); RF(eta_pre); RF(mu); RF(b); RF(a);
  fJ=libis_func_del(fJ);
  return ret;
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test a root enclosure using a Krawczyk operator.
 @param[in] m Number of equations and unknowns.
 @param[in,out] e Radius vector. Recompute the entire vector if any entry is NaN. Otherwise use the supplied values.
 @param[in] x Input x.
 @param[in] fF Expression list defining F.
 @param[in] debug Diagnostic verbosity.
 @return 0 on inclusion, 1 otherwise. Failure to invert the Jacobian sets all radii to NaN. A failed test does not disprove existence.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_csolve_krawczyk(m, e, x, fF, debug);
 @endcode
 @see libis_func_grad(), libis_func_retain(), libis_func_var1_list(), libis_func_print(), libis_cvec_func_list()
 @else
 @brief クラフチック作用素で根の包含を検査。
 @param[in] m 方程式と未知数の個数。
 @param[in,out] e 半径ベクトル。NaN が含まれる場合だけ全体を再計算し、それ以外では指定値を使う。
 @param[in] x 入力 x。
 @param[in] fF 関数 F を定義する式のリスト。
 @param[in] debug 診断出力の詳細度。
 @return 包含検査成功時は 0、それ以外は 1。ヤコビ行列の求逆失敗時は全半径を NaN にする。検査失敗から解の不存在は結論できない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_csolve_krawczyk(m, e, x, fF, debug);
 @endcode
 @see libis_func_grad(), libis_func_retain(), libis_func_var1_list(), libis_func_print(), libis_cvec_func_list()
 @endif
 */
int libis_csolve_krawczyk(int m, cmulti **e, cmulti **x, func_t *fF, int debug)
{
  int info,ret=1;
  func_t *fJ=NULL;
  cmulti **L=NULL,**L0=NULL,**L1=NULL,**R=NULL,**M0=NULL,**M1=NULL;
  cmulti **F=NULL,**F0=NULL,**F1=NULL;
  cmulti **X0=NULL,**X1=NULL,**T0=NULL,**T1=NULL;
  cmulti **r0=NULL,**r1=NULL,**H0=NULL,**H1=NULL;
  // begin
  fJ=libis_func_grad(libis_func_retain(fF),libis_func_var1_list(m));
  if(debug>1){ printf("fJ="); libis_func_print(fJ); printf("\n"); }
  CMA(L,m,m); CMA(L0,m,m); CMA(L1,m,m); CMA(R,m,m); CMA(M0,m,m); CMA(M1,m,m);
  CVA(F,m); CVA(F0,m); CVA(F1,m); CVA(X0,m); CVA(X1,m);
  CVA(T0,m); CVA(T1,m); CVA(r0,m); CVA(r1,m); CVA(H0,m); CVA(H1,m);
  // compute
  // F=F(x)
  libis_cvec_func_list(m,F,fF,m,x); if(debug>0){ libis_cvec_print(m,F,"F=",'e',1); }
  // L=F'(x)
  libis_cmat_func_list2(m,m,L,m,fJ,m,x);
  // R=inv(L)
  libis_cmat_set_eye(m,m,R,m); libis_csolve(m,m,R,m,L,m,&info);
  if(info){ libis_cvec_set_nan(m,e); goto cleanup; }
  // e=2*abs(R*F), component by component
  if(libis_cvec_has_nan(m,e)){
    libis_cvec_mul_cmat_cvec(m,m,e,R,m,F);
    libis_cvec_absc_cvec(m,e,e);
    libis_cvec_mul_cvec_dscalar(m,e,e,2);
  }
  // [F0,F1]=F(x)
  libis_icvec_func_list(m,F0,F1,fF,m,x,x); if(debug>0){ libis_icvec_print(m,F0,F1,"[F]=",'e',1); }
  // [X0,X1]=[-e,e]
  libis_icvec_pm_cvec(m,X0,X1,e); if(debug>0){ libis_icvec_print(m,X0,X1,"[X]=",'e',1); }
  // [T0,T1]=[x-e,x+e]
  libis_icvec_add_icvec_icvec(m,T0,T1,X0,X1,x,x); if(debug>1){ libis_icvec_print(m,T0,T1,"[T]=",'f',20); }
  // [L0,L1]=F'([T0,T1])
  libis_icmat_func_list2(m,m,L0,L1,m,fJ,m,T0,T1);
  // [M0,M1]=I-R*[L0,L1]
  libis_cmat_set_eye(m,m,M0,m); libis_cmat_set_eye(m,m,M1,m);
  libis_icmat_sub_mmul_icmat_icmat(m,m,m,M0,m,M1,m,R,m,R,m,L0,m,L1,m);
  if(debug>1){ libis_icmat_print(m,m,M0,m,M1,m,"[M]=",'e',1); }
  // H=-R*[F0,F1]+[M0,M1]*X
  libis_cvec_set_zeros(m,H0); libis_cvec_set_zeros(m,H1);
  libis_icvec_sub_mul_icmat_icvec(m,m,H0,H1,R,m,R,m,F0,F1);
  libis_icvec_add_mul_icmat_icvec(m,m,H0,H1,M0,m,M1,m,X0,X1);
  if(debug>0){ libis_icvec_print(m,H0,H1,"[H]=",'e',1); }
  // check X0<=H0 and H1<=X1
  if(libis_cvec_is_number(m,X0) && libis_cvec_is_number(m,X1) &&
     libis_cvec_is_number(m,H0) && libis_cvec_is_number(m,H1) &&
     libis_cvec_lec(m,X0,H0) && libis_cvec_lec(m,H1,X1)){ ret=0; }
  else                                      { ret=1; }
  // done

cleanup:
  CMF(L,m,m); CMF(L0,m,m); CMF(L1,m,m); CMF(R,m,m); CMF(M0,m,m); CMF(M1,m,m);
  CVF(F,m); CVF(F0,m); CVF(F1,m); CVF(X0,m); CVF(X1,m);
  CVF(T0,m); CVF(T1,m); CVF(r0,m); CVF(r1,m); CVF(H0,m); CVF(H1,m);
  fJ=libis_func_del(fJ);
  return ret;
}


//EOF
