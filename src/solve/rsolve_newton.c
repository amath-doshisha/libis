/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<isys.h>

#define RMA(A,M,N,P) { A=libis_rmat_allocate_prec(M,N,P); }
#define RMF(A,M,N)   { A=libis_rmat_free(M,N,A); }
#define RVA(X,N,P)   { X=libis_rvec_allocate_prec(N,P); }
#define RVF(X,N)     { X=libis_rvec_free(N,X); }
#define RA(X,P)      { X=libis_rallocate_prec(P); }
#define RF(X)        { X=libis_rmfree(X); }

/**
 @if en
 @brief Test a root enclosure using a Krawczyk operator.
 @param[in] m Number of equations and unknowns.
 @param[out] e Use its precision and compute every radius.
 @param[in] x Input x.
 @param[in] fF Expression list defining F.
 @param[in] debug Diagnostic verbosity.
 @return 0 on inclusion, 1 otherwise. Failure to invert the Jacobian sets all radii to NaN. A failed test does not disprove existence.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rsolve_krawczyk(m, e, x, fF, debug);
 @endcode
 @see libis_rvec_get_prec_max(), libis_func_grad(), libis_func_retain(), libis_func_var1_list(), libis_func_print()
 @else
 @brief クラフチック作用素で根の包含を検査。
 @param[in] m 方程式と未知数の個数。
 @param[out] e 出力精度を参照した後、半径を全て計算する。
 @param[in] x 入力 x。
 @param[in] fF 関数 F を定義する式のリスト。
 @param[in] debug 診断出力の詳細度。
 @return 包含検査成功時は 0、それ以外は 1。ヤコビ行列の求逆失敗時は全半径を NaN にする。検査失敗から解の不存在は結論できない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rsolve_krawczyk(m, e, x, fF, debug);
 @endcode
 @see libis_rvec_get_prec_max(), libis_func_grad(), libis_func_retain(), libis_func_var1_list(), libis_func_print()
 @endif
 */
int libis_rsolve_krawczyk(int m, rmulti **e, rmulti **x, func_t *fF, int debug)
{
  int info,ret=1,prec;
  func_t *fJ=NULL;
  rmulti **L=NULL,**L0=NULL,**L1=NULL;
  rmulti **R=NULL;
  rmulti **F=NULL,**F0=NULL,**F1=NULL;
  rmulti **X0=NULL,**X1=NULL,**T0=NULL,**T1=NULL;
  rmulti **M0=NULL,**M1=NULL,**r0=NULL,**r1=NULL,**H0=NULL,**H1=NULL;
  // begin
  prec=libis_rvec_get_prec_max(m,e);
  fJ=libis_func_grad(libis_func_retain(fF),libis_func_var1_list(m));
  if(debug>1){ printf("fJ="); libis_func_print(fJ); printf("\n"); }
  RMA(L,m,m,prec); RMA(L0,m,m,prec); RMA(L1,m,m,prec); RMA(R,m,m,prec); RMA(M0,m,m,prec); RMA(M1,m,m,prec);
  RVA(F,m,prec); RVA(F0,m,prec); RVA(F1,m,prec); RVA(X0,m,prec); RVA(X1,m,prec);
  RVA(T0,m,prec); RVA(T1,m,prec); RVA(r0,m,prec); RVA(r1,m,prec); RVA(H0,m,prec); RVA(H1,m,prec);
  // compute
  // L=F'(x)
  libis_rmat_func_list2(m,m,L,m,fJ,m,x);
  // R=inv(L)
  libis_rmat_set_eye(m,m,R,m); libis_rsolve(m,m,R,m,L,m,&info);
  if(info){ libis_rvec_set_nan(m,e); goto cleanup; }
  // F=F(x)
  libis_rvec_func_list(m,F,fF,m,x); if(debug>0){ libis_rvec_print(m,F,"F=",'e',1); }
  // [F0,F1]=F(x)
  libis_irvec_func_list(m,F0,F1,fF,m,x,x); if(debug>0){ libis_irvec_print(m,F0,F1,"[F]=",'e',1); }
  // e=2*abs(R*F), component by component
  libis_rvec_mul_rmat_rvec(m,m,e,R,m,F); libis_rvec_abs_rvec(m,e,e); libis_rvec_mul_rvec_dscalar(m,e,e,2);
  // [X0,X1]=[-e,e]
  libis_irvec_pm_rvec(m,X0,X1,e); if(debug>0){ libis_irvec_print(m,X0,X1,"[X]=",'e',1); }
  // [T0,T1]=[x-e,x+e]
  libis_irvec_add_irvec_irvec(m,T0,T1,X0,X1,x,x); if(debug>1){ libis_irvec_print(m,T0,T1,"[T]=",'f',20); }
  // [L0,L1]=F'([T0,T1])
  libis_irmat_func_list2(m,m,L0,L1,m,fJ,m,T0,T1);
  // [M0,M1]=I-R*[L0,L1]
  libis_rmat_set_eye(m,m,M0,m); libis_rmat_set_eye(m,m,M1,m);
  libis_irmat_sub_mmul_irmat_irmat(m,m,m,M0,m,M1,m,R,m,R,m,L0,m,L1,m);
  if(debug>1){ libis_irmat_print(m,m,M0,m,M1,m,"[M]=",'e',1); }
  // H=-R*[F0,F1]+[M0,M1]*X
  libis_rvec_set_zeros(m,H0); libis_rvec_set_zeros(m,H1);
  libis_irvec_sub_mul_irmat_irvec(m,m,H0,H1,R,m,R,m,F0,F1);
  libis_irvec_add_mul_irmat_irvec(m,m,H0,H1,M0,m,M1,m,X0,X1);
  if(debug>0){ libis_irvec_print(m,H0,H1,"[H]=",'e',1); }
  // check X0<=H0 and H1<=X1
  if(libis_rvec_is_number(m,X0) && libis_rvec_is_number(m,X1) &&
     libis_rvec_is_number(m,H0) && libis_rvec_is_number(m,H1) &&
     libis_rvec_le(m,X0,H0) && libis_rvec_le(m,H1,X1)){ ret=0; }
  else                                    { ret=1; }
  // done

cleanup:
  RMF(L,m,m); RMF(L0,m,m); RMF(L1,m,m); RMF(R,m,m); RMF(M0,m,m); RMF(M1,m,m);
  RVF(F,m); RVF(F0,m); RVF(F1,m); RVF(X0,m); RVF(X1,m);
  RVF(T0,m); RVF(T1,m); RVF(r0,m); RVF(r1,m); RVF(H0,m); RVF(H1,m);
  fJ=libis_func_del(fJ);
  return ret;
}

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
 libis_rsolve_func_residual(m, norm, F, x, fF);
 @endcode
 @see libis_rget_prec(), libis_rvec_get_prec_max(), libis_rvec_func_list(), libis_irvec_func_list(), libis_rmax_abs_rvec()
 @else
 @brief x での点評価と、区間評価で得た下端・上端の各残差ベクトルを比較する。
 @param[in] m 方程式と未知数の個数。
 @param[out] norm 三つのベクトルについて計算した無限大ノルムの最大値。
 @param[out] F 選択したノルムに対応する残差ベクトル。
 @param[in] x 入力 x。
 @param[in] fF 関数 F を定義する式のリスト。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_rsolve_func_residual(m, norm, F, x, fF);
 @endcode
 @see libis_rget_prec(), libis_rvec_get_prec_max(), libis_rvec_func_list(), libis_irvec_func_list(), libis_rmax_abs_rvec()
 @endif
 */
void libis_rsolve_func_residual(int m, rmulti *norm, rmulti **F, rmulti **x, func_t *fF)
{
  int prec,p0,p1;
  rmulti **F0=NULL,**F1=NULL,*norm0=NULL,*norm1=NULL;
  p0=libis_rget_prec(norm);
  p1=libis_rvec_get_prec_max(m,F);
  prec=MAX2(p0,p1);
  RA(norm0,prec); RA(norm1,prec); RVA(F0,m,prec); RVA(F1,m,prec);
  // F=F(x)
  libis_rvec_func_list(m,F,fF,m,x);
  // [F0,F1]=F(x)
  libis_irvec_func_list(m,F0,F1,fF,m,x,x);
  // |F|
  libis_rmax_abs_rvec(norm,m,F);
  libis_rmax_abs_rvec(norm0,m,F0);
  libis_rmax_abs_rvec(norm1,m,F1);
  // check
  if(libis_gt_rr(norm1,norm)){ libis_rswap(norm1,norm); libis_rvec_swap(m,F,F1); }
  if(libis_gt_rr(norm0,norm)){ libis_rswap(norm0,norm); libis_rvec_swap(m,F,F0); }
  // done
  RF(norm0); RF(norm1); RVF(F0,m); RVF(F1,m);
}

/**
 @if en
 @brief Update x by Newton iteration for F(x) = 0. A negative step_max selects 100. If any initial component is NaN, replace the entire initial vector with random values.
 @param[in] m Number of equations and unknowns.
 @param[in,out] x Initial data and updated result.
 @param[in] fF Expression list defining F.
 @param[in] step_max Iteration limit.
 @param[in] debug Diagnostic verbosity.
 @return RSOLVE_NEWTON_SUCCESS for a zero residual or when the correction norm ratio reaches 1 or more after falling to 0.01 or less. Check the residual separately. A failed solve returns RSOLVE_NEWTON_FAILED, and exhaustion of the update limit returns RSOLVE_NEWTON_FAILED_STEPMAX.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_rsolve_newton(m, x, fF, step_max, debug);
 @endcode
 @see libis_rvec_get_prec_max(), libis_func_grad(), libis_func_retain(), libis_func_var1_list(), mpfr_printf()
 @else
 @brief F(x) = 0 に対するニュートン反復で x を更新する。step_max が負なら 100。初期値に NaN があれば全成分を乱数に置き換える。
 @param[in] m 方程式と未知数の個数。
 @param[in,out] x 初期値と更新後の値。
 @param[in] fF 関数 F を定義する式のリスト。
 @param[in] step_max 反復回数の上限。
 @param[in] debug 診断出力の詳細度。
 @return 残差がゼロ、または補正量のノルムの前回比が 0.01 以下になった後に 1 以上になると RSOLVE_NEWTON_SUCCESS。残差は別途確認する。求解失敗は RSOLVE_NEWTON_FAILED、更新回数の上限到達は RSOLVE_NEWTON_FAILED_STEPMAX。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_rsolve_newton(m, x, fF, step_max, debug);
 @endcode
 @see libis_rvec_get_prec_max(), libis_func_grad(), libis_func_retain(), libis_func_var1_list(), mpfr_printf()
 @endif
 */
int libis_rsolve_newton(int m, rmulti **x, func_t *fF, int step_max, int debug)
{
  char *name="libis_rsolve_newton",status=' ';
  int info,n,ret,prec;
  func_t *fJ=NULL;
  rmulti **F=NULL,**J=NULL,*eta=NULL,*eta_pre=NULL,*mu=NULL,*b=NULL,*a=NULL,**e=NULL,*emax=NULL;
  // init
  prec=libis_rvec_get_prec_max(m,x);
  RVA(F,m,prec); RMA(J,m,m,prec); RA(eta,prec); RA(eta_pre,prec); RA(mu,prec); RA(b,prec); RA(a,prec);
  // begin
  if(step_max<0){ step_max=100; }
  fJ=libis_func_grad(libis_func_retain(fF),libis_func_var1_list(m));
  if(debug>0){
    mpfr_printf("[%s] step_max=%d\n",name,step_max);
    printf("[%s] F(x)=",name); libis_func_print(fF); printf("\n");
    printf("[%s] F'(x)=",name); libis_func_print(fJ); printf("\n");
  }
  // compute
  if(libis_rvec_has_nan(m,x)){ libis_rvec_set_rand(m,x,2,-1); }
  n=0; libis_rset_d(eta_pre,0);
  if(debug>0){ mpfr_printf("[%s] begin x[%d]\n",name,n,n); }
  do{
    // a=|x|
    libis_rmax_abs_rvec(a,m,x);
    // F=F(x)
    libis_rvec_func_list(m,F,fF,m,x);
    // b=|F|
    libis_rmax_abs_rvec(b,m,F);
    // exactly F=0?
    if(libis_eq_rd(b,0)){ libis_rsolve_func_residual(m,b,F,x,fF); }
    // if F=0, then...
    if(libis_eq_rd(b,0)){ status='-'; }
    else{
      // J=J(x)
      libis_rmat_func_list2(m,m,J,m,fJ,m,x);
      // F=J\F
      libis_rsolve(m,1,F,m,J,m,&info);
      if(info){
	// set status
	status='x';
	libis_rset_nan(eta); libis_rset_nan(mu);
      }else{
	// eta=|J\F|
	libis_rmax_abs_rvec(eta,m,F);
	// mu=eta/eta_pre
	libis_rdiv_rr(mu,eta,eta_pre);
	// set status
	if     (n>=step_max)                   { status='/'; }
	else if(status==' ' && libis_le_rd(mu,1e-2)){ status='o'; }
	else if(status=='o' && libis_ge_rd(mu,1))   { status='='; }
      }
    }
    if(debug>0){
      RVA(e,m,prec); RA(emax,prec);
      info=libis_rsolve_krawczyk(m,e,x,fF,0);
      libis_rmax_abs_rvec(emax,m,e);
      if(info){ mpfr_printf("[%s] n=%d [%c]         |x%d|=%.0Re |F(x%d)|=%.0Re |x%d-x%d|=%.0Re mu=%.0Re\n",name,n,status,n,a,n,b,n+1,n,eta,mu); }
      else    { mpfr_printf("[%s] n=%d [%c] e=%.0Re |x%d|=%.0Re |F(x%d)|=%.0Re |x%d-x%d|=%.0Re mu=%.0Re\n",name,n,status,emax,n,a,n,b,n+1,n,eta,mu); }
      RVF(e,m); RF(emax);
    }
    // update x
    if(status==' ' || status=='o'){
      // x=x-J\F
      libis_rvec_sub_rvec_rvec(m,x,x,F);
      // next
      n++;
      libis_rswap(eta,eta_pre);
    }
  }while(status==' ' || status=='o');
  // value
  if     (status=='/'){ ret=RSOLVE_NEWTON_FAILED_STEPMAX; }
  else if(status=='-'){ ret=RSOLVE_NEWTON_SUCCESS; }
  else if(status=='='){ ret=RSOLVE_NEWTON_SUCCESS; }
  else if(status=='o'){ ret=RSOLVE_NEWTON_FAILED_MORESTEP; }
  else if(status==' '){ ret=RSOLVE_NEWTON_FAILED_STEPMAX; }
  else                { ret=RSOLVE_NEWTON_FAILED; }
  if(debug>0){ mpfr_printf("[%s] return x[%d] ret=%d\n",name,n,ret); }
  // done
  RVF(F,m); RMF(J,m,m); RF(eta); RF(eta_pre); RF(mu); RF(b); RF(a);
  fJ=libis_func_del(fJ);
  return ret;
}

//EOF
