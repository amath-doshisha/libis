/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<isys.h>

/**
 @file  reig_hqr.c
 @brief 多倍長精度実数型rmultiによるHessenberg型行列に前処理をした後にQR法で固有値を計算.
 @details rmulti型の関数に関する定義は @ref rmulti.c を参照のこと.
          rmulti型のベクトルの関数に関する定義は @ref rvec.c を参照のこと.
          rmulti型の行列の関数に関する定義は @ref rmat.c を参照のこと.
          rmulti型の固有値問題に関する定義は @ref reig.c を参照のこと.
 */

#define RA(X,P) ((X)=rallocate_prec(P));
#define RF(X) ((X)=rmfree(X))
#define NAME_HQR "reig_hqr"

/** @name 固有値計算に関する関数 */
/** @{ */

/**
 @if en
 @brief Compute eigenvalues by the Hessenberg QR routine.
 @param[in] n Dimension n.
 @param[out] lambda Result storage for lambda.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_hqr(n, lambda, A, LDA, debug);
 @endcode
 @see cvec_get_prec_max(), rmat_allocate_prec(), rmat_print(), rhsnbrg_simtr(), reig_hqr_main(), Golub and Van Loan, Matrix Computations.
 @else
 @brief ヘッセンベルグ形の QR 法で固有値を計算。
 @param[in] n 寸法 n。
 @param[out] lambda 結果 lambda の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_hqr(n, lambda, A, LDA, debug);
 @endcode
 @see cvec_get_prec_max(), rmat_allocate_prec(), rmat_print(), rhsnbrg_simtr(), reig_hqr_main(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void reig_hqr(int n, cmulti **lambda, rmulti **A, int LDA, int debug)
{
  int prec;
  rmulti **B=NULL;
  // allocate
  prec=cvec_get_prec_max(n,lambda);
  B=rmat_allocate_prec(n,n,prec);
  if(debug>=3){ printf("[%s] input matrix:\n",NAME_HQR); rmat_print(n,n,A,LDA,"A=",'f',2); }
  // convert to Hessenberg-type matrix
  if(debug>=1){ printf("[%s] converting to Hessenberg-type:\n",NAME_HQR); }
  if(debug>=3){ rmat_print(n,n,B,n,"A=",'f',2); }
  rhsnbrg_simtr(n,B,n,A,LDA);
  // compute eigenvalues
  if(debug>=1){ printf("[%s] computing eigenvalues:\n",NAME_HQR); }
  reig_hqr_main(n,lambda,B,n,debug);
  // sort
  cvec_sort(n,lambda,NULL);
  cvec_reverse(n,lambda);
  // done
  if(debug>=3){ printf("[%s] done:\n",NAME_HQR); rmat_print(n,n,B,n,"A=",'f',2); }
  B=rmat_free(n,n,B);
}

/** @} */

/** @name 固有値計算に関する関数 */
/** @{ */

/**
 @if en
 @brief Compute QR eigenvalues and write the transformed matrix to B.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[out] lambda Result storage for lambda.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_hqr_mt(m, n, B, LDB, lambda, A, LDA, debug);
 @endcode
 @see rmat_print(), rhsnbrg_simtr(), reig_hqr_main(), cvec_sort(), cvec_reverse(), Golub and Van Loan, Matrix Computations.
 @else
 @brief QR 法で固有値を計算して変換行列を B に格納。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[out] lambda 結果 lambda の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_hqr_mt(m, n, B, LDB, lambda, A, LDA, debug);
 @endcode
 @see rmat_print(), rhsnbrg_simtr(), reig_hqr_main(), cvec_sort(), cvec_reverse(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void reig_hqr_mt(int m, int n, rmulti **B, int LDB, cmulti **lambda, rmulti **A, int LDA, int debug)
{
  if(debug>=3){ printf("[%s] input matrix:\n",NAME_HQR); rmat_print(m,n,A,LDA,"A=",'f',2); }
  // convert to Hessenberg-type matrix
  if(debug>=1){ printf("[%s] converting to Hessenberg-type:\n",NAME_HQR); }
  if(debug>=3){ rmat_print(m,n,B,LDB,"A=",'f',2); }
  rhsnbrg_simtr(n,B,LDB,A,LDA);
  // compute eigenvalues
  if(debug>=1){ printf("[%s] computing eigenvalues:\n",NAME_HQR); }
  reig_hqr_main(n,lambda,B,LDB,debug);
  // sort
  cvec_sort(n,lambda,NULL);
  cvec_reverse(n,lambda);
  // done
  if(debug>=3){ printf("[%s] done:\n",NAME_HQR); rmat_print(m,n,B,LDB,"A=",'f',2); }
}

/** @} */

/////////////////////////////////////////////////////////////////////////////////////////////////////

/** @name 固有値計算に関する関数（ユーザが直接呼び出してはいけない関数） */
/** @{ */

/**
 @if en
 @brief Run the QR iteration on Hessenberg storage.
 @param[in] n Dimension n.
 @param[out] lambda Result storage for lambda.
 @param[in,out] A Initial data and updated result.
 @param[in] LDA Leading dimension in elements.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 reig_hqr_main(n, lambda, A, LDA, debug);
 @endcode
 @see cvec_get_prec_max(), rallocate_prec(), reig_hqr_calculate_norm(), rset_zero(), radd_abs_abs_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief ヘッセンベルグ形の格納領域で QR 反復。
 @param[in] n 寸法 n。
 @param[out] lambda 結果 lambda の格納先。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 reig_hqr_main(n, lambda, A, LDA, debug);
 @endcode
 @see cvec_get_prec_max(), rallocate_prec(), reig_hqr_calculate_norm(), rset_zero(), radd_abs_abs_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void reig_hqr_main(int n, cmulti **lambda, rmulti **A, int LDA, int debug)
{
  int nn; // 残りの大きさ
  int prec,i,j,k,l,m,its,mmin;
  rmulti *anorm=NULL,*p=NULL,*q=NULL,*r=NULL,*s=NULL,*t=NULL,*u=NULL,*v=NULL,*w=NULL,*x=NULL,*y=NULL,*z=NULL;  
  //allocate
  prec=cvec_get_prec_max(n,lambda);
  anorm=rallocate_prec(prec);
  RA(p,prec); RA(q,prec); RA(r,prec); RA(s,prec); RA(t,prec);
  RA(u,prec); RA(v,prec); RA(w,prec); RA(x,prec); RA(y,prec); RA(z,prec);
  // anorm=......
  reig_hqr_calculate_norm(anorm,n,A,LDA);  
  // t=0
  rset_zero(t);
  // compute
  nn=n;
  while(nn>=1){
    // 反復回数をリセット
    its=0;
    do{
      if(debug>=2){ printf("[%s] size=%d itr=%d\n",NAME_HQR,nn,its); }
      // 収束しているか
      for(l=nn; l>=2; l--){
	// s=abs(A(l-2,l-2))+abs(A(l-1,l-1))
	radd_abs_abs_rr(s,MAT(A,l-2,l-2,LDA),MAT(A,l-1,l-1,LDA));
	// s=anorm if s==0
	if(ris_zero(s)){ rset_r(s,anorm); }
	// break if s+abs(A(l-1,l-2))==s
	if(reig_hqr_test_UDE(s,MAT(A,l-1,l-2,LDA))){ break; }
      }
      // x=A(n-1,n-1)
      rset_r(x,MAT(A,nn-1,nn-1,LDA));
      // ブロック1
      if(l==nn){
	// 実固有値に収束している場合
	// lambda(n-1)=x+t
	radd_rr(C_R(lambda[nn-1]),x,t); rset_zero(C_I(lambda[nn-1]));
	if(debug>=1){ mpfr_printf("[%s] lambda[%04d]=%+.15Re %+.15Re\n",NAME_HQR,nn-1,C_R(lambda[nn-1]),C_I(lambda[nn-1])); }
	// サイズを1だけ減次
	nn=nn-1;
      }else{
	// ブロック2以上
	// y=A(n-2,n-2)
	rset_r(y,MAT(A,nn-2,nn-2,LDA));
	// w=A(n-1,n-2)*A(n-2,n-1)
	rmul_rr(w,MAT(A,nn-1,nn-2,LDA),MAT(A,nn-2,nn-1,LDA));
	//
	if(l==(nn-1)){
	  // p=(y-x)/2
	  rsub_rr(p,y,x); rmul_rd(p,p,0.5);
	  // q=(y-x)^2/4+w
	  rmul_rr(q,p,p); radd_rr(q,q,w);
	  // z=sqrt(abs((y-x)^2/4+w))
	  rabs_r(z,q); rsqrt_r(z,z);
	  // x=x+t
	  radd_rr(x,x,t);
	  // if q>=0 then
	  if(ris_positive(q) || ris_zero(q)){
	    // 2つの実固有値に収束している場合
	    // z=abs(z)*sgn(p)
	    rabs_r(z,z); rmul_rd(z,z,rget_sgn_not0(p));
	    // z+=p
	    radd_rr(z,z,p);
	    // if z==0, then
	    if(ris_zero(z)){
	      // lambda(n-1)=x+z
	      radd_rr(C_R(lambda[nn-1]),x,z); rset_zero(C_I(lambda[nn-1]));
	    }else{
	      // lambda(n-1)=x-w/z
	      rdiv_rr(C_R(lambda[nn-1]),w,z); rsub_rr(C_R(lambda[nn-1]),x,C_R(lambda[nn-1])); rset_zero(C_I(lambda[nn-1]));
	    }
	    // lambda(n-2)=x+z
	    radd_rr(C_R(lambda[nn-2]),x,z); rset_zero(C_I(lambda[nn-2]));
	  }else{
	    // 複素固有値に収束している場合
	    // lambda(n-1)=(x+p)+I*z
	    radd_rr(C_R(lambda[nn-1]),x,p); rset_r(C_I(lambda[nn-1]),z);
	    // lambda(n-2)=(x+p)-I*z
	    radd_rr(C_R(lambda[nn-2]),x,p); rneg_r(C_I(lambda[nn-2]),z);
	  }
	  if(debug>=1){
	    mpfr_printf("[%s] lambda[%04d]=%+.15Re %+.15Re\n",NAME_HQR,nn-1,C_R(lambda[nn-1]),C_I(lambda[nn-1]));
	    mpfr_printf("[%s] lambda[%04d]=%+.15Re %+.15Re\n",NAME_HQR,nn-2,C_R(lambda[nn-2]),C_I(lambda[nn-2]));
	  }
	  // サイズを2だけ減次
	  nn=nn-2;
	}else{
	  // 収束していない場合
	  if(its==100) { ERROR_AT; LIBIS_FAIL(); }
	  if((its%10)==0){
	    // t+=x
	    radd_rr(t,t,x);
	    // 原点シフト
	    for(i=0; i<nn; i++){ rsub_rr(MAT(A,i,i,LDA),MAT(A,i,i,LDA),x); }
	    // s=abs(A(n-1,n-2))+abs(A(n-2,n-3))
	    radd_abs_abs_rr(s,MAT(A,nn-1,nn-2,LDA),MAT(A,nn-2,nn-3,LDA));
	    // y=s*0.75
	    rmul_rd(y,s,0.750);
	    // x=s*0.75
	    rmul_rd(x,s,0.750);
	    // w=s^2
	    rmul_rr(w,s,s);
	    // w=w*(-0.4375)
	    rmul_rd(w,w,-0.4375);
	  }
	  // 反復回数を増やす
	  ++its;
	  for(m=(nn-2); m>=l; m--){
	    rset_r(z,MAT(A,m-1,m-1,LDA));
	    rsub_rr(r,x,z);
	    rsub_rr(s,y,z);	    
	    reig_hqr_calculate_formula_11_6_23_p(p,r,s,w,MAT(A,m,m-1,LDA),MAT(A,m-1,m,LDA));
	    reig_hqr_calculate_formula_11_6_23_q(q,MAT(A,m,m,LDA),r,s,z);
	    rset_r(r,MAT(A,m+1,m,LDA));
	    radd_abs_abs_abs(s,p,q,r);
	    reig_hqr_scale(p,q,r,s);
	    if(m==l){ break; }
	    reig_hqr_calculate_formula_11_6_26_u(u,MAT(A,m-1,m-2,LDA),q,r);
	    reig_hqr_calculate_formula_11_6_26_v(v,MAT(A,m-2,m-2,LDA),MAT(A,m,m,LDA),p,z);
	    if(reig_hqr_test_formula_11_6_26(u,v)){ break; }
	  }
	  for(i=m+2; i<=nn; i++){
	    rset_d(MAT(A,i-1,i-3,LDA),0.0);
	    if(i!=(m+2)){ rset_d(MAT(A,i-1,i-4,LDA),0.0); }
	  }
	  for(k=m; k<=nn-1; k++){
	    if(k!=m){
	      rset_r(p,MAT(A,k-1,k-2,LDA));
	      rset_r(q,MAT(A,k,k-2,LDA));
	      rset_zero(r);
	      if(k!=(nn-1)){ rset_r(r,MAT(A,k+1,k-2,LDA)); }
	      radd_abs_abs_abs(x,p,q,r);
	      if(ris_zero(x)!=1){ reig_hqr_scale(p,q,r,x); }
	    }
	    reig_hqr_calculate_formula_11_6_25(s,p,q,r);
	    if(ris_zero(s)!=1){
	      if(k==m){
		if(l!=m) { rneg_r(MAT(A,k-1,k-2,LDA),MAT(A,k-1,k-2,LDA)); }
	      }else{ 
		rmul_rr(MAT(A,k-1,k-2,LDA),s,x); 
		rneg_r(MAT(A,k-1,k-2,LDA),MAT(A,k-1,k-2,LDA)); 
	      }
	      radd_rr(p,p,s);
	      rdiv_rr(x,p,s);
	      rdiv_rr(y,q,s);
	      rdiv_rr(z,r,s);
	      rdiv_rr(q,q,p);
	      rdiv_rr(r,r,p);
	      for(j=k;j<=nn;j++){
		rmul_rr(p,q,MAT(A,k,j-1,LDA));
		radd_rr(p,p,MAT(A,k-1,j-1,LDA));
		if(k!=(nn-1)){
		  radd_mul_rr(p,r,MAT(A,k+1,j-1,LDA));
		  rsub_mul_rr(MAT(A,k+1,j-1,LDA),p,z);
		}
		rsub_mul_rr(MAT(A,k,j-1,LDA),p,y);
		rsub_mul_rr(MAT(A,k-1,j-1,LDA),p,x);
	      }
	      if(nn<(k+3)) { mmin=nn;  }
	      else         { mmin=k+3; }
	      for(i=l;i<=mmin;i++){
		rmul_rr(p,x,MAT(A,i-1,k-1,LDA));
		radd_mul_rr(p,y,MAT(A,i-1,k,LDA));
		if(k!=(nn-1)){
		  radd_mul_rr(p,z,MAT(A,i-1,k+1,LDA));
		  rsub_mul_rr(MAT(A,i-1,k+1,LDA),p,r);
		}
		rsub_mul_rr(MAT(A,i-1,k,LDA),p,q);
		rsub_rr(MAT(A,i-1,k-1,LDA),MAT(A,i-1,k-1,LDA),p);
	      }
	    }
	  }
	}
      }
    }while(l<nn-1);
  }
  if(debug>=1){ printf("[%s] done.\n",NAME_HQR); }
  // free
  RF(anorm); RF(p); RF(q); RF(r); RF(s); RF(t); RF(u); RF(v); RF(w); RF(x); RF(y); RF(z);  
}

/////////////////////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Compute the scale for QR convergence checks.
 @param[out] anorm Result storage for anorm.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_hqr_calculate_norm(anorm, n, A, LDA);
 @endcode
 @see rabs_r(), radd_abs_r(), Golub and Van Loan, Matrix Computations.
 @else
 @brief QR 法の収束判定用の尺度を計算。
 @param[out] anorm 結果 anorm の格納先。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_hqr_calculate_norm(anorm, n, A, LDA);
 @endcode
 @see rabs_r(), radd_abs_r(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void reig_hqr_calculate_norm(rmulti *anorm, int n, rmulti **A, int LDA)
{
  int i,j;
  rabs_r(anorm,MAT(A,0,0,LDA));
  for(i=1; i<n; i++){
    for(j=(i-1); j<n; j++){
      radd_abs_r(anorm,MAT(A,i,j,LDA));
    }
  }
}

/**
 @if en
 @brief Compute p = (r s − w)/a1 + a2.
 @param[out] p Result storage for p.
 @param[in] r Input r.
 @param[in] s Input s.
 @param[in] w Input w.
 @param[in] a1 Input a1.
 @param[in] a2 Input a2.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_hqr_calculate_formula_11_6_23_p(p, r, s, w, a1, a2);
 @endcode
 @see rmul_rr(), rsub_rr(), rdiv_rr(), radd_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief p = (r s − w)/a1 + a2 を計算。
 @param[out] p 結果 p の格納先。
 @param[in] r 入力 r。
 @param[in] s 入力 s。
 @param[in] w 入力 w。
 @param[in] a1 入力 a1。
 @param[in] a2 入力 a2。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_hqr_calculate_formula_11_6_23_p(p, r, s, w, a1, a2);
 @endcode
 @see rmul_rr(), rsub_rr(), rdiv_rr(), radd_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void reig_hqr_calculate_formula_11_6_23_p(rmulti *p, rmulti *r, rmulti *s, rmulti *w, rmulti *a1, rmulti *a2)
{
  rmul_rr(p,r,s);  // p=r*s
  rsub_rr(p,p,w);  // p=r*s-w
  rdiv_rr(p,p,a1); // p=(r*s-w)/a1
  radd_rr(p,p,a2); // p=(r*s-w)/a1+a2
}

/**
 @if en
 @brief Compute q = a − z − r − s.
 @param[out] q Result storage for q.
 @param[in] a Input a.
 @param[in] r Input r.
 @param[in] s Input s.
 @param[in] z Input z.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_hqr_calculate_formula_11_6_23_q(q, a, r, s, z);
 @endcode
 @see rsub_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief q = a − z − r − s を計算。
 @param[out] q 結果 q の格納先。
 @param[in] a 入力 a。
 @param[in] r 入力 r。
 @param[in] s 入力 s。
 @param[in] z 入力 z。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_hqr_calculate_formula_11_6_23_q(q, a, r, s, z);
 @endcode
 @see rsub_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void reig_hqr_calculate_formula_11_6_23_q(rmulti *q, rmulti *a, rmulti *r, rmulti *s, rmulti *z)
{
  rsub_rr(q,a,z); // q=a-z
  rsub_rr(q,q,r); // q=a-(z+r)
  rsub_rr(q,q,s); // q=a-(z+r+s)
}

/**
 @if en
 @brief Compute s = sign(p) sqrt(p² + q² + r²), treating zero as positive.
 @param[out] s Result storage for s.
 @param[in] p Input p.
 @param[in] q Input q.
 @param[in] r Input r.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_hqr_calculate_formula_11_6_25(s, p, q, r);
 @endcode
 @see rget_prec(), rmul_rr(), radd_rr(), rsqrt_r(), rmul_rd(), Golub and Van Loan, Matrix Computations.
 @else
 @brief s = sign(p) sqrt(p² + q² + r²) を計算。ゼロは正として扱う。
 @param[out] s 結果 s の格納先。
 @param[in] p 入力 p。
 @param[in] q 入力 q。
 @param[in] r 入力 r。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_hqr_calculate_formula_11_6_25(s, p, q, r);
 @endcode
 @see rget_prec(), rmul_rr(), radd_rr(), rsqrt_r(), rmul_rd(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void reig_hqr_calculate_formula_11_6_25(rmulti *s, rmulti *p, rmulti *q, rmulti *r)
{
  int prec;
  rmulti *X=NULL,*Y=NULL;
  // init
  prec=rget_prec(s);
  RA(X,prec); RA(Y,prec);
  // compute
  rmul_rr(s,p,p); // s=p^2
  rmul_rr(X,q,q); // X=q^2
  rmul_rr(Y,r,r); // Y=r^2
  radd_rr(s,s,X); // s=p^2+q^2
  radd_rr(s,s,Y); // s=p^2+q^2+r-2
  rsqrt_r(s,s);  // s=sqrt(p^2+q^2+r-2)
  rmul_rd(s,s,rget_sgn_not0(p)); // s=sqrt(p^2+q^2+r-2)*sgn(p)
  // done
  RF(X); RF(Y);
}

/**
 @if en
 @brief Compute u = abs(a) (abs(q) + abs(r)).
 @param[out] u Result storage for u.
 @param[in] a Input a.
 @param[in] q Input q.
 @param[in] r Input r.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_hqr_calculate_formula_11_6_26_u(u, a, q, r);
 @endcode
 @see rget_prec(), radd_abs_abs_rr(), rabs_r(), rmul_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief u = abs(a) (abs(q) + abs(r)) を計算。
 @param[out] u 結果 u の格納先。
 @param[in] a 入力 a。
 @param[in] q 入力 q。
 @param[in] r 入力 r。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_hqr_calculate_formula_11_6_26_u(u, a, q, r);
 @endcode
 @see rget_prec(), radd_abs_abs_rr(), rabs_r(), rmul_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void reig_hqr_calculate_formula_11_6_26_u(rmulti *u, rmulti *a, rmulti *q, rmulti *r)
{
  int prec;
  rmulti *X=NULL;  
  // init
  prec=rget_prec(u);
  RA(X,prec);
  // compute
  radd_abs_abs_rr(X,q,r); // X=abs(q)+abs(r)
  rabs_r(u,a);          // u=abs(a)
  rmul_rr(u,u,X);        // u=abs(a)*(abs(q)+abs(r))
  // done
  RF(X);
}

/**
 @if en
 @brief Compute v = abs(p) (abs(a1) + abs(z) + abs(a2)).
 @param[out] v Result storage for v.
 @param[in] a1 Input a1.
 @param[in] a2 Input a2.
 @param[in] p Input p.
 @param[in] z Input z.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_hqr_calculate_formula_11_6_26_v(v, a1, a2, p, z);
 @endcode
 @see rget_prec(), radd_abs_abs_abs(), rabs_r(), rmul_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief v = abs(p) (abs(a1) + abs(z) + abs(a2)) を計算。
 @param[out] v 結果 v の格納先。
 @param[in] a1 入力 a1。
 @param[in] a2 入力 a2。
 @param[in] p 入力 p。
 @param[in] z 入力 z。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_hqr_calculate_formula_11_6_26_v(v, a1, a2, p, z);
 @endcode
 @see rget_prec(), radd_abs_abs_abs(), rabs_r(), rmul_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void reig_hqr_calculate_formula_11_6_26_v(rmulti *v, rmulti *a1, rmulti *a2, rmulti *p, rmulti *z)
{
  int prec;
  rmulti *X=NULL;
  // init
  prec=rget_prec(v);
  RA(X,prec);
  // compute
  radd_abs_abs_abs(X,a1,z,a2); // X=abs(a1)+abs(z)+abs(a2)
  rabs_r(v,p);              // v=abs(p)
  rmul_rr(v,v,X);            // v=abs(p)*(abs(a1)+abs(z)+abs(a2))
  // done
  RF(X);
}

/**
 @if en
 @brief Test the QR splitting criterion for u and v.
 @param[in] u Input u.
 @param[in] v Input v.
 @return Test the QR splitting criterion for u and v (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `k`.
 @code{.c}
 int result = reig_hqr_test_formula_11_6_26(u, v);
 @endcode
 @see rget_prec(), radd_rr(), eq_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief u と v による QR 分割条件の判定。
 @param[in] u 入力 u。
 @param[in] v 入力 v。
 @return u と v による QR 分割条件の判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `k`。
 @code{.c}
 int result = reig_hqr_test_formula_11_6_26(u, v);
 @endcode
 @see rget_prec(), radd_rr(), eq_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int reig_hqr_test_formula_11_6_26(rmulti *u, rmulti *v)
{
  int k,prec;
  rmulti *X=NULL;
  // init
  prec=rget_prec(v);
  RA(X,prec);
  // compute
  radd_rr(X,u,v);  // X=u+v
  k=eq_rr(X,v);   // u+v==v
  // done
  RF(X);
  return k;
}

/**
 @if en
 @brief Test whether adding abs(a) leaves s unchanged at its precision.
 @param[in] s Input s.
 @param[in] a Input a.
 @return Test whether adding abs(a) leaves s unchanged at its precision (int).
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. Return expressions include `k`.
 @code{.c}
 int result = reig_hqr_test_UDE(s, a);
 @endcode
 @see rget_prec(), rabs_r(), radd_rr(), eq_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief s の精度で abs(a) を加えても値が変化しないかを判定。
 @param[in] s 入力 s。
 @param[in] a 入力 a。
 @return s の精度で abs(a) を加えても値が変化しないかを判定（int）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り式の例は `k`。
 @code{.c}
 int result = reig_hqr_test_UDE(s, a);
 @endcode
 @see rget_prec(), rabs_r(), radd_rr(), eq_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int reig_hqr_test_UDE(rmulti *s, rmulti *a)
{
  int prec,k=0;
  rmulti *X=NULL;
  // init
  prec=rget_prec(s);
  RA(X,prec);
  // compute
  rabs_r(X,a);        // X=abs(a)
  radd_rr(X,X,s);      // X=abs(a)+s
  k=eq_rr(X,s);       // (abs(a)+s==s)
  // done
  RF(X);
  return k;
}

/**
 @if en
 @brief Divide p, q and r by the nonzero scale s.
 @param[in,out] p Initial data and updated result.
 @param[in,out] q Initial data and updated result.
 @param[in,out] r Initial data and updated result.
 @param[in] s Input s.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 reig_hqr_scale(p, q, r, s);
 @endcode
 @see rdiv_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief p、q、r を非零の s で除算。
 @param[in,out] p 初期値と更新後の値。
 @param[in,out] q 初期値と更新後の値。
 @param[in,out] r 初期値と更新後の値。
 @param[in] s 入力 s。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 reig_hqr_scale(p, q, r, s);
 @endcode
 @see rdiv_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void reig_hqr_scale(rmulti *p, rmulti *q, rmulti *r, rmulti *s)
{
  rdiv_rr(p,p,s); // p/=s
  rdiv_rr(q,q,s); // q/=s
  rdiv_rr(r,r,s); // r/=s
}

/** @} */

//EOF
