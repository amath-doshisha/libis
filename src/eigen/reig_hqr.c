/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<isys.h>

/**
 @file reig_hqr.c
 @if en
 @brief Hessenberg reduction and QR iteration for multiple-precision real numbers.
 @see @ref rmulti.c, @ref rvec.c, @ref rmat.c, @ref reig.c
 @else
 @brief 多倍長精度の実数を用いたヘッセンベルグ化と QR 反復。
 @see @ref rmulti.c, @ref rvec.c, @ref rmat.c, @ref reig.c
 @endif
 */

#define RA(X,P) ((X)=libis_rallocate_prec(P));
#define RF(X) ((X)=libis_rmfree(X))
#define NAME_HQR "libis_reig_hqr"

/** @name 固有値計算に関する関数 */
/** @{ */

/**
 @if en
 @brief Compute eigenvalues by the Hessenberg QR routine.
 @param[in] n Dimension n.
 @param[out] lambda n complex eigenvalues in reverse order of libis_cvec_sort(). Failure to deflate within 100 QR steps triggers LIBIS_FAIL.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_reig_hqr(n, lambda, A, LDA, debug);
 @endcode
 @see libis_cvec_get_prec_max(), libis_rmat_allocate_prec(), libis_rmat_print(), libis_rhsnbrg_simtr(), libis_reig_hqr_main(), Golub and Van Loan, Matrix Computations.
 @else
 @brief ヘッセンベルグ形の QR 法で固有値を計算。
 @param[in] n 寸法 n。
 @param[out] lambda libis_cvec_sort() の逆順に並べた複素固有値 n 個。QR 反復 100 回で減次できない場合は LIBIS_FAIL を呼ぶ。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_reig_hqr(n, lambda, A, LDA, debug);
 @endcode
 @see libis_cvec_get_prec_max(), libis_rmat_allocate_prec(), libis_rmat_print(), libis_rhsnbrg_simtr(), libis_reig_hqr_main(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_reig_hqr(int n, cmulti **lambda, rmulti **A, int LDA, int debug)
{
  int prec;
  rmulti **B=NULL;
  // allocate
  prec=libis_cvec_get_prec_max(n,lambda);
  B=libis_rmat_allocate_prec(n,n,prec);
  if(debug>=3){ printf("[%s] input matrix:\n",NAME_HQR); libis_rmat_print(n,n,A,LDA,"A=",'f',2); }
  // convert to Hessenberg-type matrix
  if(debug>=1){ printf("[%s] converting to Hessenberg-type:\n",NAME_HQR); }
  libis_rhsnbrg_simtr(n,B,n,A,LDA);
  if(debug>=3){ libis_rmat_print(n,n,B,n,"B=",'f',2); }
  // compute eigenvalues
  if(debug>=1){ printf("[%s] computing eigenvalues:\n",NAME_HQR); }
  libis_reig_hqr_main(n,lambda,B,n,debug);
  // sort
  libis_cvec_sort(n,lambda,NULL);
  libis_cvec_reverse(n,lambda);
  // done
  if(debug>=3){ printf("[%s] done:\n",NAME_HQR); libis_rmat_print(n,n,B,n,"B=",'f',2); }
  B=libis_rmat_free(n,n,B);
}

/** @} */

/** @name 固有値計算に関する関数 */
/** @{ */

/**
 @if en
 @brief Compute QR eigenvalues and write the transformed matrix to B. Supply a square matrix with m=n. The reduction and QR iteration use n.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Final QR workspace. If m differs from n, B is untouched and lambda is set to NaN for positive n.
 @param[in] LDB Leading dimension in elements.
 @param[out] lambda n complex eigenvalues in reverse order of libis_cvec_sort(). Failure to deflate within 100 QR steps triggers LIBIS_FAIL.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_reig_hqr_mt(m, n, B, LDB, lambda, A, LDA, debug);
 @endcode
 @see libis_rmat_print(), libis_rhsnbrg_simtr(), libis_reig_hqr_main(), libis_cvec_sort(), libis_cvec_reverse(), Golub and Van Loan, Matrix Computations.
 @else
 @brief QR 法で固有値を計算して変換行列を B に格納。 正方行列 m=n を渡す。変換と QR 反復には n を使用する。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B QR 反復後の作業行列。m と n が異なる場合は B を変更せず、n が正なら lambda に NaN を格納する。
 @param[in] LDB 格納寸法（要素単位）。
 @param[out] lambda libis_cvec_sort() の逆順に並べた複素固有値 n 個。QR 反復 100 回で減次できない場合は LIBIS_FAIL を呼ぶ。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_reig_hqr_mt(m, n, B, LDB, lambda, A, LDA, debug);
 @endcode
 @see libis_rmat_print(), libis_rhsnbrg_simtr(), libis_reig_hqr_main(), libis_cvec_sort(), libis_cvec_reverse(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_reig_hqr_mt(int m, int n, rmulti **B, int LDB, cmulti **lambda, rmulti **A, int LDA, int debug)
{
  if(m!=n){ if(n>0) libis_cvec_set_nan(n,lambda); return; }
  if(debug>=3){ printf("[%s] input matrix:\n",NAME_HQR); libis_rmat_print(m,n,A,LDA,"A=",'f',2); }
  // convert to Hessenberg-type matrix
  if(debug>=1){ printf("[%s] converting to Hessenberg-type:\n",NAME_HQR); }
  libis_rhsnbrg_simtr(n,B,LDB,A,LDA);
  if(debug>=3){ libis_rmat_print(m,n,B,LDB,"B=",'f',2); }
  // compute eigenvalues
  if(debug>=1){ printf("[%s] computing eigenvalues:\n",NAME_HQR); }
  libis_reig_hqr_main(n,lambda,B,LDB,debug);
  // sort
  libis_cvec_sort(n,lambda,NULL);
  libis_cvec_reverse(n,lambda);
  // done
  if(debug>=3){ printf("[%s] done:\n",NAME_HQR); libis_rmat_print(m,n,B,LDB,"B=",'f',2); }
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
 libis_reig_hqr_main(n, lambda, A, LDA, debug);
 @endcode
 @see libis_cvec_get_prec_max(), libis_rallocate_prec(), libis_reig_hqr_calculate_norm(), libis_rset_zero(), libis_radd_abs_abs_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief ヘッセンベルグ形の格納領域で QR 反復。
 @param[in] n 寸法 n。
 @param[out] lambda 結果 lambda の格納先。
 @param[in,out] A 初期値と更新後の値。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_reig_hqr_main(n, lambda, A, LDA, debug);
 @endcode
 @see libis_cvec_get_prec_max(), libis_rallocate_prec(), libis_reig_hqr_calculate_norm(), libis_rset_zero(), libis_radd_abs_abs_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_reig_hqr_main(int n, cmulti **lambda, rmulti **A, int LDA, int debug)
{
  int nn; // 残りの大きさ
  int prec,i,j,k,l,m,its,mmin;
  rmulti *anorm=NULL,*p=NULL,*q=NULL,*r=NULL,*s=NULL,*t=NULL,*u=NULL,*v=NULL,*w=NULL,*x=NULL,*y=NULL,*z=NULL;  
  //allocate
  prec=libis_cvec_get_prec_max(n,lambda);
  anorm=libis_rallocate_prec(prec);
  RA(p,prec); RA(q,prec); RA(r,prec); RA(s,prec); RA(t,prec);
  RA(u,prec); RA(v,prec); RA(w,prec); RA(x,prec); RA(y,prec); RA(z,prec);
  // anorm=......
  libis_reig_hqr_calculate_norm(anorm,n,A,LDA);
  // t=0
  libis_rset_zero(t);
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
	libis_radd_abs_abs_rr(s,MAT(A,l-2,l-2,LDA),MAT(A,l-1,l-1,LDA));
	// s=anorm if s==0
	if(libis_ris_zero(s)){ libis_rset_r(s,anorm); }
	// break if s+abs(A(l-1,l-2))==s
	if(libis_reig_hqr_test_ude(s,MAT(A,l-1,l-2,LDA))){ break; }
      }
      // x=A(n-1,n-1)
      libis_rset_r(x,MAT(A,nn-1,nn-1,LDA));
      // ブロック1
      if(l==nn){
	// 実固有値に収束している場合
	// lambda(n-1)=x+t
	libis_radd_rr(C_R(lambda[nn-1]),x,t); libis_rset_zero(C_I(lambda[nn-1]));
	if(debug>=1){ mpfr_printf("[%s] lambda[%04d]=%+.15Re %+.15Re\n",NAME_HQR,nn-1,C_R(lambda[nn-1]),C_I(lambda[nn-1])); }
	// サイズを1だけ減次
	nn=nn-1;
      }else{
	// ブロック2以上
	// y=A(n-2,n-2)
	libis_rset_r(y,MAT(A,nn-2,nn-2,LDA));
	// w=A(n-1,n-2)*A(n-2,n-1)
	libis_rmul_rr(w,MAT(A,nn-1,nn-2,LDA),MAT(A,nn-2,nn-1,LDA));
	//
	if(l==(nn-1)){
	  // p=(y-x)/2
	  libis_rsub_rr(p,y,x); libis_rmul_rd(p,p,0.5);
	  // q=(y-x)^2/4+w
	  libis_rmul_rr(q,p,p); libis_radd_rr(q,q,w);
	  // z=sqrt(abs((y-x)^2/4+w))
	  libis_rabs_r(z,q); libis_rsqrt_r(z,z);
	  // x=x+t
	  libis_radd_rr(x,x,t);
	  // if q>=0 then
	  if(libis_ris_positive(q) || libis_ris_zero(q)){
	    // 2つの実固有値に収束している場合
	    // z=abs(z)*sgn(p)
	    libis_rabs_r(z,z); libis_rmul_rd(z,z,libis_rget_sgn_not0(p));
	    // z+=p
	    libis_radd_rr(z,z,p);
	    // if z==0, then
	    if(libis_ris_zero(z)){
	      // lambda(n-1)=x+z
	      libis_radd_rr(C_R(lambda[nn-1]),x,z); libis_rset_zero(C_I(lambda[nn-1]));
	    }else{
	      // lambda(n-1)=x-w/z
	      libis_rdiv_rr(C_R(lambda[nn-1]),w,z); libis_rsub_rr(C_R(lambda[nn-1]),x,C_R(lambda[nn-1])); libis_rset_zero(C_I(lambda[nn-1]));
	    }
	    // lambda(n-2)=x+z
	    libis_radd_rr(C_R(lambda[nn-2]),x,z); libis_rset_zero(C_I(lambda[nn-2]));
	  }else{
	    // 複素固有値に収束している場合
	    // lambda(n-1)=(x+p)+I*z
	    libis_radd_rr(C_R(lambda[nn-1]),x,p); libis_rset_r(C_I(lambda[nn-1]),z);
	    // lambda(n-2)=(x+p)-I*z
	    libis_radd_rr(C_R(lambda[nn-2]),x,p); libis_rneg_r(C_I(lambda[nn-2]),z);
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
	    libis_radd_rr(t,t,x);
	    // 原点シフト
	    for(i=0; i<nn; i++){ libis_rsub_rr(MAT(A,i,i,LDA),MAT(A,i,i,LDA),x); }
	    // s=abs(A(n-1,n-2))+abs(A(n-2,n-3))
	    libis_radd_abs_abs_rr(s,MAT(A,nn-1,nn-2,LDA),MAT(A,nn-2,nn-3,LDA));
	    // y=s*0.75
	    libis_rmul_rd(y,s,0.750);
	    // x=s*0.75
	    libis_rmul_rd(x,s,0.750);
	    // w=s^2
	    libis_rmul_rr(w,s,s);
	    // w=w*(-0.4375)
	    libis_rmul_rd(w,w,-0.4375);
	  }
	  // 反復回数を増やす
	  ++its;
	  for(m=(nn-2); m>=l; m--){
	    libis_rset_r(z,MAT(A,m-1,m-1,LDA));
	    libis_rsub_rr(r,x,z);
	    libis_rsub_rr(s,y,z);
	    libis_reig_hqr_calculate_formula_11_6_23_p(p,r,s,w,MAT(A,m,m-1,LDA),MAT(A,m-1,m,LDA));
	    libis_reig_hqr_calculate_formula_11_6_23_q(q,MAT(A,m,m,LDA),r,s,z);
	    libis_rset_r(r,MAT(A,m+1,m,LDA));
	    libis_radd_abs_abs_abs_rrr(s,p,q,r);
	    libis_reig_hqr_scale(p,q,r,s);
	    if(m==l){ break; }
	    libis_reig_hqr_calculate_formula_11_6_26_u(u,MAT(A,m-1,m-2,LDA),q,r);
	    libis_reig_hqr_calculate_formula_11_6_26_v(v,MAT(A,m-2,m-2,LDA),MAT(A,m,m,LDA),p,z);
	    if(libis_reig_hqr_test_formula_11_6_26(u,v)){ break; }
	  }
	  for(i=m+2; i<=nn; i++){
	    libis_rset_d(MAT(A,i-1,i-3,LDA),0.0);
	    if(i!=(m+2)){ libis_rset_d(MAT(A,i-1,i-4,LDA),0.0); }
	  }
	  for(k=m; k<=nn-1; k++){
	    if(k!=m){
	      libis_rset_r(p,MAT(A,k-1,k-2,LDA));
	      libis_rset_r(q,MAT(A,k,k-2,LDA));
	      libis_rset_zero(r);
	      if(k!=(nn-1)){ libis_rset_r(r,MAT(A,k+1,k-2,LDA)); }
	      libis_radd_abs_abs_abs_rrr(x,p,q,r);
	      if(libis_ris_zero(x)!=1){ libis_reig_hqr_scale(p,q,r,x); }
	    }
	    libis_reig_hqr_calculate_formula_11_6_25(s,p,q,r);
	    if(libis_ris_zero(s)!=1){
	      if(k==m){
		if(l!=m) { libis_rneg_r(MAT(A,k-1,k-2,LDA),MAT(A,k-1,k-2,LDA)); }
	      }else{ 
		libis_rmul_rr(MAT(A,k-1,k-2,LDA),s,x);
		libis_rneg_r(MAT(A,k-1,k-2,LDA),MAT(A,k-1,k-2,LDA));
	      }
	      libis_radd_rr(p,p,s);
	      libis_rdiv_rr(x,p,s);
	      libis_rdiv_rr(y,q,s);
	      libis_rdiv_rr(z,r,s);
	      libis_rdiv_rr(q,q,p);
	      libis_rdiv_rr(r,r,p);
	      for(j=k;j<=nn;j++){
		libis_rmul_rr(p,q,MAT(A,k,j-1,LDA));
		libis_radd_rr(p,p,MAT(A,k-1,j-1,LDA));
		if(k!=(nn-1)){
		  libis_radd_mul_rr(p,r,MAT(A,k+1,j-1,LDA));
		  libis_rsub_mul_rr(MAT(A,k+1,j-1,LDA),p,z);
		}
		libis_rsub_mul_rr(MAT(A,k,j-1,LDA),p,y);
		libis_rsub_mul_rr(MAT(A,k-1,j-1,LDA),p,x);
	      }
	      if(nn<(k+3)) { mmin=nn;  }
	      else         { mmin=k+3; }
	      for(i=l;i<=mmin;i++){
		libis_rmul_rr(p,x,MAT(A,i-1,k-1,LDA));
		libis_radd_mul_rr(p,y,MAT(A,i-1,k,LDA));
		if(k!=(nn-1)){
		  libis_radd_mul_rr(p,z,MAT(A,i-1,k+1,LDA));
		  libis_rsub_mul_rr(MAT(A,i-1,k+1,LDA),p,r);
		}
		libis_rsub_mul_rr(MAT(A,i-1,k,LDA),p,q);
		libis_rsub_rr(MAT(A,i-1,k-1,LDA),MAT(A,i-1,k-1,LDA),p);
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
 @brief Sum absolute values on and above the first subdiagonal, including all of row zero.
 @param[out] anorm Result storage for anorm.
 @param[in] n Dimension n.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_reig_hqr_calculate_norm(anorm, n, A, LDA);
 @endcode
 @see libis_rabs_r(), libis_radd_abs_r(), Golub and Van Loan, Matrix Computations.
 @else
 @brief 第 1 副対角線とその上の要素の絶対値を合計する。先頭行は全列を含む。
 @param[out] anorm 結果 anorm の格納先。
 @param[in] n 寸法 n。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_reig_hqr_calculate_norm(anorm, n, A, LDA);
 @endcode
 @see libis_rabs_r(), libis_radd_abs_r(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_reig_hqr_calculate_norm(rmulti *anorm, int n, rmulti **A, int LDA)
{
  libis_rset_zero(anorm);
  for(int i=0;i<n;i++){
    for(int j=i ? i-1 : 0;j<n;j++){
      libis_radd_abs_r(anorm,MAT(A,i,j,LDA));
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
 @param[in] a1 Nonzero divisor.
 @param[in] a2 Input a2.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_reig_hqr_calculate_formula_11_6_23_p(p, r, s, w, a1, a2);
 @endcode
 @see libis_rmul_rr(), libis_rsub_rr(), libis_rdiv_rr(), libis_radd_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief p = (r s − w)/a1 + a2 を計算。
 @param[out] p 結果 p の格納先。
 @param[in] r 入力 r。
 @param[in] s 入力 s。
 @param[in] w 入力 w。
 @param[in] a1 非零の除数。
 @param[in] a2 入力 a2。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_reig_hqr_calculate_formula_11_6_23_p(p, r, s, w, a1, a2);
 @endcode
 @see libis_rmul_rr(), libis_rsub_rr(), libis_rdiv_rr(), libis_radd_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_reig_hqr_calculate_formula_11_6_23_p(rmulti *p, rmulti *r, rmulti *s, rmulti *w, rmulti *a1, rmulti *a2)
{
  libis_rmul_rr(p,r,s);  // p=r*s
  libis_rsub_rr(p,p,w);  // p=r*s-w
  libis_rdiv_rr(p,p,a1); // p=(r*s-w)/a1
  libis_radd_rr(p,p,a2); // p=(r*s-w)/a1+a2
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
 libis_reig_hqr_calculate_formula_11_6_23_q(q, a, r, s, z);
 @endcode
 @see libis_rsub_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief q = a − z − r − s を計算。
 @param[out] q 結果 q の格納先。
 @param[in] a 入力 a。
 @param[in] r 入力 r。
 @param[in] s 入力 s。
 @param[in] z 入力 z。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_reig_hqr_calculate_formula_11_6_23_q(q, a, r, s, z);
 @endcode
 @see libis_rsub_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_reig_hqr_calculate_formula_11_6_23_q(rmulti *q, rmulti *a, rmulti *r, rmulti *s, rmulti *z)
{
  libis_rsub_rr(q,a,z); // q=a-z
  libis_rsub_rr(q,q,r); // q=a-(z+r)
  libis_rsub_rr(q,q,s); // q=a-(z+r+s)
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
 libis_reig_hqr_calculate_formula_11_6_25(s, p, q, r);
 @endcode
 @see libis_rget_prec(), libis_rmul_rr(), libis_radd_rr(), libis_rsqrt_r(), libis_rmul_rd(), Golub and Van Loan, Matrix Computations.
 @else
 @brief s = sign(p) sqrt(p² + q² + r²) を計算。ゼロは正として扱う。
 @param[out] s 結果 s の格納先。
 @param[in] p 入力 p。
 @param[in] q 入力 q。
 @param[in] r 入力 r。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_reig_hqr_calculate_formula_11_6_25(s, p, q, r);
 @endcode
 @see libis_rget_prec(), libis_rmul_rr(), libis_radd_rr(), libis_rsqrt_r(), libis_rmul_rd(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_reig_hqr_calculate_formula_11_6_25(rmulti *s, rmulti *p, rmulti *q, rmulti *r)
{
  int prec;
  rmulti *X=NULL,*Y=NULL;
  // init
  prec=libis_rget_prec(s);
  RA(X,prec); RA(Y,prec);
  // compute
  libis_rmul_rr(s,p,p); // s=p^2
  libis_rmul_rr(X,q,q); // X=q^2
  libis_rmul_rr(Y,r,r); // Y=r^2
  libis_radd_rr(s,s,X); // s=p^2+q^2
  libis_radd_rr(s,s,Y); // s=p^2+q^2+r^2
  libis_rsqrt_r(s,s);  // s=sqrt(p^2+q^2+r^2)
  libis_rmul_rd(s,s,libis_rget_sgn_not0(p)); // s=sqrt(p^2+q^2+r^2)*sgn(p)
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
 libis_reig_hqr_calculate_formula_11_6_26_u(u, a, q, r);
 @endcode
 @see libis_rget_prec(), libis_radd_abs_abs_rr(), libis_rabs_r(), libis_rmul_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief u = abs(a) (abs(q) + abs(r)) を計算。
 @param[out] u 結果 u の格納先。
 @param[in] a 入力 a。
 @param[in] q 入力 q。
 @param[in] r 入力 r。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_reig_hqr_calculate_formula_11_6_26_u(u, a, q, r);
 @endcode
 @see libis_rget_prec(), libis_radd_abs_abs_rr(), libis_rabs_r(), libis_rmul_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_reig_hqr_calculate_formula_11_6_26_u(rmulti *u, rmulti *a, rmulti *q, rmulti *r)
{
  int prec;
  rmulti *X=NULL;  
  // init
  prec=libis_rget_prec(u);
  RA(X,prec);
  // compute
  libis_radd_abs_abs_rr(X,q,r); // X=abs(q)+abs(r)
  libis_rabs_r(u,a);          // u=abs(a)
  libis_rmul_rr(u,u,X);        // u=abs(a)*(abs(q)+abs(r))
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
 libis_reig_hqr_calculate_formula_11_6_26_v(v, a1, a2, p, z);
 @endcode
 @see libis_rget_prec(), libis_radd_abs_abs_abs_rrr(), libis_rabs_r(), libis_rmul_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief v = abs(p) (abs(a1) + abs(z) + abs(a2)) を計算。
 @param[out] v 結果 v の格納先。
 @param[in] a1 入力 a1。
 @param[in] a2 入力 a2。
 @param[in] p 入力 p。
 @param[in] z 入力 z。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_reig_hqr_calculate_formula_11_6_26_v(v, a1, a2, p, z);
 @endcode
 @see libis_rget_prec(), libis_radd_abs_abs_abs_rrr(), libis_rabs_r(), libis_rmul_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_reig_hqr_calculate_formula_11_6_26_v(rmulti *v, rmulti *a1, rmulti *a2, rmulti *p, rmulti *z)
{
  int prec;
  rmulti *X=NULL;
  // init
  prec=libis_rget_prec(v);
  RA(X,prec);
  // compute
  libis_radd_abs_abs_abs_rrr(X,a1,z,a2); // X=abs(a1)+abs(z)+abs(a2)
  libis_rabs_r(v,p);              // v=abs(p)
  libis_rmul_rr(v,v,X);            // v=abs(p)*(abs(a1)+abs(z)+abs(a2))
  // done
  RF(X);
}

/**
 @if en
 @brief Test the QR splitting criterion for u and v.
 @param[in] u Input u.
 @param[in] v Input v.
 @return Nonzero if u + v = v after rounding at the precision of v, otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_reig_hqr_test_formula_11_6_26(u, v);
 @endcode
 @see libis_rget_prec(), libis_radd_rr(), libis_eq_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief u と v による QR 分割条件の判定。
 @param[in] u 入力 u。
 @param[in] v 入力 v。
 @return v の精度で丸めて u + v = v なら非零、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_reig_hqr_test_formula_11_6_26(u, v);
 @endcode
 @see libis_rget_prec(), libis_radd_rr(), libis_eq_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int libis_reig_hqr_test_formula_11_6_26(rmulti *u, rmulti *v)
{
  int k,prec;
  rmulti *X=NULL;
  // init
  prec=libis_rget_prec(v);
  RA(X,prec);
  // compute
  libis_radd_rr(X,u,v);  // X=u+v
  k=libis_eq_rr(X,v);   // u+v==v
  // done
  RF(X);
  return k;
}

/**
 @if en
 @brief Test whether adding abs(a) leaves s unchanged at its precision.
 @param[in] s Input s.
 @param[in] a Input a.
 @return Nonzero if abs(a) + s = s after rounding at the precision of s, otherwise 0.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_reig_hqr_test_ude(s, a);
 @endcode
 @see libis_rget_prec(), libis_rabs_r(), libis_radd_rr(), libis_eq_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief s の精度で abs(a) を加えても値が変化しないかを判定。
 @param[in] s 入力 s。
 @param[in] a 入力 a。
 @return s の精度で丸めて abs(a) + s = s なら非零、それ以外は 0。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_reig_hqr_test_ude(s, a);
 @endcode
 @see libis_rget_prec(), libis_rabs_r(), libis_radd_rr(), libis_eq_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
int libis_reig_hqr_test_ude(rmulti *s, rmulti *a)
{
  int prec,k=0;
  rmulti *X=NULL;
  // init
  prec=libis_rget_prec(s);
  RA(X,prec);
  // compute
  libis_rabs_r(X,a);        // X=abs(a)
  libis_radd_rr(X,X,s);      // X=abs(a)+s
  k=libis_eq_rr(X,s);       // (abs(a)+s==s)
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
 libis_reig_hqr_scale(p, q, r, s);
 @endcode
 @see libis_rdiv_rr(), Golub and Van Loan, Matrix Computations.
 @else
 @brief p、q、r を非零の s で除算。
 @param[in,out] p 初期値と更新後の値。
 @param[in,out] q 初期値と更新後の値。
 @param[in,out] r 初期値と更新後の値。
 @param[in] s 入力 s。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_reig_hqr_scale(p, q, r, s);
 @endcode
 @see libis_rdiv_rr(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_reig_hqr_scale(rmulti *p, rmulti *q, rmulti *r, rmulti *s)
{
  libis_rdiv_rr(p,p,s); // p/=s
  libis_rdiv_rr(q,q,s); // q/=s
  libis_rdiv_rr(r,r,s); // r/=s
}

/** @} */

//EOF
