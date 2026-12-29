/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <limits.h>
#include"is_cmulti.h"
#include"is_cmat.h"
#include"is_cvec.h"
#include"is_irmulti.h"
#include"is_icmulti.h"
#include"is_icvec.h"
#include"is_icmat.h"
#include"is_iceig.h"
#include"is_csolve.h"
#include"is_ceig.h"
#include"is_print.h"

/**
 @file iceig.c
 @if en
 @brief Eigenpair calculations for multiple-precision complex intervals.
 @see @ref icmulti.c, @ref icvec.c, @ref icmat.c
 @else
 @brief 多倍長精度の複素区間を用いた固有対の計算。
 @see @ref icmulti.c, @ref icvec.c, @ref icmat.c
 @endif
 */


#define CMA(A,M,N,P)     { A=libis_cmat_allocate_prec(M,N,P); }
#define CMF(A,M,N)       { A=libis_cmat_free(M,N,A); }
#define CMR(M,N,A,LDA,B) { libis_cmat_round((M),(N),(A),(LDA),(B)); }
#define CVA(X,N,P)       { X=libis_cvec_allocate_prec(N,P); }
#define CVF(X,N)         { X=libis_cvec_free(N,X); }
#define CVR(N,X,B)       { cvec_round((N),(X),(B)); }


///////////////////////////////////////

/** @name 固有値問題 */
/** @{ */

/**
 @if en
 @brief Eigenpair residual F = A X − λ X.
 @param[in] n Order of A and length of X and F.
 @param[out] F0 Lower result bounds.
 @param[out] F1 Upper result bounds.
 @param[in] A0 Lower bounds.
 @param[in] LDA0 Leading dimension in elements.
 @param[in] A1 Upper bounds.
 @param[in] LDA1 Leading dimension in elements.
 @param[in] X0 Lower bounds.
 @param[in] X1 Upper bounds.
 @param[in] lambda0 Lower endpoint of the eigenvalue.
 @param[in] lambda1 Upper endpoint of the eigenvalue.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_iceig_residual(n, F0, F1, A0, LDA0, A1, LDA1, X0, X1, lambda0, lambda1);
 @endcode
 @see libis_icvec_mul_icvec_icscalar(), libis_icvec_neg_icvec(), libis_icvec_add_mul_icmat_icvec()
 @else
 @brief 固有対の残差 F = A X − λ X。
 @param[in] n A の次数および X と F の長さ。
 @param[out] F0 結果の下端。
 @param[out] F1 結果の上端。
 @param[in] A0 下端。
 @param[in] LDA0 格納寸法（要素単位）。
 @param[in] A1 上端。
 @param[in] LDA1 格納寸法（要素単位）。
 @param[in] X0 下端。
 @param[in] X1 上端。
 @param[in] lambda0 固有値の下端。
 @param[in] lambda1 固有値の上端。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_iceig_residual(n, F0, F1, A0, LDA0, A1, LDA1, X0, X1, lambda0, lambda1);
 @endcode
 @see libis_icvec_mul_icvec_icscalar(), libis_icvec_neg_icvec(), libis_icvec_add_mul_icmat_icvec()
 @endif
 */
void libis_iceig_residual(int n, cmulti **F0, cmulti **F1, cmulti **A0, int LDA0, cmulti **A1, int LDA1, cmulti **X0, cmulti **X1, cmulti *lambda0, cmulti *lambda1)
{
  libis_icvec_mul_icvec_icscalar(n,F0,F1,X0,X1,lambda0,lambda1); // F=lambda*X
  libis_icvec_neg_icvec(n,F0,F1,F0,F1);                         // F=-lambda*X
  libis_icvec_add_mul_icmat_icvec(n,n,F0,F1,A0,LDA0,A1,LDA1,X0,X1); // F=A*X-lambda*X
}

/** @} */

///////////////////////////////////////

/** @name クラフチック法 */
/** @{ */

#define NAME_KRAWCZYK "libis_iceig_krawczyk"

/**
 @if en
 @brief Test k eigenpairs and round error bounds upward.
 @param[in] n Dimension n.
 @param[in] k Number of candidate pairs. Zero succeeds without accessing the arrays.
 @param[out] E_vec n by k array of componentwise eigenvector error bounds.
 @param[in] LDE Leading dimension in elements.
 @param[out] E_val k eigenvalue error bounds.
 @param[in] A Square matrix of order n.
 @param[in] LDA Leading dimension in elements.
 @param[in] X k candidate eigenvectors of length n, stored as columns.
 @param[in] LDX Leading dimension in elements.
 @param[in] lambda k candidate eigenvalues.
 @param[in] debug Diagnostic verbosity.
 @return 0 if all pairs pass. Otherwise 1. Discard the bounds on failure.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_iceig_krawczyk(n, k, E_vec, LDE, E_val, A, LDA, X, LDX, lambda, debug);
 @endcode
 @see libis_cmat_get_prec_max(), libis_cvec_get_prec_max(), libis_cvec_allocate_prec(), libis_iceig_1pair_krawczyk()
 @else
 @brief 候補 k 組の固有対を包含検査し、誤差上限を上向きに丸める。
 @param[in] n 寸法 n。
 @param[in] k 固有対候補数。0 の場合は配列を参照せず成功する。
 @param[out] E_vec 固有ベクトルの成分別誤差上限（n 行 k 列）。
 @param[in] LDE 格納寸法（要素単位）。
 @param[out] E_val 固有値の誤差上限 k 個。
 @param[in] A n 次正方行列。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] X 長さ n の固有ベクトル候補 k 本を列に並べた行列。
 @param[in] LDX 格納寸法（要素単位）。
 @param[in] lambda 固有値候補 k 個。
 @param[in] debug 診断出力の詳細度。
 @return 全組の包含検査が成功すれば 0、それ以外は 1。失敗時は上限を使用しない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_iceig_krawczyk(n, k, E_vec, LDE, E_val, A, LDA, X, LDX, lambda, debug);
 @endcode
 @see libis_cmat_get_prec_max(), libis_cvec_get_prec_max(), libis_cvec_allocate_prec(), libis_iceig_1pair_krawczyk()
 @endif
 */
int libis_iceig_krawczyk(int n, int k, cmulti **E_vec, int LDE, cmulti **E_val, cmulti **A, int LDA, cmulti **X, int LDX, cmulti **lambda, int debug)
{
  int p0,p1,prec,i,ret=0,r;
  cmulti **E=NULL;
  if(k==0) return 0;
  if(n<=0 || n==INT_MAX || k<0) return 1;
  p0=libis_cmat_get_prec_max(n,k,E_vec,LDE);
  p1=libis_cvec_get_prec_max(k,E_val);
  prec=MAX2(p0,p1);
  E=libis_cvec_allocate_prec(n+1,prec);
  for(i=0; i<k; i++){
    if(debug>=1){  }
    r=libis_iceig_1pair_krawczyk(n,E,A,LDA,&COL(X,i,LDX),lambda[i],debug>0 ? debug-1 : 0);
    for(int j=0;j<=n;j++){
      cmulti *out=j<n ? MAT(E_vec,j,i,LDE) : E_val[i];
      mpfr_set(C_R(out),C_R(E[j]),MPFR_RNDU);
      mpfr_set(C_I(out),C_I(E[j]),MPFR_RNDU);
    }
    if(r){ ret=1; }
    if(debug>=1){
      if(r){ libis_print_red();   printf("[%s] %d/%d failed ",NAME_KRAWCZYK,i+1,k);  libis_print_reset(); printf("\n"); }
      else { libis_print_green(); printf("[%s] %d/%d success",NAME_KRAWCZYK,i+1,k); libis_print_reset(); printf("\n"); }
    }
  }
  if(debug>=1){ printf("[%s] result=%s\n",NAME_KRAWCZYK,(ret?"failed":"success"));  }
  E=libis_cvec_free(n+1,E);
  return ret;
}


/* A component of the point correction can vanish through cancellation.
   Enlarge only deficient radii and repeat the full inclusion test. */
static void expand_radius(rmulti *radius, rmulti *lo, rmulti *hi)
{
  if(!mpfr_number_p(radius) || !mpfr_number_p(lo) || !mpfr_number_p(hi)) return;
  rmulti *bound=mpfr_cmpabs(lo,hi)>0?lo:hi;
  if(mpfr_cmpabs(radius,bound)<0){
    mpfr_abs(radius,bound,MPFR_RNDU);
    mpfr_mul_2ui(radius,radius,1,MPFR_RNDU);
  }
}

/**
 @if en
 @brief Test one eigenpair with the Krawczyk operator. The final residual is Σ|xᵢ|²−1 without the real variant’s factor 1/2. The leading block of J is A−λI. Its last row is [xᴴ,0].
 @param[in] n Dimension n.
 @param[out] e On success, n componentwise eigenvector error bounds followed by the eigenvalue error bound.
 @param[in] A Square matrix of order n.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Candidate eigenvector of length n.
 @param[in] lambda Input lambda.
 @param[in] debug Diagnostic verbosity.
 @return 0 if the inclusion test succeeds. A nonzero result does not disprove existence.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_iceig_1pair_krawczyk(n, e, A, LDA, x, lambda, debug);
 @endcode
 @see libis_cvec_get_prec_max(), libis_cmat_set_zeros(), libis_cmat_copy_cmat(), libis_cvec_neg_cvec(), libis_cmat_ctranspose_cmat()
 @else
 @brief 一つの固有対をクラフチック作用素で検査。 残差末尾は Σ|xᵢ|²−1。実数版の 1/2 は掛けない。J の左上は A−λI、最終行は x の共役転置と 0。
 @param[in] n 寸法 n。
 @param[out] e 成功時に固有ベクトルの成分別誤差上限 n 個と、その直後に固有値の誤差上限を格納する。
 @param[in] A n 次正方行列。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ n の固有ベクトル候補。
 @param[in] lambda 入力 lambda。
 @param[in] debug 診断出力の詳細度。
 @return 包含検査成功時 0。非ゼロの場合も解の不存在は結論できない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_iceig_1pair_krawczyk(n, e, A, LDA, x, lambda, debug);
 @endcode
 @see libis_cvec_get_prec_max(), libis_cmat_set_zeros(), libis_cmat_copy_cmat(), libis_cvec_neg_cvec(), libis_cmat_ctranspose_cmat()
 @endif
 */
int libis_iceig_1pair_krawczyk(int n, cmulti **e, cmulti **A, int LDA, cmulti **x, cmulti *lambda, int debug)
{
  int prec,info,ret=1,m;
  double alpha=2; // e=alpha*|R*F|
  cmulti **J=NULL,**J0=NULL,**J1=NULL;
  cmulti **R=NULL;
  cmulti **F=NULL,**F0=NULL,**F1=NULL;
  cmulti **X0=NULL,**X1=NULL;
  cmulti **M0=NULL,**M1=NULL,**H0=NULL,**H1=NULL;
  // begin
  if(n<=0 || n==INT_MAX) return 1;
  m=n+1;
  prec=libis_cvec_get_prec_max(m,e);
  if(debug>0){
    printf("prec=%d\n",prec);
  }
  CMA(J,m,m,prec); CMA(J0,m,m,prec); CMA(J1,m,m,prec); CMA(R,m,m,prec); CMA(M0,m,m,prec); CMA(M1,m,m,prec);
  CVA(F,m,prec); CVA(F0,m,prec); CVA(F1,m,prec); CVA(X0,m,prec); CVA(X1,m,prec); CVA(H0,m,prec); CVA(H1,m,prec);
  debug=0;
  // compute
  // J=[A-lambda*I -x; x' 0]
  libis_cmat_set_zeros(m,m,J,m);              // J=zeros(m,m)
  libis_cmat_copy_cmat(n,n,J,m,A,LDA);             // J(1:n,1:n)=A
  libis_cvec_neg_cvec(n,&COL(J,n,m),x);            // J(:,m)=-x
  libis_cmat_ctranspose_cmat(n,1,&MAT(J,n,0,m),m,x,n); // J(n,:)=x^H
  for(int i=0;i<n;i++){
    size_t d=i+(size_t)m*i;
    libis_csub_cc(J[d],J[d],lambda);
  }
  // R=inv(J)
  libis_cmat_set_eye(m,m,R,m); libis_csolve(m,m,R,m,J,m,&info);
  if(info){ libis_cvec_set_nan(m,e); goto cleanup; }
  // F=[A*x-lambda*x; (x^H*x-1)]
  libis_ceig_residual(n,F,A,LDA,x,lambda); // F(1:n)=A*x-lambda*x
  libis_rsum_pow2_abs_cvec(C_R(F[n]),n,x);      // fixed normalization x^H y = 1 at y=x
  libis_rset_d(C_I(F[n]),0);
  libis_csub_cd(F[n],F[n],1);
  // [F0,F1]=[A*x-lambda*x; sum(abs(x).^2)-1]
  libis_iceig_residual(n,F0,F1,A,LDA,A,LDA,x,x,lambda,lambda); // F(1:n)=A*x-lambda*x
  libis_icset_d(F0[n],F1[n],0,0);                              // F(m)=0
  libis_irsum_pow2_abs_icvec(C_R(F0[n]),C_R(F1[n]),n,x,x);           // F(m).r=sum(abs(x).^2)
  libis_icsub_cd(F0[n],F1[n],F0[n],F1[n],1,1);                  // F(m)=sum(abs(x).^2)-1
  // e=abs(R*F)
  libis_cvec_mul_cmat_cvec(m,m,e,R,m,F);
  libis_cvec_absc_cvec(m,e,e);
  libis_cvec_mul_cvec_dscalar(m,e,e,alpha);
  for(int attempt=0;attempt<3;attempt++){
    // [J0,J1]=[A-lambda*I -x; x' 0]
    libis_icmat_set_zeros(m,m,J0,m,J1,m);                              // J=zeros(m,m)
    libis_icmat_copy_icmat(n,n,J0,m,J1,m,A,LDA,A,LDA);                       // J(1:n,1:n)=A
    libis_icvec_neg_icvec(n,&COL(J0,n,m),&COL(J1,n,m),x,x);                  // J(:,m)=-x
    libis_icmat_ctranspose_icmat(n,1,&MAT(J0,n,0,m),m,&MAT(J1,n,0,m),m,x,n,x,n); // J(n,:)=x^H
    // [X0,X1]=[-e,e]
    libis_icvec_pm_cvec(m,X0,X1,e);
    /* Enclose derivatives over the entire correction box.
       The complex normalization uses the fixed row x^H. */
    for(int i=0;i<n;i++){
      size_t d=i+(size_t)m*i, col=i+(size_t)m*n;
      libis_icsub_cc(J0[d],J1[d],J0[d],J1[d],lambda,lambda);
      libis_icsub_cc(J0[d],J1[d],J0[d],J1[d],X0[n],X1[n]);
      libis_icsub_cc(J0[col],J1[col],J0[col],J1[col],X0[i],X1[i]);
    }
    // [M0,M1]=I-R*[J0,J1]
    libis_cmat_set_eye(m,m,M0,m); libis_cmat_set_eye(m,m,M1,m);
    libis_icmat_sub_mmul_icmat_icmat(m,m,m,M0,m,M1,m,R,m,R,m,J0,m,J1,m);
    // H=-R*[F0,F1]+[M0,M1]*X
    libis_cvec_set_zeros(m,H0); libis_cvec_set_zeros(m,H1);
    libis_icvec_sub_mul_icmat_icvec(m,m,H0,H1,R,m,R,m,F0,F1);
    libis_icvec_add_mul_icmat_icvec(m,m,H0,H1,M0,m,M1,m,X0,X1);
    // check X0<=H0 and H1<=X1
    if(libis_cvec_is_number(m,X0) && libis_cvec_is_number(m,X1) &&
       libis_cvec_is_number(m,H0) && libis_cvec_is_number(m,H1) &&
       libis_cvec_lec(m,X0,H0) && libis_cvec_lec(m,H1,X1)){ ret=0; break; }
    if(attempt==2) break;
    for(int i=0;i<m;i++){
      expand_radius(C_R(e[i]),C_R(H0[i]),C_R(H1[i]));
      expand_radius(C_I(e[i]),C_I(H0[i]),C_I(H1[i]));
    }
  }
cleanup:
  CMF(J,m,m); CMF(J0,m,m); CMF(J1,m,m); CMF(R,m,m); CMF(M0,m,m); CMF(M1,m,m);
  CVF(F,m); CVF(F0,m); CVF(F1,m); CVF(X0,m); CVF(X1,m);CVF(H0,m); CVF(H1,m);
  return ret;
}

/** @} */

//EOF
