/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <limits.h>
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
 @file ireig.c
 @if en
 @brief Eigenpair calculations for multiple-precision real intervals.
 @see @ref irmulti.c, @ref irvec.c, @ref irmat.c
 @else
 @brief 多倍長精度の実区間を用いた固有対の計算。
 @see @ref irmulti.c, @ref irvec.c, @ref irmat.c
 @endif
 */

#define RMA(A,M,N,P) { A=libis_rmat_allocate_prec(M,N,P); }
#define RMF(A,M,N)   { A=libis_rmat_free(M,N,A); }
#define RVA(X,N,P)   { X=libis_rvec_allocate_prec(N,P); }
#define RVF(X,N)     { X=libis_rvec_free(N,X); }
#define RA(X,P)      { X=libis_rallocate_prec(P); }
#define RF(X)        { X=libis_rmfree(X); }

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
 libis_ireig_residual(n, F0, F1, A0, LDA0, A1, LDA1, X0, X1, lambda0, lambda1);
 @endcode
 @see libis_irvec_mul_irvec_irscalar(), libis_irvec_neg_irvec(), libis_irvec_add_mul_irmat_irvec()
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
 libis_ireig_residual(n, F0, F1, A0, LDA0, A1, LDA1, X0, X1, lambda0, lambda1);
 @endcode
 @see libis_irvec_mul_irvec_irscalar(), libis_irvec_neg_irvec(), libis_irvec_add_mul_irmat_irvec()
 @endif
 */
void libis_ireig_residual(int n, rmulti **F0, rmulti **F1, rmulti **A0, int LDA0, rmulti **A1, int LDA1, rmulti **X0, rmulti **X1, rmulti *lambda0, rmulti *lambda1)
{
  libis_irvec_mul_irvec_irscalar(n,F0,F1,X0,X1,lambda0,lambda1); // F=x*lambda
  libis_irvec_neg_irvec(n,F0,F1,F0,F1);                         // F=-x*lambda
  libis_irvec_add_mul_irmat_irvec(n,n,F0,F1,A0,LDA0,A1,LDA1,X0,X1); // F=A*X-lambda*X
}

/** @} */

///////////////////////////////////////

/** @name クラフチック法 */
/** @{ */

#define NAME_KRAWCZYK "libis_ireig_krawczyk"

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
 int result = libis_ireig_krawczyk(n, k, E_vec, LDE, E_val, A, LDA, X, LDX, lambda, debug);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rvec_get_prec_max(), libis_rvec_allocate_prec(), libis_ireig_1pair_krawczyk()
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
 int result = libis_ireig_krawczyk(n, k, E_vec, LDE, E_val, A, LDA, X, LDX, lambda, debug);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rvec_get_prec_max(), libis_rvec_allocate_prec(), libis_ireig_1pair_krawczyk()
 @endif
 */
int libis_ireig_krawczyk(int n, int k, rmulti **E_vec, int LDE, rmulti **E_val, rmulti **A, int LDA, rmulti **X, int LDX, rmulti **lambda, int debug)
{
  int p0,p1,prec,i,ret=0,r;
  rmulti **E=NULL;
  if(k==0) return 0;
  if(n<=0 || n==INT_MAX || k<0) return 1;
  p0=libis_rmat_get_prec_max(n,k,E_vec,LDE);
  p1=libis_rvec_get_prec_max(k,E_val);
  prec=MAX2(p0,p1);
  E=libis_rvec_allocate_prec(n+1,prec);
  for(i=0; i<k; i++){
    r=libis_ireig_1pair_krawczyk(n,E,A,LDA,&COL(X,i,LDX),lambda[i],debug>0 ? debug-1 : 0);
    for(int j=0;j<=n;j++){
      rmulti *out=j<n ? MAT(E_vec,j,i,LDE) : E_val[i];
      mpfr_set((out),(E[j]),MPFR_RNDU);
    }
    if(r){ ret=1; }
    if(debug>=1){
      if(r){ libis_print_red();   printf("[%s] %d/%d failed",NAME_KRAWCZYK,i+1,k);  libis_print_reset(); printf("\n"); }
      else { libis_print_green(); printf("[%s] %d/%d success",NAME_KRAWCZYK,i+1,k); libis_print_reset(); printf("\n"); }
    }
  }
  if(debug>=1){ printf("[%s] result=%s\n",NAME_KRAWCZYK,(ret?"failed":"success"));  }
  E=libis_rvec_free(n+1,E);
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
 @brief Test one eigenpair with the Krawczyk operator. The leading block of J is A−λI. Row n+1 is [xᵀ,0]. The final residual is (Σxᵢ²−1)/2.
 @param[in] n Dimension n.
 @param[out] e On success, n componentwise eigenvector error bounds followed by the eigenvalue error bound.
 @param[in] A Square matrix of order n.
 @param[in] LDA Leading dimension in elements.
 @param[in] x Candidate eigenvector of length n.
 @param[in] lambda Input lambda.
 @param[in] debug Unused.
 @return 0 if the inclusion test succeeds. A nonzero result does not disprove existence.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision.
 @code{.c}
 int result = libis_ireig_1pair_krawczyk(n, e, A, LDA, x, lambda, debug);
 @endcode
 @see libis_rvec_get_prec_max(), libis_rmat_set_zeros(), libis_rmat_copy_rmat(), libis_rvec_neg_rvec(), libis_rmat_transpose_rmat()
 @else
 @brief 一つの固有対をクラフチック作用素で検査。 J の左上は A−λI。第 n+1 行は [xᵀ,0]。残差末尾は (Σxᵢ²−1)/2。
 @param[in] n 寸法 n。
 @param[out] e 成功時に固有ベクトルの成分別誤差上限 n 個と、その直後に固有値の誤差上限を格納する。
 @param[in] A n 次正方行列。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] x 長さ n の固有ベクトル候補。
 @param[in] lambda 入力 lambda。
 @param[in] debug 未使用。
 @return 包含検査成功時 0。非ゼロの場合も解の不存在は結論できない。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。
 @code{.c}
 int result = libis_ireig_1pair_krawczyk(n, e, A, LDA, x, lambda, debug);
 @endcode
 @see libis_rvec_get_prec_max(), libis_rmat_set_zeros(), libis_rmat_copy_rmat(), libis_rvec_neg_rvec(), libis_rmat_transpose_rmat()
 @endif
 */
int libis_ireig_1pair_krawczyk(int n, rmulti **e, rmulti **A, int LDA, rmulti **x, rmulti *lambda, int debug)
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
  if(n<=0 || n==INT_MAX) return 1;
  m=n+1;
  prec=libis_rvec_get_prec_max(m,e);
  RMA(J,m,m,prec); RMA(J0,m,m,prec); RMA(J1,m,m,prec); RMA(R,m,m,prec); RMA(M0,m,m,prec); RMA(M1,m,m,prec);
  RVA(F,m,prec); RVA(F0,m,prec); RVA(F1,m,prec); RVA(X0,m,prec); RVA(X1,m,prec); RVA(H0,m,prec); RVA(H1,m,prec);
  // J=[A-lambda*I -x; x' 0]
  libis_rmat_set_zeros(m,m,J,m);              // J=zeros(m,m)
  libis_rmat_copy_rmat(n,n,J,m,A,LDA);             // J(1:n,1:n)=A
  libis_rvec_neg_rvec(n,&COL(J,n,m),x);            // J(:,m)=-x
  libis_rmat_transpose_rmat(n,1,&MAT(J,n,0,m),m,x,n); // J(n,:)=x'
  for(int i=0;i<n;i++){
    size_t d=i+(size_t)m*i;
    libis_rsub_rr(J[d],J[d],lambda);
  }
  // R=inv(J)
  libis_rmat_set_eye(m,m,R,m);
  libis_rsolve(m,m,R,m,J,m,&info);
  if(info){ libis_rvec_set_nan(m,e); goto cleanup; }
  // F=[A*x-lambda*x; (sum(abs(x).^2)-1)/2]
  libis_reig_residual(n,F,A,LDA,x,lambda); // F(1:n)=A*x-lambda*x
  libis_rsum_pow2_abs_rvec(F[n],n,x);           // F(m)=(sum(abs(x).^2)-1)/2
  libis_rsub_rd(F[n],F[n],1);
  libis_rmul_rd(F[n],F[n],0.5);
  // [F0,F1]=[A*x-lambda*x; (sum(abs(x).^2)-1)/2]
  libis_ireig_residual(n,F0,F1,A,LDA,A,LDA,x,x,lambda,lambda); // F(1:n)=A*x-lambda*x
  libis_irsum_pow2_abs_irvec(F0[n],F1[n],n,x,x);                     // F(m)=(sum(abs(x).^2)-1)/2
  libis_irsub_rd(F0[n],F1[n],F0[n],F1[n],1,1);
  libis_irmul_rd(F0[n],F1[n],F0[n],F1[n],0.5,0.5);
  // e=abs(R*F)
  libis_rvec_mul_rmat_rvec(m,m,e,R,m,F);
  libis_rvec_abs_rvec(m,e,e);
  libis_rvec_mul_rvec_dscalar(m,e,e,alpha);
  for(int attempt=0;attempt<3;attempt++){
    // [J0,J1]=[A-lambda*I -x; x' 0]
    libis_irmat_set_zeros(m,m,J0,m,J1,m);                              // J=zeros(m,m)
    libis_irmat_copy_irmat(n,n,J0,m,J1,m,A,LDA,A,LDA);                       // J(1:n,1:n)=A
    libis_irvec_neg_irvec(n,&COL(J0,n,m),&COL(J1,n,m),x,x);                  // J(:,m)=-x
    libis_irmat_transpose_irmat(n,1,&MAT(J0,n,0,m),m,&MAT(J1,n,0,m),m,x,n,x,n); // J(n,:)=x'
    // [X0,X1]=[-e,e]
    libis_irvec_pm_rvec(m,X0,X1,e);
    /* Enclose derivatives over the entire correction box. */
    for(int i=0;i<n;i++){
      size_t d=i+(size_t)m*i, col=i+(size_t)m*n;
      libis_irsub_rr(J0[d],J1[d],J0[d],J1[d],lambda,lambda);
      libis_irsub_rr(J0[d],J1[d],J0[d],J1[d],X0[n],X1[n]);
      libis_irsub_rr(J0[col],J1[col],J0[col],J1[col],X0[i],X1[i]);
      libis_iradd_rr(J0[n+(size_t)m*i],J1[n+(size_t)m*i],J0[n+(size_t)m*i],J1[n+(size_t)m*i],X0[i],X1[i]);
    }
    // [M0,M1]=I-R*[J0,J1]
    libis_rmat_set_eye(m,m,M0,m); libis_rmat_set_eye(m,m,M1,m);
    libis_irmat_sub_mmul_irmat_irmat(m,m,m,M0,m,M1,m,R,m,R,m,J0,m,J1,m);
    // [H0,H1]=-R*[F0,F1]+[M0,M1]*[X0,X1]
    libis_rvec_set_zeros(m,H0); libis_rvec_set_zeros(m,H1);
    libis_irvec_sub_mul_irmat_irvec(m,m,H0,H1,R,m,R,m,F0,F1);
    libis_irvec_add_mul_irmat_irvec(m,m,H0,H1,M0,m,M1,m,X0,X1);
    // check X0<=H0 and H1<=X1
    if(libis_rvec_is_number(m,X0) && libis_rvec_is_number(m,X1) &&
       libis_rvec_is_number(m,H0) && libis_rvec_is_number(m,H1) &&
       libis_rvec_le(m,X0,H0) && libis_rvec_le(m,H1,X1)){ ret=0; break; }
    if(attempt==2) break;
    for(int i=0;i<m;i++){
      expand_radius(e[i],H0[i],H1[i]);
    }
  }
cleanup:
  RMF(J,m,m); RMF(J0,m,m); RMF(J1,m,m); RMF(R,m,m); RMF(M0,m,m); RMF(M1,m,m);
  RVF(F,m); RVF(F0,m); RVF(F1,m); RVF(X0,m); RVF(X1,m); RVF(H0,m); RVF(H1,m);
  return ret;
}

/** @} */

//EOF
