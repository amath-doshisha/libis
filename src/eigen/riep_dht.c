/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <limits.h>
#include<stdio.h>
#include<stdlib.h>
#include<isys.h>

/**
 @file riep_dht.c
 @if en
 @brief Test matrices with prescribed eigenvalues by inverse Toda iteration for multiple-precision real numbers.
 @see @ref rmulti.c, @ref rvec.c, @ref rmat.c, @ref reig.c
 @else
 @brief 多倍長精度の実数を用いた戸田型の逆固有値法による指定固有値を持つ試験行列の生成。
 @see @ref rmulti.c, @ref rvec.c, @ref rmat.c, @ref reig.c
 @endif
 */

/**
 @if en
 @brief Construct A from Q and E by the Toda recurrence.
 @param[in] m Dimension m.
 @param[in] M Input M.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] Q m by M array of upper bidiagonal factor diagonals.
 @param[in] LDQ Leading dimension in elements.
 @param[in] E Subdiagonal entries, m−1 entries.
 @param[in] debug Unused.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_riep_dh_toda_qe_to_a(m, M, A, LDA, Q, LDQ, E, debug);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rmat_allocate_prec(), libis_rset_one(), libis_rset_r(), libis_rset_zero()
 @else
 @brief 戸田型の漸化式で Q と E から A を生成。
 @param[in] m 寸法 m。
 @param[in] M 入力 M。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] Q 上二重対角因子の対角を列に並べた m 行 M 列の行列。
 @param[in] LDQ 格納寸法（要素単位）。
 @param[in] E 下副対角成分（m−1 個）。
 @param[in] debug 未使用。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_riep_dh_toda_qe_to_a(m, M, A, LDA, Q, LDQ, E, debug);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rmat_allocate_prec(), libis_rset_one(), libis_rset_r(), libis_rset_zero()
 @endif
 */
void libis_riep_dh_toda_qe_to_a(int m, int M, rmulti **A, int LDA, rmulti **Q, int LDQ, rmulti **E, int debug)
{
  // init
  int k=0,n=0,l=0,LDR=0,prec=0;
  rmulti **R=NULL;

  // precision
  prec=libis_rmat_get_prec_max(m,m,A,LDA);

  //allocate
  LDR=m; R=libis_rmat_allocate_prec(LDR,m,prec);

  // set A=L
  for(n=0; n<m; n++){
    for(k=0; k<m; k++){
      if     (n==k)    { libis_rset_one(MAT(A,n,k,LDA)); }      // A[n][k]=1
      else if((n-k)==1){ libis_rset_r(MAT(A,n,k,LDA),E[k]); }    // A[n][k]=E[k]
      else             { libis_rset_zero(MAT(A,n,k,LDA)); }     // A[n][k]=0
    }
  }
  // set A=A*R
  for(l=M-1;l>=0;l--){
    for(n=0;n<m;n++){
      for(k=0;k<m;k++){
	if     ((k-n)==1){ libis_rset_one(MAT(R,n,k,LDR)); }             // R[n][k]=1
	else if(n==k)    { libis_rset_r(MAT(R,n,k,LDR),MAT(Q,k,l,LDQ)); } // R[n][k]=Q[k][l]
	else             { libis_rset_zero(MAT(R,n,k,LDR)); }            // R[n][k]=0
      }
    }
    libis_rmat_mmul_rmat_rmat(m,m,m,A,LDA,A,LDA,R,LDR); // A=A*R
  }
  // debug
  if(debug>0){

  }
  //done
  R=libis_rmat_free(LDR,m,R);

}

/**
 @if en
 @brief Construct a test matrix with prescribed eigenvalues by inverse Toda iteration.
 @param[in] m Dimension m.
 @param[in] M Positive Toda parameter M.
 @param[out] A Optional m by m matrix. NULL skips assembly.
 @param[in] LDA Leading dimension in elements.
 @param[out] Q Optional m by M factor. NULL uses temporary storage.
 @param[in] LDQ Leading dimension in elements.
 @param[out] E Optional vector of length m.
 @param[in] lambda m distinct positive eigenvalues.
 @param[in] c m positive weights.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_riep_dh_toda_tn(m, M, A, LDA, Q, LDQ, E, lambda, c, debug);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rmat_allocate_prec(), libis_rvec_allocate_prec(), libis_rallocate_prec(), libis_ivec_allocate()
 @else
 @brief 指定固有値を持つ行列を戸田型の逆固有値法で生成。
 @param[in] m 寸法 m。
 @param[in] M 正の戸田パラメータ M。
 @param[out] A m 行 m 列の行列。NULL なら組立を省略。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] Q m 行 M 列の因子。NULL なら一時領域を使用。
 @param[in] LDQ 格納寸法（要素単位）。
 @param[out] E 長さ m のベクトル。NULL 可。
 @param[in] lambda 相異なる正の固有値 m 個。
 @param[in] c 正の重み m 個。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_riep_dh_toda_tn(m, M, A, LDA, Q, LDQ, E, lambda, c, debug);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rmat_allocate_prec(), libis_rvec_allocate_prec(), libis_rallocate_prec(), libis_ivec_allocate()
 @endif
 */
void libis_riep_dh_toda_tn(int m, int M, rmulti **A, int LDA, rmulti **Q, int LDQ, rmulti **E, rmulti **lambda, rmulti **c, int debug)
{
  int prec=0,k=0,n=0,f_size=0,n_size=0,*Q0_size=NULL,*E0_size=NULL,LDQ1;
  rmulti *a=NULL,**f=NULL,***Q0=NULL,***E0=NULL,**sigma=NULL,**Q1=NULL,**E1=NULL;

  // init
  if(m<=0 || M<=0) LIBIS_FAIL();
  long long size=(M+1LL)*(m-1)+2LL*M;
  if(size>=INT_MAX) LIBIS_FAIL();
  n_size=(int)size;
  // precision
  prec=A ? libis_rmat_get_prec_max(m,m,A,LDA) : libis_rvec_get_prec_max(m,lambda);
  
  // allocate
  if(Q==NULL){ LDQ1=m; Q1=libis_rmat_allocate_prec(m,M,prec); }else{ LDQ1=LDQ; Q1=Q; }
  if(E==NULL){ E1=libis_rvec_allocate_prec(m,prec); }else{ E1=E; }
  sigma=libis_rvec_allocate_prec(m,prec);
  a=libis_rallocate_prec(prec);
  Q0_size=libis_ivec_allocate(m);
  Q0=calloc((size_t)m,sizeof *Q0);
  if(!Q0) LIBIS_FAIL();
  for(k=0; k<m; k++){
    Q0_size[k]=n_size-k*(M+1);
    Q0[k]=libis_rvec_allocate_prec(Q0_size[k],prec);
  }
  E0_size=libis_ivec_allocate(m);
  E0=calloc((size_t)m,sizeof *E0);
  if(!E0) LIBIS_FAIL();
  for(k=0; k<m; k++){
    E0_size[k]=n_size-(k+1)*(M+1)+1;
    E0[k]=libis_rvec_allocate_prec(E0_size[k],prec);
  }
  f_size=Q0_size[0]+1; f=libis_rvec_allocate_prec(f_size,prec);

  // generate sigma[n]
  libis_rinv_d(a,M);
  libis_rvec_pow_rvec_rscalar(m,sigma,lambda,a);
  // generate f[n]
  for(n=0; n<f_size; n++){
    libis_rset_d(f[n],0);
    for(k=0; k<m; k++){
      libis_rpow_ri(a,sigma[k],n); // a=(sigma[k])^n
      libis_radd_mul_rr(f[n],c[k],a); // f[n]=f[n]+c[k]*(sigma[k])^n
    }
  }
  // Q[0][n]=f[n+1]/f[n]
  for(n=0; n<Q0_size[0]; n++){
    if(n+1<f_size){ libis_rdiv_rr(Q0[0][n],f[n+1],f[n]); }
    else          { libis_rset_nan(Q0[0][n]); }
  }
  // E[0][n]=Q[0][n+M]-Q[0][n];
  k=0;
  for(n=0; n<E0_size[k]; n++){
    if(n+M<Q0_size[k] && n<Q0_size[k]){ libis_rsub_rr(E0[k][n],Q0[k][n+M],Q0[k][n]); }
    else                              { libis_rset_nan(E0[k][n]); }
  }  
  // loop for QE-table
  for(k=1; k<m; k++){
    // Q[k][n]=(E[k-1][n+1]*Q[k-1][n+M])/E[k-1][n];
    for(n=0; n<Q0_size[k]; n++){ libis_rdiv_rr(a,E0[k-1][n+1],E0[k-1][n]); libis_rmul_rr(Q0[k][n],a,Q0[k-1][n+M]); }
    // E[k][n]=Q[k][n+M]-Q[k][n]+E[k-1][n+1]
    for(n=0; n<E0_size[k]; n++){ libis_rsub_rr(a,Q0[k][n+M],Q0[k][n]); libis_radd_rr(E0[k][n],a,E0[k-1][n+1]); }
  }

  // debug
  if(debug>0){
    printf("Q=\n");
    for(n=0; n<n_size; n++){ for(k=0; k<m; k++){ if(n<Q0_size[k]){ mpfr_printf("%.3Re ",Q0[k][n]); } } printf("\n"); }
    printf("E=\n");
    for(n=0; n<n_size; n++){ for(k=0; k<m; k++){ if(n<E0_size[k]){ mpfr_printf("%.3Re ",E0[k][n]); } } printf("\n"); }
  }

  // generate vector E
  for(k=0; k<m; k++){ libis_rset_r(E1[k],E0[k][0]); }

  // generate matrix Q
  for(n=0;n<M;n++){
    for(k=0;k<m;k++){
      libis_rset_r(MAT(Q1,k,n,LDQ1),Q0[k][n]);
    }
  }


  // generate matrix A
  if(A!=NULL){ libis_riep_dh_toda_qe_to_a(m,M,A,LDA,Q1,LDQ1,E1,debug); }

  // done
  if(Q==NULL){ Q1=libis_rmat_free(LDQ1,M,Q1); }else{ Q1=NULL; }
  if(E==NULL){ E1=libis_rvec_free(m,E1); }else{ E1=NULL; }
  a=libis_rmfree(a);
  f=libis_rvec_free(f_size,f);
  sigma=libis_rvec_free(m,sigma);
  for(k=0; k<m; k++){ Q0[k]=libis_rvec_free(Q0_size[k],Q0[k]); } free(Q0); Q0=NULL;
  for(k=0; k<m; k++){ E0[k]=libis_rvec_free(E0_size[k],E0[k]); } free(E0); E0=NULL;
  Q0_size=libis_ivec_free(Q0_size);
  E0_size=libis_ivec_free(E0_size);
  return;
}


/**
 @if en
 @brief Construct A from Q and E by the Toda recurrence.
 @param[in] m Dimension m.
 @param[in] N Input N.
 @param[in] M Input M.
 @param[out] A Result storage for A.
 @param[in] LDA Leading dimension in elements.
 @param[in] Q m by M array of upper bidiagonal factor diagonals.
 @param[in] LDQ Leading dimension in elements.
 @param[in] E Subdiagonal entries, m−1 rows and N columns.
 @param[in] LDE Leading dimension in elements.
 @param[in] debug Unused.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_riep_ext_dh_toda_qe_to_a(m, N, M, A, LDA, Q, LDQ, E, LDE, debug);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rmat_allocate_prec(), libis_rmat_set_eye(), libis_rset_one(), libis_rset_r()
 @else
 @brief 戸田型の漸化式で Q と E から A を生成。
 @param[in] m 寸法 m。
 @param[in] N 入力 N。
 @param[in] M 入力 M。
 @param[out] A 結果 A の格納先。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] Q 上二重対角因子の対角を列に並べた m 行 M 列の行列。
 @param[in] LDQ 格納寸法（要素単位）。
 @param[in] E 下副対角成分（m−1 行 N 列）。
 @param[in] LDE 格納寸法（要素単位）。
 @param[in] debug 未使用。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_riep_ext_dh_toda_qe_to_a(m, N, M, A, LDA, Q, LDQ, E, LDE, debug);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rmat_allocate_prec(), libis_rmat_set_eye(), libis_rset_one(), libis_rset_r()
 @endif
 */
void libis_riep_ext_dh_toda_qe_to_a(int m, int N, int M, rmulti **A, int LDA, rmulti **Q, int LDQ, rmulti **E, int LDE, int debug)
{
  // init
  int k=0,n=0,l=0,LDR=0,LDL=0,prec=0;
  rmulti **R=NULL,**L=NULL;
  // precision
  prec=libis_rmat_get_prec_max(m,m,A,LDA);
  //allocate
  LDR=m; R=libis_rmat_allocate_prec(LDR,m,prec);
  LDL=m; L=libis_rmat_allocate_prec(LDL,m,prec);
  // A=I
  libis_rmat_set_eye(m,m,A,LDA);
  // set A=A*L
  for(l=0; l<N; l++){
    for(n=0; n<m; n++){
      for(k=0; k<m; k++){
	if     (n==k)    { libis_rset_one(MAT(L,n,k,LDL)); }              // L[n][k]=1
	else if((n-k)==1){ libis_rset_r(MAT(L,n,k,LDL),MAT(E,k,l,LDE)); }  // L[n][k]=E[k][l]
	else             { libis_rset_zero(MAT(L,n,k,LDL)); }             // L[n][k]=0
      }
    }
    libis_rmat_mmul_rmat_rmat(m,m,m,A,LDA,A,LDA,L,LDL); // A=A*L
  }   
  // set A=A*R
  for(l=M-1;l>=0;l--){
    for(n=0;n<m;n++){
      for(k=0;k<m;k++){
	if     ((k-n)==1){ libis_rset_one(MAT(R,n,k,LDR)); }             // R[n][k]=1
	else if(n==k)    { libis_rset_r(MAT(R,n,k,LDR),MAT(Q,k,l,LDQ)); } // R[n][k]=Q[k][l]
	else             { libis_rset_zero(MAT(R,n,k,LDR)); }            // R[n][k]=0
      }
    }
    libis_rmat_mmul_rmat_rmat(m,m,m,A,LDA,A,LDA,R,LDR); // A=A*R
  }
  // debug
  if(debug>0){

  }
  //done
  R=libis_rmat_free(LDR,m,R);
  L=libis_rmat_free(LDL,m,L);
}

/**
 @if en
 @brief Construct a test matrix with prescribed eigenvalues by inverse Toda iteration.
 @param[in] m Dimension m.
 @param[in] N Positive Toda parameter N.
 @param[in] M Positive Toda parameter M.
 @param[out] A Optional m by m matrix. NULL skips assembly.
 @param[in] LDA Leading dimension in elements.
 @param[out] Q Optional m by M factor. NULL uses temporary storage.
 @param[in] LDQ Leading dimension in elements.
 @param[out] E Optional m by N array. Only the first m−1 rows are written.
 @param[in] LDE Leading dimension in elements.
 @param[in] lambda m distinct positive eigenvalues.
 @param[in] c m positive weights.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 @code{.c}
 libis_riep_ext_dh_toda_tn(m, N, M, A, LDA, Q, LDQ, E, LDE, lambda, c, debug);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rmat_allocate_prec(), libis_rvec_allocate_prec(), libis_rallocate_prec(), libis_ivec_allocate()
 @else
 @brief 指定固有値を持つ行列を戸田型の逆固有値法で生成。
 @param[in] m 寸法 m。
 @param[in] N 正の戸田パラメータ N。
 @param[in] M 正の戸田パラメータ M。
 @param[out] A m 行 m 列の行列。NULL なら組立を省略。
 @param[in] LDA 格納寸法（要素単位）。
 @param[out] Q m 行 M 列の因子。NULL なら一時領域を使用。
 @param[in] LDQ 格納寸法（要素単位）。
 @param[out] E m 行 N 列の配列。先頭 m−1 行のみ書き込む。NULL 可。
 @param[in] LDE 格納寸法（要素単位）。
 @param[in] lambda 相異なる正の固有値 m 個。
 @param[in] c 正の重み m 個。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 @code{.c}
 libis_riep_ext_dh_toda_tn(m, N, M, A, LDA, Q, LDQ, E, LDE, lambda, c, debug);
 @endcode
 @see libis_rmat_get_prec_max(), libis_rmat_allocate_prec(), libis_rvec_allocate_prec(), libis_rallocate_prec(), libis_ivec_allocate()
 @endif
 */
void libis_riep_ext_dh_toda_tn(int m, int N, int M, rmulti **A, int LDA, rmulti **Q, int LDQ, rmulti **E, int LDE, rmulti **lambda, rmulti **c, int debug)
{
  int prec=0,k=0,n=0,f_size=0,n_size=0,*Q0_size=NULL,*E0_size=NULL,LDQ1,LDE1;
  rmulti *a=NULL,**f=NULL,***Q0=NULL,***E0=NULL,**sigma=NULL,**Q1=NULL,**E1=NULL;
  // init
  if(m<=0 || M<=0 || N<=0 || N>INT_MAX-M || N>INT_MAX/M) LIBIS_FAIL();
  long long size=((long long)M+N)*(m-1)+(long long)N*M+1;
  if(size>=INT_MAX) LIBIS_FAIL();
  n_size=(int)size;
  // precision
  prec=A ? libis_rmat_get_prec_max(m,m,A,LDA) : libis_rvec_get_prec_max(m,lambda);
  // allocate
  if(Q==NULL){ LDQ1=m; Q1=libis_rmat_allocate_prec(m,M,prec); }else{ LDQ1=LDQ; Q1=Q; }
  if(E==NULL){ LDE1=m; E1=libis_rmat_allocate_prec(m,N,prec); }else{ LDE1=LDE; E1=E; }
  sigma=libis_rvec_allocate_prec(m,prec);
  a=libis_rallocate_prec(prec);
  Q0_size=libis_ivec_allocate(m);
  Q0=calloc((size_t)m,sizeof *Q0);
  if(!Q0) LIBIS_FAIL();
  for(k=0; k<m; k++){
    Q0_size[k]=n_size-k*(M+N)-N;
    Q0[k]=libis_rvec_allocate_prec(Q0_size[k],prec);
  }
  E0_size=libis_ivec_allocate(m);
  E0=calloc((size_t)m,sizeof *E0);
  if(!E0) LIBIS_FAIL();
  for(k=0; k<m; k++){
    E0_size[k]=n_size-(k+1)*(M+N);
    E0[k]=libis_rvec_allocate_prec(E0_size[k],prec);
  }
  f_size=n_size;
  f=libis_rvec_allocate_prec(f_size,prec);
  // generate sigma[n]
  libis_rinv_d(a,M*N);
  libis_rvec_pow_rvec_rscalar(m,sigma,lambda,a);
  // generate f[n]
  for(n=0; n<f_size; n++){
    libis_rset_d(f[n],0);
    for(k=0; k<m; k++){
      libis_rpow_ri(a,sigma[k],n); // a=(sigma[k])^n
      libis_radd_mul_rr(f[n],c[k],a); // f[n]=f[n]+c[k]*(sigma[k])^n
    }
  }
  // Q[0][n]=f[n+N]/f[n]
  for(n=0; n<Q0_size[0]; n++){
    if(n+N<f_size){ libis_rdiv_rr(Q0[0][n],f[n+N],f[n]); }
    else          { libis_rset_nan(Q0[0][n]); }
  }
  // E[0][n]=Q[0][n+M]-Q[0][n];
  k=0;
  for(n=0; n<E0_size[k]; n++){
    if(n+M<Q0_size[k] && n<Q0_size[k]){ libis_rsub_rr(E0[k][n],Q0[k][n+M],Q0[k][n]); }
    else                              { libis_rset_nan(E0[k][n]); }
  }
  // loop for QE-table
  for(k=1; k<m; k++){
    // Q[k][n]=(E[k-1][n+N]*Q[k-1][n+M])/E[k-1][n];
    for(n=0; n<Q0_size[k]; n++){ libis_rdiv_rr(a,E0[k-1][n+N],E0[k-1][n]); libis_rmul_rr(Q0[k][n],a,Q0[k-1][n+M]); }
    // E[k][n]=Q[k][n+M]-Q[k][n]+E[k-1][n+N]
    for(n=0; n<E0_size[k]; n++){ libis_rsub_rr(a,Q0[k][n+M],Q0[k][n]); libis_radd_rr(E0[k][n],a,E0[k-1][n+N]); }
  }
  // debug
  if(debug>0){
    printf("Q=\n");
    for(n=0; n<n_size; n++){ for(k=0; k<m; k++){ if(n<Q0_size[k]){ mpfr_printf("%.3Re ",Q0[k][n]); } } printf("\n"); }
    printf("E=\n");
    for(n=0; n<n_size; n++){ for(k=0; k<m; k++){ if(n<E0_size[k]){ mpfr_printf("%.3Re ",E0[k][n]); } } printf("\n"); }
  }
  // generate vector E
  for(n=0; n<N; n++){
    for(k=0; k<m-1; k++){
      libis_rset_r(MAT(E1,k,n,LDE1),E0[k][M*n]);
    }
  }
  // generate matrix Q
  for(n=0; n<M; n++){
    for(k=0; k<m; k++){
      libis_rset_r(MAT(Q1,k,n,LDQ1),Q0[k][N*n]);
    }
  }
  // generate matrix A
  if(A!=NULL){ libis_riep_ext_dh_toda_qe_to_a(m,N,M,A,LDA,Q1,LDQ1,E1,LDE1,debug); }
  // done
  if(Q==NULL){ Q1=libis_rmat_free(LDQ1,M,Q1); }else{ Q1=NULL; }
  if(E==NULL){ E1=libis_rmat_free(LDE1,N,E1); }else{ E1=NULL; }
  a=libis_rmfree(a);
  f=libis_rvec_free(f_size,f);
  sigma=libis_rvec_free(m,sigma);
  for(k=0; k<m; k++){ Q0[k]=libis_rvec_free(Q0_size[k],Q0[k]); } free(Q0); Q0=NULL;
  for(k=0; k<m; k++){ E0[k]=libis_rvec_free(E0_size[k],E0[k]); } free(E0); E0=NULL;
  Q0_size=libis_ivec_free(Q0_size);
  E0_size=libis_ivec_free(E0_size);
  return;
}

