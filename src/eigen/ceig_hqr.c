/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<limits.h>
#include<isys.h>

/**
 @file ceig_hqr.c
 @if en
 @brief Hessenberg reduction and QR iteration for multiple-precision complex numbers.
 @see @ref cmulti.c, @ref cvec.c, @ref cmat.c, @ref ceig.c
 @else
 @brief 多倍長精度の複素数を用いたヘッセンベルグ化と QR 反復。
 @see @ref cmulti.c, @ref cvec.c, @ref cmat.c, @ref ceig.c
 @endif
 */


/* Shift from the trailing 2-by-2 block [a b; c d].  Choose the larger
 * denominator in d - bc/(delta +/- sqrt(delta^2+bc)) to avoid cancellation. */
static void qr_shift(cmulti *mu, cmulti *a, cmulti *b, cmulti *c, cmulti *d,
                     cmulti **work, rmulti **r)
{
  cmulti *delta=work[0], *bc=work[1], *disc=work[2], *root=work[3];
  cmulti *plus=work[4], *minus=work[5];
  libis_csub_cc(delta,a,d);
  libis_cmul_cd(delta,delta,0.5);
  libis_cmul_cc(bc,b,c);
  libis_cmul_cc(disc,delta,delta);
  libis_cadd_cc(disc,disc,bc);
  if(libis_cis_zero(disc)) libis_cset_zero(root);
  else libis_csqrt_c(root,disc);
  libis_cadd_cc(plus,delta,root);
  libis_csub_cc(minus,delta,root);
  libis_rabs_c(r[0],plus);
  libis_rabs_c(r[1],minus);
  cmulti *den=mpfr_greater_p(r[0],r[1]) ? plus : minus;
  if(libis_cis_zero(den)) libis_cset_c(mu,d);
  else {
    libis_cdiv_cc(disc,bc,den);
    libis_csub_cc(mu,d,disc);
  }
}

/* Apply [p q; -conj(q) conj(p)] without overwriting either input early. */
static void qr_rotate(cmulti *x, cmulti *y, cmulti *p, cmulti *q,
                      cmulti *pc, cmulti *qc, cmulti **tmp, rmulti **r)
{
  libis_cmul_cc_ws(tmp[0],p,x,1,r,1,tmp+3);
  libis_cmul_cc_ws(tmp[1],q,y,1,r,1,tmp+3);
  libis_cadd_cc(tmp[0],tmp[0],tmp[1]);
  libis_cmul_cc_ws(tmp[1],pc,y,1,r,1,tmp+3);
  libis_cmul_cc_ws(tmp[2],qc,x,1,r,1,tmp+3);
  libis_csub_cc(y,tmp[1],tmp[2]);
  libis_cset_c(x,tmp[0]);
}

/* One implicit QR step on the unreduced block lo:hi. Extend each
 * similarity to the off-block entries so the whole Schur form is valid. */
static void qr_step(int n, cmulti **h, int lo, int hi, cmulti *mu,
                    cmulti **work, rmulti **r)
{
  cmulti *u=work[0], *v=work[1], *uc=work[2], *vc=work[3];
  for(int k=lo;k<hi;k++){
    int start=(k==lo ? k : k-1);
    if(k==lo) libis_csub_cc(u,MAT(h,k,k,n),mu);
    else libis_cset_c(u,MAT(h,k,k-1,n));
    libis_cset_c(v,MAT(h,k+1,start,n));
    if(libis_cis_zero(v)) continue;
    mpfr_hypot(r[0],C_R(u),C_I(u),MPFR_RNDN);
    mpfr_hypot(r[1],C_R(v),C_I(v),MPFR_RNDN);
    mpfr_hypot(r[0],r[0],r[1],MPFR_RNDN);
    libis_cdiv_cr(u,u,r[0]);
    libis_cdiv_cr(v,v,r[0]);
    libis_cconj_c(uc,u);
    libis_cconj_c(vc,v);
    for(int j=start;j<n;j++)
      qr_rotate(MAT(h,k,j,n),MAT(h,k+1,j,n),uc,vc,u,v,work+4,r);
    if(k>lo) libis_cset_zero(MAT(h,k+1,k-1,n));
    for(int i=0;i<=hi && i<=k+2;i++)
      qr_rotate(MAT(h,i,k,n),MAT(h,i,k+1,n),u,v,uc,vc,work+4,r);
  }
}

/* A small subdiagonal alone is insufficient for a badly scaled block.
 * Also bound its product with the opposite off-diagonal entry. */
static int qr_split(cmulti *a, cmulti *b, cmulti *c, cmulti *d, rmulti **r, int prec)
{
  if(libis_cis_zero(c)) return 1;
  libis_rabs_c(r[0],a);
  libis_rabs_c(r[1],d);
  libis_radd_rr(r[0],r[0],r[1]);
  mpfr_mul_2si(r[1],r[0],4-prec,MPFR_RNDN);
  libis_rabs_c(r[2],c);
  if(!mpfr_lessequal_p(r[2],r[1])) return 0;
  libis_rabs_c(r[3],b);
  libis_rmul_rr(r[2],r[2],r[3]);
  libis_rmul_rr(r[1],r[1],r[0]);
  return mpfr_lessequal_p(r[2],r[1]);
}

static void complex_qr(int n, cmulti **lambda, cmulti **A, int lda,
                       cmulti **B, int ldb, int debug)
{
  if(n<=0) return;
  int prec=libis_cvec_get_prec_max(n,lambda);
  int input_prec=libis_cmat_get_prec_max(n,n,A,lda);
  if(input_prec>prec) prec=input_prec;
  if(B){
    int output_prec=libis_cmat_get_prec_max(n,n,B,ldb);
    if(output_prec>prec) prec=output_prec;
  }
  if(prec<=INT_MAX-32) prec+=32; /* guard bits for rotations and the shift */
  cmulti **h=libis_cmat_allocate_prec(n,n,prec);
  cmulti **work=libis_cvec_allocate_prec(9,prec), *mu=work[8];
  rmulti **r=libis_rvec_allocate_prec(4,prec);
  libis_chsnbrg_simtr(n,h,n,A,lda);
  for(int hi=n-1;hi>=0;hi--){
    int iter=0;
    while(hi>0){
      int lo=hi;
      while(lo>0 && !qr_split(MAT(h,lo-1,lo-1,n),MAT(h,lo-1,lo,n),
                              MAT(h,lo,lo-1,n),MAT(h,lo,lo,n),r,prec)) --lo;
      if(lo>0) libis_cset_zero(MAT(h,lo,lo-1,n));
      if(lo==hi) break;
      if(++iter>128 || !libis_cis_finite(MAT(h,hi,hi,n))){
        if(debug>0) fprintf(stderr,"[libis_ceig_hqr] no convergence at index %d\n",hi);
        libis_cvec_set_nan(hi+1,lambda);
        goto done;
      }
      cmulti *d=MAT(h,hi,hi,n), *c=MAT(h,hi,hi-1,n);
      if(iter%16==0){
        /* Break cycles when consecutive trailing shifts are identical. */
        libis_rabs_c(r[0],c);
        libis_cadd_cr(mu,d,r[0]);
      }else{
        qr_shift(mu,MAT(h,hi-1,hi-1,n),MAT(h,hi-1,hi,n),c,d,work,r);
      }
      qr_step(n,h,lo,hi,mu,work,r);
    }
    libis_cset_c(lambda[hi],MAT(h,hi,hi,n));
    if(debug>0) printf("[libis_ceig_hqr] index=%d iterations=%d\n",hi,iter);
  }
  libis_cvec_sort(n,lambda,NULL);
  libis_cvec_reverse(n,lambda);
done:
  if(B) libis_cmat_copy_cmat(n,n,B,ldb,h,n);
  libis_rvec_free(4,r);
  libis_cvec_free(9,work);
  libis_cmat_free(n,n,h);
}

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
 Complex shifted QR uses both components of A (LDA >= n). On convergence lambda is sorted in descending libis_cvec_sort order.
 @warning After 128 unsuccessful steps for one eigenvalue, unresolved entries are NaN.
 @code{.c}
 libis_ceig_hqr(n, lambda, A, LDA, debug);
 @endcode
 @see libis_chsnbrg_simtr(), libis_cvec_sort(), libis_cvec_reverse(), Golub and Van Loan, Matrix Computations.
 @else
 @brief ヘッセンベルグ形の QR 法で固有値を計算。
 @param[in] n 寸法 n。
 @param[out] lambda 結果 lambda の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 複素シフト付き QR 法で A の実部と虚部を使う（LDA >= n）。収束時は libis_cvec_sort の降順で lambda を返す。
 @warning 1 固有値につき 128 回で収束しない場合、未確定の固有値は NaN。
 @code{.c}
 libis_ceig_hqr(n, lambda, A, LDA, debug);
 @endcode
 @see libis_chsnbrg_simtr(), libis_cvec_sort(), libis_cvec_reverse(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_ceig_hqr(int n, cmulti **lambda, cmulti **A, int LDA, int debug)
{
  complex_qr(n,lambda,A,LDA,NULL,0,debug);
}

/** @} */

/** @name 固有値計算に関する関数 */
/** @{ */

/**
 @if en
 @brief Compute QR eigenvalues and write the transformed matrix to B. If m differs from n, skip the computation and set lambda to NaN for positive n.
 @param[in] m Dimension m.
 @param[in] n Dimension n.
 @param[out] B Result storage for B.
 @param[in] LDB Leading dimension in elements.
 @param[out] lambda Result storage for lambda.
 @param[in] A Input A.
 @param[in] LDA Leading dimension in elements.
 @param[in] debug Diagnostic verbosity.
 @details Use valid dimensions and indices. Keep caller-owned mutable storage separate from inputs. Column-major offset: i + j*LD. Initialize multiprecision entries before use. Scalar steps can round at their own precision. No return value.
 Complex shifted QR uses both components of A (LDA >= n). On convergence lambda is sorted in descending libis_cvec_sort order.
 @warning After 128 unsuccessful steps for one eigenvalue, unresolved entries are NaN.
 @note Use m = n and LDB >= n. B holds the complex Schur form in iteration order, or the last iterate on failure.
 @code{.c}
 libis_ceig_hqr_mt(m, n, B, LDB, lambda, A, LDA, debug);
 @endcode
 @see libis_chsnbrg_simtr(), libis_cvec_sort(), libis_cvec_reverse(), Golub and Van Loan, Matrix Computations.
 @else
 @brief QR 法で固有値を計算して変換後の行列を B に格納。 m と n が異なる場合は計算せず、n が正なら lambda を NaN にする。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[out] lambda 結果 lambda の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 複素シフト付き QR 法で A の実部と虚部を使う（LDA >= n）。収束時は libis_cvec_sort の降順で lambda を返す。
 @warning 1 固有値につき 128 回で収束しない場合、未確定の固有値は NaN。
 @note m = n、LDB >= n とする。B は反復順の複素 Schur 形で、未収束時は最後の反復結果。
 @code{.c}
 libis_ceig_hqr_mt(m, n, B, LDB, lambda, A, LDA, debug);
 @endcode
 @see libis_chsnbrg_simtr(), libis_cvec_sort(), libis_cvec_reverse(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void libis_ceig_hqr_mt(int m, int n, cmulti **B, int LDB, cmulti **lambda, cmulti **A, int LDA, int debug)
{
  if(m!=n){ if(n>0) libis_cvec_set_nan(n,lambda); return; }
  complex_qr(n,lambda,A,LDA,B,LDB,debug);
}

/** @} */


//EOF
