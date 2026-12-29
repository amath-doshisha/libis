/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<limits.h>
#include<isys.h>

/**
 @file  ceig_hqr.c
 @brief 多倍長精度複素数型cmultiによるHessenberg型行列に前処理をした後にQR法で固有値を計算.
 @details cmulti型の関数に関する定義は @ref cmulti.c を参照のこと.
          cmulti型のベクトルの関数に関する定義は @ref cvec.c を参照のこと.
          cmulti型の行列の関数に関する定義は @ref cmat.c を参照のこと.
          cmulti型の固有値問題に関する定義は @ref ceig.c を参照のこと.
 */


/* Shift from the trailing 2-by-2 block [a b; c d].  Choose the larger
 * denominator in d - bc/(delta +/- sqrt(delta^2+bc)) to avoid cancellation. */
static void qr_shift(cmulti *mu, cmulti *a, cmulti *b, cmulti *c, cmulti *d,
                     cmulti **work, rmulti **r)
{
  cmulti *delta=work[0], *bc=work[1], *disc=work[2], *root=work[3];
  cmulti *plus=work[4], *minus=work[5];
  csub_cc(delta,a,d);
  cmul_cd(delta,delta,0.5);
  cmul_cc(bc,b,c);
  cmul_cc(disc,delta,delta);
  cadd_cc(disc,disc,bc);
  if(cis_zero(disc)) cset_zero(root);
  else csqrt_c(root,disc);
  cadd_cc(plus,delta,root);
  csub_cc(minus,delta,root);
  rabs_c(r[0],plus);
  rabs_c(r[1],minus);
  cmulti *den=mpfr_greater_p(r[0],r[1]) ? plus : minus;
  if(cis_zero(den)) cset_c(mu,d);
  else {
    cdiv_cc(disc,bc,den);
    csub_cc(mu,d,disc);
  }
}

/* Apply [p q; -conj(q) conj(p)] without overwriting either input early. */
static void qr_rotate(cmulti *x, cmulti *y, cmulti *p, cmulti *q,
                      cmulti *pc, cmulti *qc, cmulti **tmp, rmulti **r)
{
  cmul_cc_ws(tmp[0],p,x,1,r,1,tmp+3);
  cmul_cc_ws(tmp[1],q,y,1,r,1,tmp+3);
  cadd_cc(tmp[0],tmp[0],tmp[1]);
  cmul_cc_ws(tmp[1],pc,y,1,r,1,tmp+3);
  cmul_cc_ws(tmp[2],qc,x,1,r,1,tmp+3);
  csub_cc(y,tmp[1],tmp[2]);
  cset_c(x,tmp[0]);
}

/* One implicit QR step on the unreduced block lo:hi. Extend each
 * similarity to the off-block entries so the whole Schur form is valid. */
static void qr_step(int n, cmulti **h, int lo, int hi, cmulti *mu,
                    cmulti **work, rmulti **r)
{
  cmulti *u=work[0], *v=work[1], *uc=work[2], *vc=work[3];
  for(int k=lo;k<hi;k++){
    int start=(k==lo ? k : k-1);
    if(k==lo) csub_cc(u,MAT(h,k,k,n),mu);
    else cset_c(u,MAT(h,k,k-1,n));
    cset_c(v,MAT(h,k+1,start,n));
    if(cis_zero(v)) continue;
    mpfr_hypot(r[0],C_R(u),C_I(u),MPFR_RNDN);
    mpfr_hypot(r[1],C_R(v),C_I(v),MPFR_RNDN);
    mpfr_hypot(r[0],r[0],r[1],MPFR_RNDN);
    cdiv_cr(u,u,r[0]);
    cdiv_cr(v,v,r[0]);
    cconj_c(uc,u);
    cconj_c(vc,v);
    for(int j=start;j<n;j++)
      qr_rotate(MAT(h,k,j,n),MAT(h,k+1,j,n),uc,vc,u,v,work+4,r);
    if(k>lo) cset_zero(MAT(h,k+1,k-1,n));
    for(int i=0;i<=hi && i<=k+2;i++)
      qr_rotate(MAT(h,i,k,n),MAT(h,i,k+1,n),u,v,uc,vc,work+4,r);
  }
}

/* A small subdiagonal alone is insufficient for a badly scaled block.
 * Also bound its product with the opposite off-diagonal entry. */
static int qr_split(cmulti *a, cmulti *b, cmulti *c, cmulti *d, rmulti **r, int prec)
{
  if(cis_zero(c)) return 1;
  rabs_c(r[0],a);
  rabs_c(r[1],d);
  radd_rr(r[0],r[0],r[1]);
  mpfr_mul_2si(r[1],r[0],4-prec,MPFR_RNDN);
  rabs_c(r[2],c);
  if(!mpfr_lessequal_p(r[2],r[1])) return 0;
  rabs_c(r[3],b);
  rmul_rr(r[2],r[2],r[3]);
  rmul_rr(r[1],r[1],r[0]);
  return mpfr_lessequal_p(r[2],r[1]);
}

static void complex_qr(int n, cmulti **lambda, cmulti **A, int lda,
                       cmulti **B, int ldb, int debug)
{
  if(n<=0) return;
  int prec=cvec_get_prec_max(n,lambda);
  int input_prec=cmat_get_prec_max(n,n,A,lda);
  if(input_prec>prec) prec=input_prec;
  if(B){
    int output_prec=cmat_get_prec_max(n,n,B,ldb);
    if(output_prec>prec) prec=output_prec;
  }
  if(prec<=INT_MAX-32) prec+=32; /* guard bits for rotations and the shift */
  cmulti **h=cmat_allocate_prec(n,n,prec);
  cmulti **work=cvec_allocate_prec(9,prec), *mu=work[8];
  rmulti **r=rvec_allocate_prec(4,prec);
  chsnbrg_simtr(n,h,n,A,lda);
  for(int hi=n-1;hi>=0;hi--){
    int iter=0;
    while(hi>0){
      int lo=hi;
      while(lo>0 && !qr_split(MAT(h,lo-1,lo-1,n),MAT(h,lo-1,lo,n),
                              MAT(h,lo,lo-1,n),MAT(h,lo,lo,n),r,prec)) --lo;
      if(lo>0) cset_zero(MAT(h,lo,lo-1,n));
      if(lo==hi) break;
      if(++iter>128 || !cis_finite(MAT(h,hi,hi,n))){
        if(debug>0) fprintf(stderr,"[ceig_hqr] no convergence at index %d\n",hi);
        cvec_set_nan(hi+1,lambda);
        goto done;
      }
      cmulti *d=MAT(h,hi,hi,n), *c=MAT(h,hi,hi-1,n);
      if(iter%16==0){
        /* Break cycles when consecutive trailing shifts are identical. */
        rabs_c(r[0],c);
        cadd_cr(mu,d,r[0]);
      }else{
        qr_shift(mu,MAT(h,hi-1,hi-1,n),MAT(h,hi-1,hi,n),c,d,work,r);
      }
      qr_step(n,h,lo,hi,mu,work,r);
    }
    cset_c(lambda[hi],MAT(h,hi,hi,n));
    if(debug>0) printf("[ceig_hqr] index=%d iterations=%d\n",hi,iter);
  }
  cvec_sort(n,lambda,NULL);
  cvec_reverse(n,lambda);
done:
  if(B) cmat_copy_cmat(n,n,B,ldb,h,n);
  rvec_free(4,r);
  cvec_free(9,work);
  cmat_free(n,n,h);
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
 Complex shifted QR uses both components of A (LDA >= n). On convergence lambda is sorted in descending cvec_sort order.
 @warning After 128 unsuccessful steps for one eigenvalue, unresolved entries are NaN.
 @code{.c}
 ceig_hqr(n, lambda, A, LDA, debug);
 @endcode
 @see chsnbrg_simtr(), cvec_sort(), cvec_reverse(), Golub and Van Loan, Matrix Computations.
 @else
 @brief ヘッセンベルグ形の QR 法で固有値を計算。
 @param[in] n 寸法 n。
 @param[out] lambda 結果 lambda の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 複素シフト付き QR 法で A の実部と虚部を使う（LDA >= n）。収束時は cvec_sort の降順で lambda を返す。
 @warning 1 固有値につき 128 回で収束しない場合、未確定の固有値は NaN。
 @code{.c}
 ceig_hqr(n, lambda, A, LDA, debug);
 @endcode
 @see chsnbrg_simtr(), cvec_sort(), cvec_reverse(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void ceig_hqr(int n, cmulti **lambda, cmulti **A, int LDA, int debug)
{
  complex_qr(n,lambda,A,LDA,NULL,0,debug);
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
 Complex shifted QR uses both components of A (LDA >= n). On convergence lambda is sorted in descending cvec_sort order.
 @warning After 128 unsuccessful steps for one eigenvalue, unresolved entries are NaN.
 @note Use m = n and LDB >= n. B holds the complex Schur form in iteration order, or the last iterate on failure.
 @code{.c}
 ceig_hqr_mt(m, n, B, LDB, lambda, A, LDA, debug);
 @endcode
 @see chsnbrg_simtr(), cvec_sort(), cvec_reverse(), Golub and Van Loan, Matrix Computations.
 @else
 @brief QR 法で固有値を計算して変換後の行列を B に格納。
 @param[in] m 寸法 m。
 @param[in] n 寸法 n。
 @param[out] B 結果 B の格納先。
 @param[in] LDB 格納寸法（要素単位）。
 @param[out] lambda 結果 lambda の格納先。
 @param[in] A 入力 A。
 @param[in] LDA 格納寸法（要素単位）。
 @param[in] debug 診断出力の詳細度。
 @details 有効な寸法と添字を使い、呼出側の更新領域は入力と分ける。 列優先の位置は i + j*LD。 多倍長要素は使用前に初期化する。スカラー演算ごとにその精度で丸めが生じ得る。 戻り値なし。
 複素シフト付き QR 法で A の実部と虚部を使う（LDA >= n）。収束時は cvec_sort の降順で lambda を返す。
 @warning 1 固有値につき 128 回で収束しない場合、未確定の固有値は NaN。
 @note m = n、LDB >= n とする。B は反復順の複素 Schur 形で、未収束時は最後の反復結果。
 @code{.c}
 ceig_hqr_mt(m, n, B, LDB, lambda, A, LDA, debug);
 @endcode
 @see chsnbrg_simtr(), cvec_sort(), cvec_reverse(), Golub and Van Loan, Matrix Computations.
 @endif
 */
void ceig_hqr_mt(int m, int n, cmulti **B, int LDB, cmulti **lambda, cmulti **A, int LDA, int debug)
{
  if(m!=n){ if(n>0) cvec_set_nan(n,lambda); return; }
  complex_qr(n,lambda,A,LDA,B,LDB,debug);
}

/** @} */


//EOF
