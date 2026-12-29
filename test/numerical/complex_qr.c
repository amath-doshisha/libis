/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <float.h>
#include <stdio.h>

static int errors;
#define CHECK(e) do { if(!(e)){ fprintf(stderr,"line %d: %s\n",__LINE__,#e); ++errors; } } while(0)

static int close_to(cmulti *z, dcomplex w, int prec)
{
  mpfr_t t;
  mpfr_init2(t,prec);
  mpfr_sub_d(t,C_R(z),w.r,MPFR_RNDN);
  int ok=mpfr_number_p(t) && mpfr_cmpabs_ui(t,1)<0 &&
         (mpfr_zero_p(t) || mpfr_get_exp(t)<16-prec);
  mpfr_sub_d(t,C_I(z),w.i,MPFR_RNDN);
  ok=ok && mpfr_number_p(t) && mpfr_cmpabs_ui(t,1)<0 &&
     (mpfr_zero_p(t) || mpfr_get_exp(t)<16-prec);
  mpfr_clear(t);
  return ok;
}

/* Match multiplicities independently of sorting and Schur diagonal order. */
static int spectrum(int n, cmulti **v, int stride, const dcomplex *want, int prec)
{
  int used[4]={0};
  for(int i=0;i<n;i++){
    int j=0;
    while(j<n && (used[j] || !close_to(v[i*stride],want[j],prec))) ++j;
    if(j==n) return 0;
    used[j]=1;
  }
  return 1;
}

static void run(int n, const dcomplex *a, const dcomplex *want, int prec, int pad)
{
  int lda=n+1, ldb=n+pad;
  cmulti **A=libis_cmat_allocate_prec(lda,n,prec), **B=libis_cmat_allocate_prec(ldb,n,prec);
  cmulti **v=libis_cvec_allocate_prec(n,prec);
  for(int j=0;j<n;j++){
    for(int i=0;i<n;i++){
      dcomplex z=a[i*n+j];
      libis_cset_dd(MAT(A,i,j,lda),z.r,z.i);
    }
    libis_cset_d(MAT(A,n,j,lda),77);
    for(int i=n;i<ldb;i++) libis_cset_d(MAT(B,i,j,ldb),99);
  }
  libis_ceig_hqr(n,v,A,lda,0);
  CHECK(spectrum(n,v,1,want,prec));
  libis_cvec_set_nan(n,v);
  libis_ceig_hqr_mt(n,n,B,ldb,v,A,lda,0);
  CHECK(spectrum(n,v,1,want,prec));
  CHECK(spectrum(n,B,ldb+1,want,prec));
  /* Unitary similarity preserves the squared Frobenius norm. */
  mpfr_t norm;
  mpfr_init2(norm,prec);
  mpfr_set_zero(norm,1);
  for(int j=0;j<n;j++){
    for(int i=0;i<n;i++){
      CHECK(close_to(MAT(A,i,j,lda),a[i*n+j],prec));
      cmulti *b=MAT(B,i,j,ldb);
      mpfr_fma(norm,C_R(b),C_R(b),norm,MPFR_RNDN);
      mpfr_fma(norm,C_I(b),C_I(b),norm,MPFR_RNDN);
      dcomplex z=a[i*n+j];
      mpfr_sub_d(norm,norm,z.r*z.r+z.i*z.i,MPFR_RNDN);
      if(i>j) CHECK(libis_cis_zero(MAT(B,i,j,ldb)));
    }
    CHECK(mpfr_cmp_ui(C_R(MAT(A,n,j,lda)),77)==0);
    for(int i=n;i<ldb;i++) CHECK(mpfr_cmp_ui(C_R(MAT(B,i,j,ldb)),99)==0);
  }
  CHECK(mpfr_number_p(norm) && (mpfr_zero_p(norm) || mpfr_get_exp(norm)<16-prec));
  mpfr_clear(norm);
  libis_cmat_free(lda,n,A); libis_cmat_free(ldb,n,B); libis_cvec_free(n,v);
}

int main(void)
{
  for(int scale=-600;scale<=600;scale+=1200){
    dcomplex point={ldexp(3,scale),ldexp(4,scale)};
    dcomplex unit_vector=libis_znormalize_z(point), inverse=libis_zinv_z(point);
    dcomplex same=libis_zdiv_zz(point,point), ratio=libis_zdiv_dz(ldexp(25,scale),point);
    if(same.r!=1 || same.i!=0 || ratio.r!=3 || ratio.i!=-4) return 9;
    if(libis_dabs_z(point)!=ldexp(5,scale)) return 6;
    if(unit_vector.r!=0.6 || unit_vector.i!=0.8) return 7;
    if(inverse.r!=ldexp(0.12,-scale) || inverse.i!=ldexp(-0.16,-scale)) return 8;
  }
  dcomplex small={0.125,0}, pure={0,-137};
  if(libis_zget_exp(small)!=-2 || libis_zget_exp(pure)!=8) return 2;
  dcomplex dec=libis_ztrunc10_z(pure,2), bin=libis_ztrunc2_z(pure,3);
  if(dec.r!=0 || bin.r!=0 || dec.i!=-130 || bin.i!=-128) return 3;
  if(!signbit(libis_dtrunc10_d(-0.0,1)) || !signbit(libis_dtrunc2_d(-0.0,1))) return 4;
  if(libis_dtrunc2_d(DBL_MAX,2)!=ldexp(0.75,DBL_MAX_EXP) ||
     libis_dtrunc2_d(0.75,1)!=0.5 || libis_dtrunc10_d(0.125,2)!=0.12) return 5;
  const dcomplex rotation[]={{0,0},{-1,0},{1,0},{0,0}}, conjugates[]={{0,1},{0,-1}};
  const dcomplex scalar[]={{2,-3}};
  const dcomplex pair[]={{1,1},{0,2},{1,0},{1,1}}, roots[]={{0,0},{2,2}};
  const dcomplex dense[]={{0,2},{0,1},{0,2},{0,1},{0,2},{0,2},{0,2},{0,2},{0,1}};
  const dcomplex imag[]={{0,5},{0,1},{0,-1}};
  const dcomplex triangular[]={{1,2},{3,4},{1,-2},{0,0},{1,2},{0,3},{0,0},{0,0},{-1,1}};
  const dcomplex repeated[]={{1,2},{1,2},{-1,1}};
  const dcomplex cycle[]={{0,0},{0,1},{0,0},{0,0},{0,0},{0,0},{0,1},{0,0},
                          {0,0},{0,0},{0,0},{0,1},{0,1},{0,0},{0,0},{0,0}};
  const dcomplex unit[]={{1,0},{-1,0},{0,1},{0,-1}};
  for(int p=53;p<=256;p=(p==53?128:p*2)){
    run(1,scalar,scalar,p,0);
    run(2,rotation,conjugates,p,1);
    run(2,pair,roots,p,0);
    run(3,dense,imag,p,2);
    run(3,triangular,repeated,p,0);
    run(4,cycle,unit,p,0);
  }
  return errors!=0;
}
