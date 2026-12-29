/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<isys.h>

int main()
{
  int n=10,LDA;
  dcomplex *A0=NULL,*A=NULL,*b=NULL,*x=NULL,*x0=NULL,*r=NULL;

  // allocation
  LDA=n; A=libis_zmat_allocate(LDA,n);
  LDA=n; A0=libis_zmat_allocate(LDA,n);
  b=libis_zvec_allocate(n);
  x=libis_zvec_allocate(n);
  x0=libis_zvec_allocate(n);
  r=libis_zvec_allocate(n);

  // initialize
  libis_init_genrand(0);
  libis_zmat_set_rand(n,n,A,LDA,2,-1);
  libis_zmat_copy(n,n,A0,LDA,A,LDA);
  libis_zvec_set_ones(n,x0);
  libis_zvec_mul_zmat_zvec(n,n,b,A,LDA,x0);
  libis_zvec_copy_zvec(n,x,b);

  printf("before\n");
  libis_zmat_print(n,n,A,LDA,"A=",'f',2);
  libis_zvec_print(n,b,"b=",'f',2);
  libis_zvec_print(n,x0,"x0=",'f',2);

  printf("after\n");
  int info=libis_zsolve(n,1,x,n,A,LDA);
  libis_zmat_print(n,n,A,LDA,"A=",'f',2);
  libis_zvec_print(n,x,"x=",'f',2);
  libis_zvec_print(n,x0,"x0=",'f',2);

  // residual
  libis_zsolve_residual(n,1,r,n,A0,LDA,x,n,b,n);
  libis_zvec_print(n,r,"r=b-A0*x=",'e',2);

  libis_zvec_sub_zvec_zvec(n,x,x,x0);
  libis_zvec_print(n,x,"x-x0=",'e',2);
  double error=libis_dnorm_max_zvec(n,x);
  int failed=info || !libis_zvec_is_finite(n,x) || !(error<1e-12);
  printf("||x-x0||=%.2e\n",libis_dnorm_max_zvec(n,x));


  // free
  A0=libis_zmat_free(A0);
  A=libis_zmat_free(A);
  b=libis_zvec_free(b);
  x=libis_zvec_free(x);
  x0=libis_zvec_free(x0);
  r=libis_zvec_free(r);

  // done
  return failed;
}
