/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<isys.h>

int main()
{
  int n=10,LDA;
  double *A0=NULL,*A=NULL,*b=NULL,*x=NULL,*x0=NULL,*r=NULL;

  // allocation
  LDA=n; A=libis_dmat_allocate(LDA,n);
  LDA=n; A0=libis_dmat_allocate(LDA,n);
  b=libis_dvec_allocate(n);
  x=libis_dvec_allocate(n);
  x0=libis_dvec_allocate(n);
  r=libis_dvec_allocate(n);

  // initialize
  libis_init_genrand(0);
  libis_dmat_set_rand(n,n,A,LDA,2,-1);
  libis_dmat_copy(n,n,A0,LDA,A,LDA);
  libis_dvec_set_ones(n,x0);
  libis_dvec_mul_dmat_dvec(n,n,b,A,LDA,x0);
  libis_dvec_copy_dvec(n,x,b);


  printf("before\n");
  libis_dmat_print(n,n,A,LDA,"A=",'f',2);
  libis_dvec_print(n,b,"b=",'f',2);
  libis_dvec_print(n,x0,"x0=",'f',2);

  printf("after\n");
  int info=libis_dsolve(n,1,x,n,A,LDA);
  libis_dmat_print(n,n,A,LDA,"A=",'f',2);
  libis_dvec_print(n,x,"x=",'f',2);
  libis_dvec_print(n,x0,"x0=",'f',2);

  // residual
  libis_dsolve_residual(n,1,r,n,A0,LDA,x,n,b,n);
  libis_dvec_print(n,r,"r=b-A0*x=",'e',2);

  libis_dvec_sub_dvec_dvec(n,x,x,x0);
  libis_dvec_print(n,x,"x-x0=",'e',2);
  double error=libis_dnorm_max_dvec(n,x);
  int failed=info || !libis_dvec_is_finite(n,x) || !(error<1e-12);
  printf("||x-x0||=%.2e\n",libis_dnorm_max_dvec(n,x));

  // free
  A=libis_dmat_free(A);
  A0=libis_dmat_free(A0);
  x=libis_dvec_free(x);
  x0=libis_dvec_free(x0);
  r=libis_dvec_free(r);
  b=libis_dvec_free(b);

  // done
  return failed;
}
