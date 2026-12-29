/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<isys.h>

int main(int argc, char *argv[])
{
  int i,n=10,LDA,LDX,debug=0,k;
  double *E=NULL,*Ebin=NULL,tp[]={1.0, 2.0, 1.0, 0.0};
  dcomplex *A=NULL,*X=NULL,*lambda=NULL;

  // options
  i=1;
  while(i<argc){
    if(STR_EQ(argv[i],"-d0")) debug=0;
    else if(STR_EQ(argv[i],"-d1")) debug=1;
    else if(STR_EQ(argv[i],"-d2")) debug=2;
    else if(STR_EQ(argv[i],"-d3")) debug=3;
    else if(STR_EQ(argv[i],"-sym")) { tp[0]=1; tp[1]=2; tp[2]=1; tp[3]=0; }
    else if(STR_EQ(argv[i],"-t3"))  { tp[0]=1; tp[1]=2; tp[2]=3; tp[3]=0; }
    else if(STR_EQ(argv[i],"-t4"))  { tp[0]=1; tp[1]=2; tp[2]=0; tp[3]=1.5; }
    else if(STR_EQ(argv[i],"-n") && i+1<argc) { n=atoi(argv[++i]); }
    else{ printf("Error!\n"); return 1; }
    i++;
  }
  if(n<1) return 1;
  k=n;

  // allocation
  LDA=n; A=libis_zmat_allocate(LDA,n);
  LDX=n; X=libis_zmat_allocate(LDX,n);
  lambda=libis_zvec_allocate(n);
  E=libis_dvec_allocate(n);
  Ebin=libis_dvec_allocate(n);

  // initialize
  libis_zmat_toeplitz(n,n,A,LDA,4,tp,1);
  libis_zmat_set_eye(n,n,X,LDX);
  libis_zvec_set_zeros(n,lambda);

  // print
  libis_zmat_print(n,n,A,LDA,"A=",'f',0);

  // compute
  k=libis_zhpeig(n, X, LDX, lambda, A, LDA, debug);
  int failed=k!=n;
  if(failed){ fprintf(stderr,"Incomplete eigenbasis.\n"); goto cleanup; }
  libis_zeig_sort(n,k,lambda,X,LDX);

  // output  
  libis_zeig_residual_norm_max(k,E,A,LDA,X,LDX,lambda);
  libis_dvec_log2_abs_dvec(k,Ebin,E);
  printf("Number of computed eigenpairs = %d\n",k);
  if(k<n){
    printf("Failed to compute.\n");
  }else{
    printf("Succeeded to compute.\n");
  }

  libis_zmat_print(n,k,X,LDX,"X=",'f',1);
  libis_zvec_print(k,lambda,"lambda=",'f',2);
  libis_dvec_print(k,E,"E=",'e',0);
  libis_dvec_print(k,Ebin,"log2(E)=",'f',1);
  printf("max(E)=%.0e\n",libis_dnorm_max_dvec(k,E));
  printf("max(log2(E))=%.2g\n",libis_dmax_dvec(k,Ebin));

  failed=!libis_dvec_is_finite(k,E) || !(libis_dnorm_max_dvec(k,E)<1e-12);
cleanup:
  A=libis_zmat_free(A);
  X=libis_zmat_free(X);
  lambda=libis_zvec_free(lambda);
  E=libis_dvec_free(E);
  Ebin=libis_dvec_free(Ebin);

  // done
  return failed;
}
