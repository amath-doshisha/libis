/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<isys.h>

int main(int argc, char *argv[])
{
  int i,n=10,LDA,LDX,debug=0,k,prec=256;
  rmulti **A=NULL,**X=NULL,**lambda=NULL,**E=NULL,**Ebin=NULL,*a=NULL;
  double tp[]={1.0, 2.0, 1.0, 0.0};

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
    else if(STR_EQ(argv[i],"-prec") && i+1<argc) { prec=atoi(argv[++i]); }
    else if(STR_EQ(argv[i],"-n") && i+1<argc) { n=atoi(argv[++i]); }
    else{ printf("Error!\n"); return 1; }
    i++;
  }
  if(n<1){ fprintf(stderr,"Matrix order must be positive.\n"); return 1; }
  // -sym and -t3 have n simple real eigenvalues. For -t4, with t=lambda-2,
  // D_n=t D_(n-1)-1.5 D_(n-3). Each nonzero triple has one real root.
  // If n%3 != 0, lambda=2 contributes one independent eigenvector,
  // even when its algebraic multiplicity is two.
  const int expected = tp[3]!=0 ? n/3 + (n%3!=0) : n;

  // set default precision
  libis_set_default_prec(prec);
  printf("prec=%d\n",prec);
  
  // allocation
  LDA=n; A=libis_rmat_allocate(LDA,n);
  LDX=n; X=libis_rmat_allocate(LDX,n);
  lambda=libis_rvec_allocate(n);
  E=libis_rvec_allocate(n);
  Ebin=libis_rvec_allocate(n);
  a=libis_rallocate();
  
  // initialize
  libis_rmat_toeplitz(n,n,A,LDA,4,tp,1);
  libis_rmat_set_eye(n,n,X,LDX);
  libis_rvec_set_zeros(n,lambda);

  // print
  libis_rmat_print(n,n,A,LDA,"A=",'f',0);

  // compute
  k=libis_rhpeig(n,X,LDX,lambda,A,LDA,debug);
  printf("Number of expected independent real eigenpairs = %d\n",expected);
  printf("Number of computed eigenpairs = %d\n",k);
  puts(k==expected ? "Succeeded to compute." : "Failed to compute.");

  // Use all n rows for each of the k returned eigenpairs.
  if(k>0 && k<=n){
    libis_reig_sort(n,k,lambda,X,LDX);
    rmulti **F=libis_rvec_allocate(n);
    for(i=0; i<k; ++i){
      libis_reig_residual(n,F,A,LDA,&COL(X,i,LDX),lambda[i]);
      libis_rmax_abs_rvec(E[i],n,F);
    }
    libis_rvec_free(n,F);
    libis_rvec_log2_abs_rvec(k,Ebin,E);

    libis_rmat_print(n,k,X,LDX,"X=",'f',1);
    libis_rvec_print(k,lambda,"lambda=",'e',2);
    libis_rvec_print(k,E,"E=",'e',0);
    libis_rvec_print(k,Ebin,"log2(E)=",'f',1);
    libis_rmax_abs_rvec(a,k,E); mpfr_printf("max(E)=%.0Re\n",a);
    libis_rmax_rvec(a,k,Ebin);  mpfr_printf("max(log2(E))=%.2Rf\n",a);
  }

  int valid=k==expected && libis_rvec_is_finite(k,E);
  if(valid && prec==256){
    libis_rmax_abs_rvec(a,k,E);
    valid=mpfr_cmp_d(a,1e-70)<0;
  }
  // free
  A=libis_rmat_free(LDA,n,A);
  X=libis_rmat_free(LDX,n,X);
  lambda=libis_rvec_free(n,lambda);
  E=libis_rvec_free(n,E);
  Ebin=libis_rvec_free(n,Ebin);
  a=libis_rmfree(a);

  // done
  return !valid;
}
