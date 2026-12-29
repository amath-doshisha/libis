/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<isys.h>
#include<math.h>

int main(int argc, char *argv[])
{
  int i,n=10,LDA,LDX,debug=0,k;
  double *A=NULL,*X=NULL,*lambda=NULL,*E=NULL,*Ebin=NULL,tp[]={1.0, 2.0, 1.0, 0.0};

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
  if(n<1){ fprintf(stderr,"Matrix order must be positive.\n"); return 1; }
  // -sym and -t3 have n simple real eigenvalues. For -t4, with t=lambda-2,
  // D_n=t D_(n-1)-1.5 D_(n-3). Each nonzero triple has one real root.
  // If n%3 != 0, lambda=2 contributes one independent eigenvector,
  // even when its algebraic multiplicity is two.
  const int expected = tp[3]!=0 ? n/3 + (n%3!=0) : n;
  
  // allocation
  LDA=n; A=libis_dmat_allocate(LDA,n);
  LDX=n; X=libis_dmat_allocate(LDX,n);
  lambda=libis_dvec_allocate(n);
  E=libis_dvec_allocate(n);
  Ebin=libis_dvec_allocate(n);
  
  // initialize
  libis_dmat_toeplitz(n,n,A,LDA,4,tp,1);
  libis_dmat_set_eye(n,n,X,LDX);
  libis_dvec_set_zeros(n,lambda);

  // print
  libis_dmat_print(n,n,A,LDA,"A=",'f',0);

  // compute
  k=libis_dhpeig(n, X, LDX, lambda, A, LDA, debug);
  printf("Number of expected independent real eigenpairs = %d\n",expected);
  printf("Number of computed eigenpairs = %d\n",k);
  const int repeated = tp[3]!=0 && n%3==2;
  // This fixture must recover at least one pair, even on partial convergence.
  const int minimum = repeated && n==5 ? 1 : 0;
  const int count_ok = repeated ? (k>=minimum && k<=expected) : k==expected;
  puts(k==expected ? "Succeeded to compute." :
       count_ok ? "Partial convergence." : "Unexpected eigenpair count.");

  // Use all n rows for each of the k returned eigenpairs.
  if(k>0 && k<=n){
    libis_deig_sort(n,k,lambda,X,LDX);
    double *F=libis_dvec_allocate(n);
    for(i=0; i<k; ++i){
      libis_deig_residual(n,F,A,LDA,&COL(X,i,LDX),lambda[i]);
      E[i]=libis_dnorm_max_dvec(n,F);
    }
    libis_dvec_free(F);
    libis_dvec_log2_abs_dvec(k,Ebin,E);

    libis_dmat_print(n,k,X,LDX,"X=",'f',1);
    libis_dvec_print(k,lambda,"lambda=",'e',2);
    libis_dvec_print(k,E,"E=",'e',0);
    libis_dvec_print(k,Ebin,"log2(E)=",'f',1);
    printf(repeated && n==5 ? "max(E)=%.17e\n" : "max(E)=%.0e\n",libis_dnorm_max_dvec(k,E));
    printf("max(log2(E))=%.2g\n",libis_dmax_dvec(k,Ebin));
  }

  int valid=count_ok && (k==0 || (libis_dvec_is_finite(k,E) && libis_dnorm_max_dvec(k,E)<1e-12));
  // For the defective 5-by-5 case the only real roots are 2 and
  // 2+cbrt(4.5). Reject zero vectors and parallel pairs even at low residual.
  if(repeated && n==5 && k>0 && k<=expected){
    double norm[2]={0,0}, dot=0;
    for(i=0;i<k;++i){
      for(int j=0;j<n;++j){
        double x=X[j+i*LDX];
        norm[i]+=x*x;
        if(i==1) dot+=x*X[j];
      }
      if(!isfinite(norm[i]) || !(norm[i]>0) || !isfinite(lambda[i])) valid=0;
    }
    if(k==2){
      double gram=norm[0]*norm[1]-dot*dot;
      printf("Gram determinant=%.17g\n",gram);
      if(!(gram>1e-12*norm[0]*norm[1])) valid=0;
    }
  }
  // free
  A=libis_dmat_free(A);
  X=libis_dmat_free(X);
  lambda=libis_dvec_free(lambda);
  E=libis_dvec_free(E);
  Ebin=libis_dvec_free(Ebin);

  // done
  return !valid;
}
