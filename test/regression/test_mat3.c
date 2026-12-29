/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<isys.h>

int main()
{
  int M=3,N=4,L=2,LDA1=M,LDA2=N,LDB1=M,LDB2=N,LDC1=M,LDC2=N,LDX1=M,LDX2=N;
  rmulti **A=NULL,**B=NULL,**C=NULL;
  cmulti **X=NULL;

  printf("sizeof(char)=%d\n",(int)sizeof(char));
  printf("sizeof(int)=%d\n",(int)sizeof(int));
  printf("sizeof(long int)=%d\n",(int)sizeof(long int));
  printf("sizeof(long long int)=%d\n",(int)sizeof(long long int));

  // init
  A=libis_rmat3_allocate(LDA1,LDA2,L);
  B=libis_rmat3_allocate(LDB1,LDB2,L);
  C=libis_rmat3_allocate(LDC1,LDC2,L);
  X=libis_cmat3_allocate(LDX1,LDX2,L);

  // body
  libis_rmat3_set_zeros(M,N,L,A,LDA1,LDA2);                   // A=0
  libis_rmat3_set_ones(M,N,L,B,LDB1,LDB2);                    // B=1
  libis_rmat3_neg(M,N,L,A,LDA1,LDA2,B,LDB1,LDB2);             // A=-B
  libis_rmat3_set_rand(M,N,L,B,LDB1,LDB2,2,-1);               // B=rand(M,N,L)
  libis_rmat3_add(M,N,L,C,LDC1,LDC2,A,LDA1,LDA2,B,LDB1,LDB2); // C=A+B
  libis_rmat3_print(M,N,L,A,LDA1,LDA2,"A=","f",3);
  libis_rmat3_print(M,N,L,B,LDB1,LDB2,"B=","f",3);
  libis_rmat3_print(M,N,L,C,LDC1,LDC2,"C=","f",3);
  libis_cmat3_print(M,N,L,X,LDX1,LDX2,"X=","f",3);

  int failed=0;
  rmulti *ref=libis_rallocate();
  for(int i=0;i<M*N*L;i++){
    mpfr_sub_ui(ref,B[i],1,MPFR_RNDN);
    if(mpfr_cmp_si(A[i],-1) || !mpfr_equal_p(ref,C[i])) failed=1;
  }
  libis_rmfree(ref);
  // done
  A=libis_rmat3_free(LDA1,LDA2,L,A);
  B=libis_rmat3_free(LDB1,LDB2,L,B);
  C=libis_rmat3_free(LDC1,LDC2,L,C);
  X=libis_cmat3_free(LDX1,LDX2,L,X);
  
  return failed;
}
