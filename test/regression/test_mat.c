/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

/* Keep the historical text layout for comparisons. Use libis for every
 * operation and check the result independently of printed output. */
static void show_matrix(int m, int n, double *A, int LDA)
{
  int i,j;
  if(A==NULL){ printf("NULL\n"); return; }
  for(i=0; i<m; i++){
    for(j=0; j<n; j++){ printf("%+.1e ",MAT(A,i,j,LDA)); }
    printf("\n");
  }
}

int main(void)
{
  int m,n,LDA,LDB;
  double *A=NULL,*B=NULL;

  m=10; n=10;
  LDA=m; A=libis_dmat_allocate(LDA,n);
  LDB=m; B=libis_dmat_allocate(LDB,n);

  libis_dmat_set_all_d(m,n,A,LDA,0);
  printf("A=zeros(10,10)=\n");
  show_matrix(m,n,A,LDA);

  libis_dmat_set_all_d(5,5,A,LDA,-1);
  printf("A(1:5,1:5)=-1*ones(5,5);\n");
  libis_dmat_set_all_d(5,5,&MAT(A,5,5,LDA),LDA,-2);
  printf("A(6:10,6:10)=-2*ones(5,5)\n");
  printf("A=\n");
  show_matrix(m,n,A,LDA);

  libis_dmat_set_all_d(m,n,B,LDB,1);
  printf("B=ones(10,10)=\n");
  show_matrix(m,n,B,LDA);

  libis_dmat_add(m,n,B,LDB,A,LDA);
  printf("B=B+A=\n");
  show_matrix(m,n,B,LDB);

  libis_dmat_add(5,5,B,LDB,&MAT(B,5,5,LDB),LDB);
  printf("B(1:5,1:5)=B(1:5,1:5)+B(6:10,6:10);\n");
  printf("B=\n");
  show_matrix(m,n,B,LDB);

  int failed=0;
  for(int j=0;j<n;j++) for(int i=0;i<m;i++){
    double expected=(i<5)==(j<5)?-1:1;
    if(MAT(B,i,j,LDB)!=expected) failed=1;
  }
  A=libis_dmat_free(A);
  B=libis_dmat_free(B);
  return failed;
}
