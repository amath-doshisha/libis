/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
// 日本語
#include<isys.h>

enum { MAT_RAND=0, MAT_T3, MAT_T4, MAT_CAUCHY };

int main(int argc, char *argv[])
{
  int i,mat=MAT_RAND,n=10,LDA,prec=53,prec2=512,info;
  cmulti **A0=NULL,**A=NULL,**b=NULL,**x=NULL,**y=NULL,**r=NULL;
  rmulti *E=NULL;
  double tp3[]={1.0,-1.0,2.0},tp4[]={1.0,-1.0,1.0,1.5};

  // options
  for(i=0; i<argc; i++){
    if(STR_EQ(argv[i],"-n") && i+1<argc) { n=atoi(argv[++i]); }
    else if(STR_EQ(argv[i],"-p") && i+1<argc) { prec2=atoi(argv[++i]); }
    else if(STR_EQ(argv[i],"-r"))  { mat=MAT_RAND; }
    else if(STR_EQ(argv[i],"-t3")) { mat=MAT_T3; }
    else if(STR_EQ(argv[i],"-t4")) { mat=MAT_T4; }
    else if(STR_EQ(argv[i],"-c"))  { mat=MAT_CAUCHY; }
  }

  // set default precision
  libis_set_default_prec(prec);
  printf("default precision is %d bits.\n",libis_get_default_prec());

  // allocation
  LDA=n; A=libis_cmat_allocate(LDA,n);
  LDA=n; A0=libis_cmat_allocate(LDA,n);
  b=libis_cvec_allocate(n);
  x=libis_cvec_allocate(n);
  y=libis_cvec_allocate(n);
  r=libis_cvec_allocate(n);
  E=libis_rallocate();

  printf("================\n");

  // initialize
  if(mat==MAT_RAND)        { libis_init_genrand(0); libis_cmat_set_rand(n,n,A0,LDA,2,-1); }
  else if(mat==MAT_T3)     { libis_cmat_toeplitz(n,n,A0,LDA,3,tp3,1); }
  else if(mat==MAT_T4)     { libis_cmat_toeplitz(n,n,A0,LDA,4,tp4,1); }
  else if(mat==MAT_CAUCHY) { libis_cmat_hilbert(n,n,A0,LDA); }
  libis_cmat_print(n,n,A0,LDA,"A=",'f',2);
  libis_cvec_set_rand(n,b,2,-1);
  libis_cvec_print_prec(n,b,"b=","f",20);

  printf("================\n");
  printf("[デフォルト精度で計算]\n");
  libis_cmat_copy_cmat(n,n,A,LDA,A0,LDA);  libis_cvec_copy_cvec(n,x,b); libis_csolve(n,1,x,n,A,LDA,&info); libis_cvec_copy_cvec(n,y,x);
  int failed=info!=0;
  if(info==0){
    libis_cvec_print_prec(n,x,"x=","e",20);
    printf("[残差を計算]\n");
    libis_csolve_residual(n,1,r,n,A0,LDA,x,n,b,n);
    libis_cvec_print_prec(n,r,"r=b-A0*x=","e",2);
    libis_rmax_abs_cvec(E,n,r);
    printf("||r||=%.2e\n",libis_rget_d(E));
  }else{
    printf("rank(A)=%d\n",info);
  }

  printf("================\n");
  printf("[精度%dbitsで計算]\n",prec2);
  libis_set_default_prec(prec2);
  libis_cvec_round_cvec(n,x,prec2);
  libis_cmat_copy_cmat(n,n,A,LDA,A0,LDA);
  libis_cvec_copy_cvec(n,x,b);
  libis_csolve(n,1,x,n,A,LDA,&info);
  if(info!=0) failed=1;
  if(info==0){
    libis_cvec_print_prec(n,x,"x=","e",20);
    printf("[残差を計算]\n");
    libis_cvec_round_cvec(n,r,prec2);
    libis_csolve_residual(n,1,r,n,A0,LDA,x,n,b,n);
    libis_cvec_print_prec(n,r,"r=b-A0*x=","e",2);
    libis_rmax_abs_cvec(E,n,r);
    printf("||r||=%.2e\n",libis_rget_d(E));

    printf("================\n");
    printf("[精度%dbitsで計算した結果を丸める]\n",prec2);
    libis_cvec_round_cvec(n,r,prec);
    libis_cvec_round_cvec(n,x,prec);
    libis_cvec_print_prec(n,x,"x=","e",20);
    printf("[残差を計算]\n");
    libis_csolve_residual(n,1,r,n,A0,LDA,x,n,b,n);
    libis_cvec_print_prec(n,r,"r=b-A0*x=","e",2);
    libis_rmax_abs_cvec(E,n,r);
    printf("||r||=%.2e\n",libis_rget_d(E));

    printf("[デフォルト精度の誤差を評価]\n");
    libis_cvec_round_cvec(n,r,prec);
    libis_cvec_sub_cvec_cvec(n,r,x,y);
    libis_cvec_div_2exp_cvec(n,r,r,libis_cvec_get_exp_max(n,x),libis_cvec_get_exp_max(n,x));
    libis_cvec_print_prec(n,r,"r=(x-y)/log2(x)=","e",2);
    libis_rmax_abs_cvec(E,n,r);
    printf("||r||=%.2e\n",libis_rget_d(E));
    libis_cvec_print_exp(n,r,"r=(x-y)/log2(x)=");

  }else{
    printf("rank(A)=%d\n",info);
  }


  // free
  E=libis_rmfree(E);
  A=libis_cmat_free(LDA,n,A);
  A0=libis_cmat_free(LDA,n,A0);
  b=libis_cvec_free(n,b);
  x=libis_cvec_free(n,x);
  y=libis_cvec_free(n,y);
  r=libis_cvec_free(n,r);

  // done
  return failed;
}
