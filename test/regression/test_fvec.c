/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"isys.h"

int main()
{
  int n,LDJ,digits=5;
  char *begin="begin(x,y,z,w,v,u)";
  char *str="{-x+x^2+2*y^2+2*z^2+2*w^2,-y+2*x*y+2*y*z+2*z*w,-z+y^2+2*x*z+2*y*w,-1+x+2*y+2*z+2*w}";
  //  const char *sx[]={ "2", "-1", "3", "-4", NULL };
  func_t *fF=NULL,*fJ=NULL;
  rmulti **rF=NULL,**rF0=NULL,**rF1=NULL,**rJ=NULL,**rJ0=NULL,**rJ1=NULL,**rx=NULL;
  cmulti **cF=NULL,**cF0=NULL,**cF1=NULL,**cFc=NULL,**cFr=NULL,**cJ=NULL,**cJ0=NULL,**cJ1=NULL,**cJc=NULL,**cJr=NULL,**cx=NULL;

  // vars
  libis_func_eval(libis_func_script(begin));

  // F
  fF=libis_func_eval(libis_func_script(str));
  n=libis_func_asize(fF);
  printf("n=%d\n",n);
  rF=libis_rvec_allocate(n);
  rF0=libis_rvec_allocate(n);
  rF1=libis_rvec_allocate(n);
  cF=libis_cvec_allocate(n);
  cF0=libis_cvec_allocate(n);
  cF1=libis_cvec_allocate(n);
  cFc=libis_cvec_allocate(n);
  cFr=libis_cvec_allocate(n);

  // x
  rx=libis_rvec_allocate(n);
  cx=libis_cvec_allocate(n);
  //  rvec_set_s(n,rx,sx);
  libis_rvec_set_rand(n,rx,2,-1);
  //  cvec_set_s(n,cx,sx);
  libis_cvec_set_rand(n,cx,2,-1);

  // J
  fJ=libis_func_eval(libis_func_grad(libis_func_retain(fF),libis_func_var1_list(n)));
  LDJ=n;
  rJ=libis_rmat_allocate(LDJ,n);
  rJ0=libis_rmat_allocate(LDJ,n);
  rJ1=libis_rmat_allocate(LDJ,n);
  cJ=libis_cmat_allocate(LDJ,n);
  cJ0=libis_cmat_allocate(LDJ,n);
  cJ1=libis_cmat_allocate(LDJ,n);
  cJc=libis_cmat_allocate(LDJ,n);
  cJr=libis_cmat_allocate(LDJ,n);

  // map
  libis_rvec_func_list(n,rF,fF,n,rx);
  libis_irvec_func_list(n,rF0,rF1,fF,n,rx,rx);
  libis_rmat_func_list2(n,n,rJ,LDJ,fJ,n,rx);
  libis_irmat_func_list2(n,n,rJ0,rJ1,LDJ,fJ,n,rx,rx);
  libis_cvec_func_list(n,cF,fF,n,cx);
  libis_icvec_func_list(n,cF0,cF1,fF,n,cx,cx);
  libis_icvec_mid_rad_icvec(n,cFc,cFr,cF0,cF1);
  libis_cmat_func_list2(n,n,cJ,LDJ,fJ,n,cx);
  libis_icmat_func_list2(n,n,cJ0,cJ1,LDJ,fJ,n,cx,cx);
  libis_icmat_center_radius(n,n,cJc,LDJ,cJr,LDJ,cJ0,LDJ,cJ1,LDJ);


  // output
  printf("fF="); libis_func_print(fF); printf("\n");
  printf("fJ="); libis_func_print(fJ); printf("\n");
  printf("------- real \n");
  libis_rvec_print(n,rx,"x=",'f',digits);
  libis_rvec_print(n,rF,"F=",'f',digits);
  libis_irvec_print(n,rF0,rF1,"[F]=",'f',digits);
  libis_rmat_print(n,n,rJ,LDJ,"J=",'f',digits);
  libis_irmat_print(n,n,rJ0,LDJ,rJ1,LDJ,"[J]=",'f',digits);
  printf("------- complex \n");
  libis_cvec_print(n,cx,"x=",'f',digits);
  libis_cvec_print(n,cF,"F=",'f',digits);
  libis_icvec_print(n,cF0,cF1,"[F]=",'f',digits);
  libis_cvec_print(n,cFc,"Fc=",'f',3);
  libis_cvec_print(n,cFr,"Fr=",'e',3);
  libis_cmat_print(n,n,cJ,LDJ,"J=",'f',digits);
  libis_icmat_print(n,n,cJ0,LDJ,cJ1,LDJ,"[J]=",'f',digits);
  libis_cmat_print(n,n,cJc,LDJ,"Jc=",'f',3);
  libis_cmat_print(n,n,cJr,LDJ,"Jr=",'e',3);


  // free
  fF=libis_func_del(fF);
  fJ=libis_func_del(fJ);
  rx=libis_rvec_free(n,rx);
  rF=libis_rvec_free(n,rF);
  rF0=libis_rvec_free(n,rF0);
  rF1=libis_rvec_free(n,rF1);
  rJ=libis_rmat_free(LDJ,n,rJ);
  rJ0=libis_rmat_free(LDJ,n,rJ0);
  rJ1=libis_rmat_free(LDJ,n,rJ1);
  cx=libis_cvec_free(n,cx);
  cF=libis_cvec_free(n,cF);
  cF0=libis_cvec_free(n,cF0);
  cF1=libis_cvec_free(n,cF1);
  cJ=libis_cmat_free(LDJ,n,cJ);
  cJ0=libis_cmat_free(LDJ,n,cJ0);
  cJ1=libis_cmat_free(LDJ,n,cJ1);
  libis_cvec_free(n,cFc);
  libis_cvec_free(n,cFr);
  libis_cmat_free(LDJ,n,cJc);
  libis_cmat_free(LDJ,n,cJr);
  libis_func_clear();
  int balance=libis_func_new_del_check_sum();
  printf("check sum: %d\n",balance);
  return balance!=0;
}
