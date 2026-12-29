/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include<isys.h>
#include "../common/options.h"

#define PROG_NAME "solve_newton"
#define DEFAULT_EQS "{x-sin(3/2*(x+y)), y-cos(3/2*(x+y))}"

#define RMA(A,M,N,P){ A=libis_rmat_allocate_prec(M,N,P); }
#define RMF(A,M,N) { A=libis_rmat_free(M,N,A); }
#define RVA(X,N,P) { X=libis_rvec_allocate_prec(N,P); }
#define RVF(X,N)   { X=libis_rvec_free(N,X); }
#define RA(X,P)    { X=libis_rallocate_prec(P); }
#define RF(X)      { X=rfree(X); }

static void usage(int status)
{
  printf("\n");
  printf(" Usage: %s [options]\n",PROG_NAME);
  printf("\n");
  printf("   -eqs str    Set the equations as str.\n");
  printf("   -f num      Set the print format as 'f' with num digits.\n");
  printf("   -e num      Set the print format as 'e' with num digits.\n");
  printf("   -prec num   Set the precision in computing as num.\n");
  printf("   -kprec num  Set the precision in error bound computing as num.\n");
  printf("   -n num      Set the max of steps as num.\n");
  printf("   -o-x fname  Save the solution to fname.\n");
  printf("   -o-e fname  Save the error bound to fname.\n");
  printf("   -nv         Silent mode.\n");
  printf("   -v          Verbose mode, level=1.\n");
  printf("   -vv         Verbose mode, level=2.\n");
  printf("\n");
  exit(status);
}

int main(int argc, char *argv[])
{
  int debug=1,i,m,step_max=-1,prec=53,kprec=-1,digits=15,info;
  func_t *fF=NULL;
  rmulti **x=NULL,**e=NULL;
  char *eqs=NULL,*out_x=NULL,*out_e=NULL,format[]="f";

  // init
  out_x=libis_char_new(""," \t\n");
  out_e=libis_char_new(""," \t\n");
  eqs=libis_char_new(DEFAULT_EQS," \t\n");

  // option
  i=1;
  while(i<argc){
    if     (cli_help(argv[i]))            { usage(EXIT_SUCCESS); }
    else if(STR_EQ(argv[i],"-nv"))               { debug=0; }
    else if(STR_EQ(argv[i],"-v"))                { debug=1; }
    else if(STR_EQ(argv[i],"-vv"))               { debug=2; }
    else if(i+1<argc && STR_EQ(argv[i],"-n"))    { step_max=cli_integer("-n",argv[++i],1,INT_MAX); }
    else if(i+1<argc && STR_EQ(argv[i],"-f"))    { digits=cli_integer("-f",argv[++i],0,INT_MAX); format[0]='f'; }
    else if(i+1<argc && STR_EQ(argv[i],"-e"))    { digits=cli_integer("-e",argv[++i],0,INT_MAX); format[0]='e'; }
    else if(i+1<argc && STR_EQ(argv[i],"-prec")) { prec=cli_integer("-prec",argv[++i],2,INT_MAX/2); }
    else if(i+1<argc && STR_EQ(argv[i],"-kprec")){ kprec=cli_integer("-kprec",argv[++i],2,INT_MAX/2); }
    else if(i+1<argc && STR_EQ(argv[i],"-eqs"))  { eqs=libis_char_renew(eqs,argv[++i]," \t\n"); }
    else if(i+1<argc && STR_EQ(argv[i],"-o-x"))  { out_x=libis_char_renew(out_x,argv[++i]," \t\n"); }
    else if(i+1<argc && STR_EQ(argv[i],"-o-e"))  { out_e=libis_char_renew(out_e,argv[++i]," \t\n"); }
    else{ usage(EXIT_FAILURE); }
    i++;
  }

  // init
  if(kprec<=0){ if(prec<64){ kprec=128; }else{ kprec=2*prec; } }
  libis_func_eval(libis_func_script("begin(x,y,z,w,v,u)"));
  fF=libis_func_eval(libis_func_script(eqs));
  m=libis_func_asize(fF);
  if(m<1 || m>6){
    fprintf(stderr,"Expected 1 to 6 equations for x,y,z,w,v,u.\n");
    libis_func_del(fF);
    libis_func_clear();
    libis_char_del(eqs); libis_char_del(out_x); libis_char_del(out_e);
    return EXIT_FAILURE;
  }
  RVA(x,m,prec);
  RVA(e,m,kprec);
  // Preserve the original (1, 0.5) and initialize additional variables to 1.
  libis_rvec_set_ones(m,x);
  if(m>1) libis_rset_d(x[1],0.5);

  // message
  if(debug>=1){
    printf("Equations: "); libis_func_print(fF); printf("\n");
    printf("Eequsiots_Dimension: %d\n",m);
    printf("Newton_Precision: %d\n",prec);
    if(step_max<0){
      printf("Newton_Steps_Max: infinite_loop\n");
    }else{
      printf("Newton_Steps_Max: %d\n",step_max);
    }
    libis_rvec_print(m,x,"Initial_Vector:",format[0],digits);
    printf("Error_Estimate_Precision: %d\n",kprec);
  }

  // solve
  libis_rsolve_newton(m,x,fF,step_max,debug-1);

  // message
  if(debug>=1 || strlen(out_x)<=0){
    libis_rvec_print(m,x,"Solution:",format[0],digits);
  }
  
  // error
  info=libis_rsolve_krawczyk(m,e,x,fF,debug-1);

  // message
  if(debug>=1){
    printf("Error_Estimate_Result: ");
    if(info){ libis_print_red(); printf("failed"); }  else{ libis_print_green(); printf("succeeded"); }
    libis_print_reset();
    printf("\n");
    libis_rvec_print(m,e,"Error_Bound:",'e',3);
  }

  // save
  if(debug>=1){
    printf("Output_Solution: %s\n",(strlen(out_x)<=0?"null":out_x));
    printf("Output_Error_Bound: %s\n",(strlen(out_e)<=0?"null":out_e));
  }
  if(strlen(out_x)>0){
    libis_rvec_bin_save(m,x,"%s",out_x);
    printf("Solution is saved as '%s'\n",out_x);
  }
  if(strlen(out_e)>0){
    libis_rvec_bin_save(m,e,"%s",out_e);
    printf("Error bounds is saved as '%s'\n",out_e);
  }


  // done
  libis_char_del(out_x); libis_char_del(out_e);
  eqs=libis_char_del(eqs);
  fF=libis_func_del(fF);
  libis_func_clear();
  RVF(x,m); RVF(e,m);
  return 0;
}

//EOF
