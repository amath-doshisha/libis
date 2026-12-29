/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<isys.h>
#include "../common/options.h"

#define PROG "mattrans"
#define BASENAME_APPEND "_T"
#define BIN_SUFFIX "dat"

enum { NOTYPE=-1, DVEC=0, ZVEC, RVEC, CVEC, DMAT, ZMAT, RMAT, CMAT };
char *type_name[]={ "dvec", "zvec", "rvec", "cvec", "dmat", "zmat", "rmat", "cmat" };

static void usage(int status)
{
  printf("Usage: %s input.dat [options]\n",PROG);
  printf("  -o fname           The matrix is saved in the file 'fname'.\n");
  printf("  -O                 The matrix is saved in the file whose name is automatically determined.\n");
  printf("  -d dir             Set the directory of output file as 'dir'.\n");
  printf("  -f num             Set output format as 'f' with num digits.\n");
  printf("  -e num             Set output format as 'e' with num digits.\n");
  printf("  -nv                No verbose mode.\n");
  printf("  -v                 Verbose mode.\n");
  printf("  -help              This message.\n");
  printf("\n");
  printf("Examples:\n");
  printf("     # %s input.dat\n",PROG);
  printf("\n");
  exit(status);
}

int main(int argc, char *argv[])
{
  strings *path=NULL;
  char *in_fname=NULL,*out_fname=NULL,*out_dir=NULL;
  char format[]="f";
  int m=0,n=0,debug=0,i;
  int loaded=0,autoname=0,type=NOTYPE,digits=2;
  double *dA=NULL,*dB=NULL;
  dcomplex *zA=NULL,*zB=NULL;
  rmulti **rA=NULL,**rB=NULL;
  cmulti **cA=NULL,**cB=NULL;

  // init
  in_fname=libis_char_new("",NULL);
  out_fname=libis_char_new("",NULL);
  out_dir=libis_char_new("",NULL);

  // options
  i=1;
  while(i<argc){
    if     (cli_help(argv[i]))              { usage(EXIT_SUCCESS); }
    else if(STR_EQ(argv[i],"-o") && i+1<argc)     { ++i; out_fname=libis_char_renew(out_fname,argv[i],NULL); }
    else if(STR_EQ(argv[i],"-O"))                 { autoname=1; }
    else if(STR_EQ(argv[i],"-d") && i+1<argc)     { ++i; out_dir=libis_char_renew(out_dir,argv[i],NULL); if(out_dir && *out_dir && out_dir[strlen(out_dir)-1]!='/'){ out_dir=libis_char_cat(out_dir,"/"); } }
    else if(STR_EQ(argv[i],"-f") && i+1<argc)     { LIBIS_FORMAT(format,"%s","f"); ++i; digits=cli_integer("-f",argv[i],0,INT_MAX); }
    else if(STR_EQ(argv[i],"-e") && i+1<argc)     { LIBIS_FORMAT(format,"%s","e"); ++i; digits=cli_integer("-e",argv[i],0,INT_MAX); }
    else if(STR_EQ(argv[i],"-nv"))                { debug=0; }
    else if(STR_EQ(argv[i],"-v"))                 { debug=1; }
    else if(STR_EQ(argv[i],"-vv"))                { debug=2; }
    else if(STR_EQ_N(argv[i],"-",1))              { usage(EXIT_FAILURE); }
    else if(strlen(in_fname)<=0)                  { in_fname=libis_char_renew(in_fname,argv[i],NULL); }
    else                                          { usage(EXIT_FAILURE); }
    i++;
  }

  // check
  if(strlen(in_fname)<=0){ usage(EXIT_FAILURE); }

  // autoname
  if(autoname){
    path=libis_strings_split_path(in_fname,NULL);
    if(strlen(out_dir)<=0 && strlen(path->str[0])>0){
      out_dir=libis_char_renew(out_dir,path->str[0],NULL);
      out_dir=libis_char_cat(out_dir,"/");
    }
    out_fname=libis_char_renew(out_fname,path->str[1],NULL);
    if(!STR_EQ(path->str[2],BIN_SUFFIX) && strlen(path->str[2])>0){
      out_fname=libis_char_cat(out_fname,".");
      out_fname=libis_char_cat(out_fname,path->str[2]);
    }
    out_fname=libis_char_cat(out_fname,BASENAME_APPEND);
    out_fname=libis_char_cat(out_fname,".");
    out_fname=libis_char_cat(out_fname,BIN_SUFFIX);
    path=libis_strings_del(path);
  }

  // load
  if(!loaded){ dA=libis_dmat_bin_load(&m,&n,"%s",in_fname); } if(dA!=NULL){ type=DMAT; loaded=1; }
  if(!loaded){ zA=libis_zmat_bin_load(&m,&n,"%s",in_fname); } if(zA!=NULL){ type=ZMAT; loaded=1; }
  if(!loaded){ rA=libis_rmat_bin_load(&m,&n,"%s",in_fname); } if(rA!=NULL){ type=RMAT; loaded=1; }
  if(!loaded){ cA=libis_cmat_bin_load(&m,&n,"%s",in_fname); } if(cA!=NULL){ type=CMAT; loaded=1; }
  if(!loaded){ printf("Error! The input file '%s' can NOT be opened, or is NOT supported type.\n\n",in_fname); usage(EXIT_FAILURE); }

  // transpose
  if(dA!=NULL){ dB=libis_dmat_allocate(n,m); libis_dmat_copy_t(m,n,dB,n,dA,m); }
  if(zA!=NULL){ zB=libis_zmat_allocate(n,m); libis_zmat_copy_t(m,n,zB,n,zA,m); }
  if(rA!=NULL){ rB=libis_rmat_allocate(n,m); libis_rmat_clone_t(m,n,rB,n,rA,m); }
  if(cA!=NULL){ cB=libis_cmat_allocate(n,m); libis_cmat_clone_t(m,n,cB,n,cA,m); }

  // show
  if(strlen(out_fname)<=0 || debug>0){
    printf("Input_File: %s\n",in_fname);
    printf("Input_Type: %s\n",type_name[type]);
    if(DMAT<=type && type<=CMAT){ printf("Input_Size: %d-by-%d\n",m,n); }
  }
  if(strlen(out_fname)<=0 || debug>1){
    printf("Input_Matrix:\n");
    if(dA!=NULL){ libis_dmat_print(m,n,dA,m,NULL,format[0],digits); }
    if(zA!=NULL){ libis_zmat_print(m,n,zA,m,NULL,format[0],digits); }
    if(rA!=NULL){ libis_rmat_print(m,n,rA,m,NULL,format[0],digits); }
    if(cA!=NULL){ libis_cmat_print(m,n,cA,m,NULL,format[0],digits); }
  }
  if(strlen(out_fname)<=0 || debug>0){
    printf("Output_Type: %s\n",type_name[type]);
    if(DMAT<=type && type<=CMAT){ printf("Output_Size: %d-by-%d\n",n,m); }
  }
  if(strlen(out_fname)<=0 || debug>1){
    printf("Output_Matrix:\n");
    if(dB!=NULL){ libis_dmat_print(n,m,dB,n,NULL,format[0],digits); }
    if(zB!=NULL){ libis_zmat_print(n,m,zB,n,NULL,format[0],digits); }
    if(rB!=NULL){ libis_rmat_print(n,m,rB,n,NULL,format[0],digits); }
    if(cB!=NULL){ libis_cmat_print(n,m,cB,n,NULL,format[0],digits); }
  }

  // save
  if(strlen(out_fname)>0){
    if(dA!=NULL){ libis_dmat_bin_save(n,m,dB,n,"%s%s",out_dir,out_fname); }
    if(zA!=NULL){ libis_zmat_bin_save(n,m,zB,n,"%s%s",out_dir,out_fname); }
    if(rA!=NULL){ libis_rmat_bin_save(n,m,rB,n,"%s%s",out_dir,out_fname); }
    if(cA!=NULL){ libis_cmat_bin_save(n,m,cB,n,"%s%s",out_dir,out_fname); }
    if(debug>0){ printf("Output_File: %s%s\n",out_dir,out_fname); }
  }

  // done
  in_fname=libis_char_del(in_fname);
  out_fname=libis_char_del(out_fname);
  out_dir=libis_char_del(out_dir);
  dA=libis_dmat_free(dA);
  zA=libis_zmat_free(zA);
  rA=libis_rmat_free(m,n,rA);
  cA=libis_cmat_free(m,n,cA);
  dB=libis_dmat_free(dB);
  zB=libis_zmat_free(zB);
  rB=libis_rmat_free(n,m,rB);
  cB=libis_cmat_free(n,m,cB);
  return 0;
}
