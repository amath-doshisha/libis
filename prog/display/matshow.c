/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<isys.h>
#include "../common/options.h"

#define PROG "matshow"
#define MAX_LENGTH 10000
#define BIN_SUFFIX "dat"
#define TXT_SUFFIX "txt"
#define CRN(C,S) { C=libis_char_renew(C,S,NULL); }
#define CCT(C,S) { C=libis_char_cat(C,S); }

enum { NOTYPE=-1, TEXT=0, DVEC, ZVEC, RVEC, CVEC, DMAT, ZMAT, RMAT, CMAT };
char *type_name[]={ "text", "dvec", "zvec", "rvec", "cvec", "dmat", "zmat", "rmat", "cmat" };

static void usage(int status)
{
  printf("Usage: %s input.dat [options]\n",PROG);
  printf("  -f num             Set print format as 'f' with num digits.\n");
  printf("  -e num             Set print format as 'e' with num digits.\n");
  printf("  -o-t               Set save mode as text.\n");
  printf("  -cplane            Set save mode as text and complex plane.\n");
  printf("  -o-d               Set save mode as double.\n");
  printf("  -o-z               Set save mode as double complex.\n");
  printf("  -o-r               Set save mode as multiple real.\n");
  printf("  -o-c               Set save mode as multiple complex.\n");
  printf("  -o fname           The matrix is saved in the file 'fname'.\n");
  printf("  -O                 The matrix is saved in the file whose name is automatically determined.\n");
  printf("  -d dir             Set the directory of output file as 'dir'.\n");
  printf("  -prec num          Set the precision used in output mode.\n");
  printf("  -nv                Set no verbose mode.\n");
  printf("  -v                 Set verbose mode, level 1.\n");
  printf("  -vv                Set verbose mode, level 2.\n");
  printf("  -vvv               Set verbose mode, leval 3.\n");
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
  char *fname_in=NULL,*fname_out=NULL,*dir_out=NULL;
  char format[]="f",mode='t',buf[MAX_LENGTH];
  int m=0,n=0,debug=2,i,prec=53;
  int loaded=0,autoname=0,type_in=NOTYPE,type_out=TEXT,digits=7;
  int cplane=0;
  double *dx=NULL,*dA=NULL;
  dcomplex *zx=NULL,*zA=NULL;
  rmulti **rx=NULL,**rA=NULL;
  cmulti **cx=NULL,**cA=NULL;

  // init
  fname_in=libis_char_new("",NULL);
  fname_out=libis_char_new("",NULL);
  dir_out=libis_char_new("",NULL);

  // options
  i=1;
  while(i<argc){
    if     (cli_help(argv[i]))              { usage(EXIT_SUCCESS); }
    else if(STR_EQ(argv[i],"-nv"))                { debug=0; }
    else if(STR_EQ(argv[i],"-v"))                 { debug=1; }
    else if(STR_EQ(argv[i],"-vv"))                { debug=2; }
    else if(STR_EQ(argv[i],"-vvv"))               { debug=3; }
    else if(STR_EQ(argv[i],"-v0"))                { debug=-1; }
    else if(STR_EQ(argv[i],"-o") && i+1<argc)     { ++i; fname_out=libis_char_renew(fname_out,argv[i],NULL); }
    else if(STR_EQ(argv[i],"-o-t") || STR_EQ(argv[i],"-o-txt"))     { mode='t'; }
    else if(STR_EQ(argv[i],"-o-d") || STR_EQ(argv[i],"-o-double"))  { mode='d'; }
    else if(STR_EQ(argv[i],"-o-z") || STR_EQ(argv[i],"-o-dcomplex")){ mode='z'; }
    else if(STR_EQ(argv[i],"-o-r") || STR_EQ(argv[i],"-o-real"))    { mode='r'; }
    else if(STR_EQ(argv[i],"-o-c") || STR_EQ(argv[i],"-o-complex")) { mode='c'; }
    else if(STR_EQ(argv[i],"-O"))                 { autoname=1; }
    else if(STR_EQ(argv[i],"-d") && i+1<argc)     { ++i; dir_out=libis_char_renew(dir_out,argv[i],NULL); if(dir_out && *dir_out && dir_out[strlen(dir_out)-1]!='/'){ dir_out=libis_char_cat(dir_out,"/"); } }
    else if(STR_EQ(argv[i],"-f") && i+1<argc)     { LIBIS_FORMAT(format,"%s","f"); ++i; digits=cli_integer("-f",argv[i],0,INT_MAX); }
    else if(STR_EQ(argv[i],"-e") && i+1<argc)     { LIBIS_FORMAT(format,"%s","e"); ++i; digits=cli_integer("-e",argv[i],0,INT_MAX); }
    else if(STR_EQ(argv[i],"-prec") && i+1<argc)  { LIBIS_FORMAT(format,"%s","e"); ++i; prec=cli_integer("-prec",argv[i],2,INT_MAX/2); }
    else if(STR_EQ(argv[i],"-cplane"))            { cplane=1; }
    else if(STR_EQ_N(argv[i],"-",1))              { usage(EXIT_FAILURE); }
    else if(strlen(fname_in)<=0)                  { fname_in=libis_char_renew(fname_in,argv[i],NULL); }
    else                                          { usage(EXIT_FAILURE); }
    i++;
  }

  // load input file
  if(strlen(fname_in)<=0){ usage(EXIT_FAILURE); }
  if(!loaded){ dx=libis_dvec_bin_load(&n,"%s",fname_in); } if(dx!=NULL){ type_in=DVEC; loaded=1; }
  if(!loaded){ zx=libis_zvec_bin_load(&n,"%s",fname_in); } if(zx!=NULL){ type_in=ZVEC; loaded=1; }
  if(!loaded){ rx=libis_rvec_bin_load(&n,"%s",fname_in); } if(rx!=NULL){ type_in=RVEC; loaded=1; }
  if(!loaded){ cx=libis_cvec_bin_load(&n,"%s",fname_in); } if(cx!=NULL){ type_in=CVEC; loaded=1; }
  if(!loaded){ dA=libis_dmat_bin_load(&m,&n,"%s",fname_in); } if(dA!=NULL){ type_in=DMAT; loaded=1; }
  if(!loaded){ zA=libis_zmat_bin_load(&m,&n,"%s",fname_in); } if(zA!=NULL){ type_in=ZMAT; loaded=1; }
  if(!loaded){ rA=libis_rmat_bin_load(&m,&n,"%s",fname_in); } if(rA!=NULL){ type_in=RMAT; loaded=1; }
  if(!loaded){ cA=libis_cmat_bin_load(&m,&n,"%s",fname_in); } if(cA!=NULL){ type_in=CMAT; loaded=1; }
  if(!loaded){ printf("Error! The input file '%s%s' can NOT be opened, or is NOT supported type.\n\n",dir_out,fname_in); usage(EXIT_FAILURE); }
  if(debug>=1){
    printf("Input_File: %s\n",fname_in);
    printf("Input_Type: %s\n",type_name[type_in]);
    if(DVEC<=type_in && type_in<=CVEC){ printf("Input_Size: %d\n",n); }
    if(DMAT<=type_in && type_in<=CMAT){ printf("Input_Size: %d-by-%d\n",m,n); }
    if(type_in==DVEC || type_in==ZVEC || type_in==DMAT || type_in==ZMAT){ printf("Input_Precision: double\n"); }
    else if(type_in==RVEC){ printf("Input_Precision_Max: %d\n",libis_rvec_get_prec_max(n,rx)); }
    else if(type_in==CVEC){ printf("Input_Precision_Max: %d\n",libis_cvec_get_prec_max(n,cx)); }
    else if(type_in==RMAT){ printf("Input_Precision_Max: %d\n",libis_rmat_get_prec_max(m,n,rA,m)); }
    else if(type_in==CMAT){ printf("Input_Precision_Max: %d\n",libis_cmat_get_prec_max(m,n,cA,m)); }
  }
  if(debug>=2){
    if(DVEC<=type_in && type_in<=CVEC){ printf("Input_Vector:\n"); }
    if(DMAT<=type_in && type_in<=CMAT){ printf("Input_Matrix:\n"); }
    if(dx!=NULL){ libis_dvec_print(n,dx,NULL,format[0],digits); }
    if(zx!=NULL){ libis_zvec_print(n,zx,NULL,format[0],digits); }
    if(rx!=NULL){ libis_rvec_print(n,rx,NULL,format[0],digits); }
    if(cx!=NULL){ libis_cvec_print(n,cx,NULL,format[0],digits); }
    if(dA!=NULL){ libis_dmat_print(m,n,dA,m,NULL,format[0],digits); }
    if(zA!=NULL){ libis_zmat_print(m,n,zA,m,NULL,format[0],digits); }
    if(rA!=NULL){ libis_rmat_print(m,n,rA,m,NULL,format[0],digits); }
    if(cA!=NULL){ libis_cmat_print(m,n,cA,m,NULL,format[0],digits); }
  }
  if(debug==-1){
    if(dx!=NULL){ libis_dvec_print(n,dx,NULL,format[0],digits); }
    if(zx!=NULL){ libis_zvec_print(n,zx,NULL,format[0],digits); }
    if(rx!=NULL){ libis_rvec_print(n,rx,NULL,format[0],digits); }
    if(cx!=NULL){ libis_cvec_print(n,cx,NULL,format[0],digits); }
    if(dA!=NULL){ libis_dmat_print(m,n,dA,m,NULL,format[0],digits); }
    if(zA!=NULL){ libis_zmat_print(m,n,zA,m,NULL,format[0],digits); }
    if(rA!=NULL){ libis_rmat_print(m,n,rA,m,NULL,format[0],digits); }
    if(cA!=NULL){ libis_cmat_print(m,n,cA,m,NULL,format[0],digits); }
  }

  // output type
  if     (mode=='t')                                  { type_out=TEXT; }
  else if(mode=='d' && DVEC<=type_in && type_in<=CVEC){ type_out=DVEC; }
  else if(mode=='d' && DMAT<=type_in && type_in<=CMAT){ type_out=DMAT; }
  else if(mode=='z' && DVEC<=type_in && type_in<=CVEC){ type_out=ZVEC; }
  else if(mode=='z' && DMAT<=type_in && type_in<=CMAT){ type_out=ZMAT; }
  else if(mode=='r' && DVEC<=type_in && type_in<=CVEC){ type_out=RVEC; }
  else if(mode=='r' && DMAT<=type_in && type_in<=CMAT){ type_out=RMAT; }
  else if(mode=='c' && DVEC<=type_in && type_in<=CVEC){ type_out=CVEC; }
  else if(mode=='c' && DMAT<=type_in && type_in<=CMAT){ type_out=CMAT; }
  else                                                { usage(EXIT_FAILURE); }
  if(debug>=1){
    printf("Output_Type: %s\n",type_name[type_out]);
    printf("Output_Precision: %d\n",prec);
  }

  // generate output filename
  if(autoname){
    path=libis_strings_split_path(fname_in,BIN_SUFFIX);
    if(strlen(dir_out)<=0 && strlen(path->str[0])>0){ CRN(dir_out,path->str[0]); CCT(dir_out,"/"); }
    CRN(fname_out,"");
    if(type_out==TEXT){
      LIBIS_FORMAT(buf,"%s_%s.%s",path->str[1],type_name[type_out],TXT_SUFFIX); CCT(fname_out,buf);
    }else if(DVEC==type_out || ZVEC==type_out || DMAT==type_out || ZMAT==type_out){
      LIBIS_FORMAT(buf,"%s_%s.%s",path->str[1],type_name[type_out],BIN_SUFFIX); CCT(fname_out,buf);
    }else if(RVEC==type_out || CVEC==type_out || RMAT==type_out || CMAT==type_out){
      LIBIS_FORMAT(buf,"%s_%s{%dbits}.%s",path->str[1],type_name[type_out],prec,BIN_SUFFIX); CCT(fname_out,buf);
    }
    path=libis_strings_del(path);
  }

  // save
  if(strlen(fname_out)>0){
    if(type_out==TEXT){
      if(dx!=NULL){ libis_dvec_save(n,dx,0,"%s%s",dir_out,fname_out); }
      if(zx!=NULL){ libis_zvec_save(n,zx,0,"%s%s",dir_out,fname_out); }
      if(rx!=NULL){ libis_rvec_save(n,rx,0,(int)(prec*0.6),"%s%s",dir_out,fname_out); }
      if(cx!=NULL && !cplane){ libis_cvec_save(n,cx,0,(int)(prec*0.6),"%s%s",dir_out,fname_out); }
      if(cx!=NULL &&  cplane){ libis_cvec_save_cplane(n,cx,(int)(prec*0.6),"%s%s",dir_out,fname_out); }
      if(dA!=NULL){ libis_dmat_save(m,n,dA,m,"%s%s",dir_out,fname_out); }
      if(zA!=NULL){ libis_zmat_save(m,n,zA,m,"%s%s",dir_out,fname_out); }
      if(rA!=NULL){ libis_rmat_save(m,n,rA,m,(int)(prec*0.6),"%s%s",dir_out,fname_out); }
      if(cA!=NULL){ libis_cmat_save(m,n,cA,m,(int)(prec*0.6),"%s%s",dir_out,fname_out); }
    }
    else if(type_out==DMAT && type_in==DMAT){                                                              libis_dmat_bin_save(m,n,dA,m,"%s%s",dir_out,fname_out); }
    else if(type_out==DMAT && type_in==ZMAT){ dA=libis_dmat_allocate(m,n);           libis_dmat_real_zmat(m,n,dA,m,zA,m);   libis_dmat_bin_save(m,n,dA,m,"%s%s",dir_out,fname_out); dA=libis_dmat_free(dA); }
    else if(type_out==DMAT && type_in==RMAT){ dA=libis_dmat_allocate(m,n);           libis_rmat_get_d(m,n,dA,m,rA,m);  libis_dmat_bin_save(m,n,dA,m,"%s%s",dir_out,fname_out); dA=libis_dmat_free(dA); }
    else if(type_out==DMAT && type_in==CMAT){ dA=libis_dmat_allocate(m,n);           libis_cmat_get_d(m,n,dA,m,cA,m);  libis_dmat_bin_save(m,n,dA,m,"%s%s",dir_out,fname_out); dA=libis_dmat_free(dA); }
    else if(type_out==ZMAT && type_in==DMAT){ zA=libis_zmat_allocate(m,n);           libis_zmat_copy_dmat(m,n,zA,m,dA,m); libis_zmat_bin_save(m,n,zA,m,"%s%s",dir_out,fname_out); zA=libis_zmat_free(zA); }
    else if(type_out==ZMAT && type_in==ZMAT){                                                              libis_zmat_bin_save(m,n,zA,m,"%s%s",dir_out,fname_out); }
    else if(type_out==ZMAT && type_in==RMAT){ zA=libis_zmat_allocate(m,n);           libis_rmat_get_z(m,n,zA,m,rA,m);  libis_zmat_bin_save(m,n,zA,m,"%s%s",dir_out,fname_out); zA=libis_zmat_free(zA); }
    else if(type_out==ZMAT && type_in==CMAT){ zA=libis_zmat_allocate(m,n);           libis_cmat_get_z(m,n,zA,m,cA,m);  libis_zmat_bin_save(m,n,zA,m,"%s%s",dir_out,fname_out); zA=libis_zmat_free(zA); }
    else if(type_out==RMAT && type_in==DMAT){ rA=libis_rmat_allocate_prec(m,n,prec); libis_rmat_set_d(m,n,rA,m,dA,m);  libis_rmat_bin_save(m,n,rA,m,"%s%s",dir_out,fname_out); rA=libis_rmat_free(m,n,rA); }
    else if(type_out==RMAT && type_in==ZMAT){ rA=libis_rmat_allocate_prec(m,n,prec); libis_rmat_set_z(m,n,rA,m,zA,m);  libis_rmat_bin_save(m,n,rA,m,"%s%s",dir_out,fname_out); rA=libis_rmat_free(m,n,rA); }
    else if(type_out==RMAT && type_in==RMAT){                                  libis_rmat_round(m,n,rA,m,prec);  libis_rmat_bin_save(m,n,rA,m,"%s%s",dir_out,fname_out); }
    else if(type_out==RMAT && type_in==CMAT){ rA=libis_rmat_allocate_prec(m,n,prec); libis_rmat_real_cmat(m,n,rA,m,cA,m);   libis_rmat_bin_save(m,n,rA,m,"%s%s",dir_out,fname_out); rA=libis_rmat_free(m,n,rA); }
    else if(type_out==CMAT && type_in==DMAT){ cA=libis_cmat_allocate_prec(m,n,prec); libis_cmat_set_d(m,n,cA,m,dA,m);  libis_cmat_bin_save(m,n,cA,m,"%s%s",dir_out,fname_out); cA=libis_cmat_free(m,n,cA); }
    else if(type_out==CMAT && type_in==ZMAT){ cA=libis_cmat_allocate_prec(m,n,prec); libis_cmat_set_z(m,n,cA,m,zA,m);  libis_cmat_bin_save(m,n,cA,m,"%s%s",dir_out,fname_out); cA=libis_cmat_free(m,n,cA); }
    else if(type_out==CMAT && type_in==RMAT){ cA=libis_cmat_allocate_prec(m,n,prec); libis_cmat_copy_rmat(m,n,cA,m,rA,m); libis_cmat_bin_save(m,n,cA,m,"%s%s",dir_out,fname_out); cA=libis_cmat_free(m,n,cA); }
    else if(type_out==CMAT && type_in==CMAT){                                  libis_cmat_round(m,n,cA,m,prec);  libis_cmat_bin_save(m,n,cA,m,"%s%s",dir_out,fname_out); }
    else if(type_out==DVEC && type_in==DVEC){                                                              libis_dvec_bin_save(n,dx,"%s%s",dir_out,fname_out); }
    else if(type_out==DVEC && type_in==ZVEC){ dx=libis_dvec_allocate(n);             libis_dvec_real_zvec(n,dx,zx);         libis_dvec_bin_save(n,dx,"%s%s",dir_out,fname_out); dx=libis_dvec_free(dx); }
    else if(type_out==DVEC && type_in==RVEC){ dx=libis_dvec_allocate(n);             libis_rvec_get_dvec(n,dx,rx);        libis_dvec_bin_save(n,dx,"%s%s",dir_out,fname_out); dx=libis_dvec_free(dx); }
    else if(type_out==DVEC && type_in==CVEC){ dx=libis_dvec_allocate(n);             libis_cvec_get_dvec(n,dx,cx);        libis_dvec_bin_save(n,dx,"%s%s",dir_out,fname_out); dx=libis_dvec_free(dx); }
    else if(type_out==ZVEC && type_in==DVEC){ zx=libis_zvec_allocate(n);             libis_zvec_set_dvec(n,zx,dx);       libis_zvec_bin_save(n,zx,"%s%s",dir_out,fname_out); zx=libis_zvec_free(zx); }
    else if(type_out==ZVEC && type_in==ZVEC){                                                              libis_zvec_bin_save(n,zx,"%s%s",dir_out,fname_out); }
    else if(type_out==ZVEC && type_in==RVEC){ zx=libis_zvec_allocate(n);             libis_rvec_get_zvec(n,zx,rx);        libis_zvec_bin_save(n,zx,"%s%s",dir_out,fname_out); zx=libis_zvec_free(zx); }
    else if(type_out==ZVEC && type_in==CVEC){ zx=libis_zvec_allocate(n);             libis_cvec_get_zvec(n,zx,cx);        libis_zvec_bin_save(n,zx,"%s%s",dir_out,fname_out); zx=libis_zvec_free(zx); }
    else if(type_out==RVEC && type_in==DVEC){ rx=libis_rvec_allocate_prec(n,prec);   libis_rvec_set_dvec(n,rx,dx);        libis_rvec_bin_save(n,rx,"%s%s",dir_out,fname_out); rx=libis_rvec_free(n,rx); }
    else if(type_out==RVEC && type_in==ZVEC){ rx=libis_rvec_allocate_prec(n,prec);   libis_rvec_set_zvec(n,rx,zx);        libis_rvec_bin_save(n,rx,"%s%s",dir_out,fname_out); rx=libis_rvec_free(n,rx); }
    else if(type_out==RVEC && type_in==RVEC){                                  libis_rvec_round_rvec(n,rx,prec);      libis_rvec_bin_save(n,rx,"%s%s",dir_out,fname_out); }
    else if(type_out==RVEC && type_in==CVEC){ rx=libis_rvec_allocate_prec(n,prec);   libis_rvec_real_cvec(n,rx,cx);         libis_rvec_bin_save(n,rx,"%s%s",dir_out,fname_out); rx=libis_rvec_free(n,rx); }
    else if(type_out==CVEC && type_in==DVEC){ cx=libis_cvec_allocate_prec(n,prec);   libis_cvec_set_dvec(n,cx,dx);        libis_cvec_bin_save(n,cx,"%s%s",dir_out,fname_out); cx=libis_cvec_free(n,cx); }
    else if(type_out==CVEC && type_in==ZVEC){ cx=libis_cvec_allocate_prec(n,prec);   libis_cvec_set_zvec(n,cx,zx);        libis_cvec_bin_save(n,cx,"%s%s",dir_out,fname_out); cx=libis_cvec_free(n,cx); }
    else if(type_out==CVEC && type_in==RVEC){ cx=libis_cvec_allocate_prec(n,prec);   libis_cvec_set_rvec(n,cx,rx);       libis_cvec_bin_save(n,cx,"%s%s",dir_out,fname_out); cx=libis_cvec_free(n,cx); }
    else if(type_out==CVEC && type_in==CVEC){                                  libis_cvec_round_cvec(n,cx,prec);      libis_cvec_bin_save(n,cx,"%s%s",dir_out,fname_out); }
    else{ ERROR_AT; exit(EXIT_FAILURE); }
  }

  if(debug>=1){
    if(strlen(fname_out)>0){ printf("Output_File: %s%s\n",dir_out,fname_out);  }
    else                   { printf("Output_File: NULL\n"); }
  }
  // done
  fname_in=libis_char_del(fname_in);
  fname_out=libis_char_del(fname_out);
  dir_out=libis_char_del(dir_out);
  dx=libis_dvec_free(dx);
  zx=libis_zvec_free(zx);
  rx=libis_rvec_free(n,rx);
  cx=libis_cvec_free(n,cx);
  dA=libis_dmat_free(dA);
  zA=libis_zmat_free(zA);
  rA=libis_rmat_free(m,n,rA);
  cA=libis_cmat_free(m,n,cA);
  return 0;
}
