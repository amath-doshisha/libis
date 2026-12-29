/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<isys.h>
#include "../common/options.h"

//////////////////////////////////////////////

#define MATTYPE "dmat"
#define MATNAME_DEFAULT "toeplitz"
#define DATA_SUFFIX ".dat"
#define PROG "matgen"
#define MAX_LENGTH 100000

double ENTRY_DEFAULT[]={1.0, 2.0, 0.0, 1.5};
#define ENTRY_DEFAULT_SIZE ((int)(sizeof ENTRY_DEFAULT / sizeof ENTRY_DEFAULT[0]))
#define ENTRY_DEFAULT_OFFSET 1

static void usage(int status)
{
  printf("Usage: %s [options]\n",PROG);
  printf("  -o fname           The matrix is saved in the file 'fname'.\n");
  printf("  -O                 The matrix is saved in the file whose name is automatically determined.\n");
  printf("  -d dir             The matrix is saved in the directory 'dir'.\n");
  printf("  -n num             Set the size of matrix as num.\n");
  printf("  -size rows cols    Set rectangular matrix dimensions.\n");
  printf("  -toeplitz          Generate Toeplitz matrix.\n");
  printf("  -frank             Generate Frank matrix.\n");
  printf("  -ipjfact           Generate ipjfact matrix.\n");
  printf("  -param num         Set the parameter of matrix as num.\n");
  printf("  -entry n0,n1,..,nN Set the entries of Toeplitz matrix as n0,n1,..,nN.\n");
  printf("  -offset num        Set the offset for the entries of Toeplitz as num.\n");
  printf("  -nv                No verbose mode.\n");
  printf("  -v                 Verbose mode.\n");
  printf("  -vv                More verbose mode.\n");
  printf("  -help              This message.\n");
  printf("\n");
  printf("Examples:\n");
  printf("     # %s -n 10 -entry 1,2,0,1.5 -offset 1 -o toeplitz4.dat\n",PROG);
  printf("     # %s -n 10 -entry 1,2,0,1.5 -offset 1 -O\n",PROG);
  printf("\n");
  exit(status);
}

char *set_filename(char *matname, int m, int n, int offset, int k, double *entry, int param)
{
  int i;
  char *fname=NULL;
  if(libis_char_eq(matname,"toeplitz")){
    fname=libis_char_renew_sprintf(NULL,NULL,"%s{%s|offset=%d|entry=",MATTYPE,matname,offset);
    for(i=0; i<k; i++){
      if(i!=0){ fname=libis_char_renew_sprintf(fname,NULL,"%s,%g",fname,entry[i]); }
      else    { fname=libis_char_renew_sprintf(fname,NULL,"%s%g",fname,entry[i]); }
    }
    fname=libis_char_renew_sprintf(fname,NULL,"%s|size=%04dx%04d}%s",fname,m,n,DATA_SUFFIX);
  }else if(libis_char_eq(matname,"frank")){
    fname=libis_char_renew_sprintf(NULL,NULL,"%s{%s|param=%1d|size=%04dx%04d}%s",MATTYPE,matname,param,m,n,DATA_SUFFIX);
  }else if(libis_char_eq(matname,"ipjfact")){
    fname=libis_char_renew_sprintf(NULL,NULL,"%s{%s|param=%1d|size=%04dx%04d}%s",MATTYPE,matname,param,m,n,DATA_SUFFIX);
  }else{ printf("Error in set_filename()\n"); exit(EXIT_FAILURE); }
  return fname;
}

void begin(char *matname, int m, int n, int k, double *entry, int offset, int param)
{
  int i;
  if(libis_char_eq(matname,"toeplitz")){
    printf("Generating the %d-by-%d Toeplitz matrix with offset=%d, entry={ ",m,n,offset);
    if(entry!=NULL){
      for(i=0; i<k; i++){
	if(i!=0){ printf(", "); }
	printf("%g",entry[i]);
      }
    }
    printf(" }...\n");
  }
  else if(libis_char_eq(matname,"frank"))  { printf("Generating the %d-by-%d Frank matrix with pram=%d...\n",m,n,param); }
  else if(libis_char_eq(matname,"ipjfact")){ printf("Generating the %d-by-%d ipjfact matrix with param=%d...\n",m,n,param); }
  else{ printf("Error in begin()\n"); exit(EXIT_FAILURE); }
}

int main(int argc, char *argv[])
{
  int i,m=0,n=0,k=ENTRY_DEFAULT_SIZE,debug=0,offset=ENTRY_DEFAULT_OFFSET,param=0;
  int autoname=0;
  double *A=NULL;
  double *entry=NULL;
  char dir[MAX_LENGTH+1];
  char *fname=NULL,*matname=NULL;

  // init
  fname=libis_char_new("",NULL);
  matname=libis_char_new(MATNAME_DEFAULT,NULL);
  LIBIS_FORMAT(dir,"%s","");
  entry=libis_dvec_allocate(ENTRY_DEFAULT_SIZE);
  libis_dvec_set_dvec(ENTRY_DEFAULT_SIZE,entry,ENTRY_DEFAULT);

  // options
  i=1;
  while(i<argc){
    if     (cli_help(argv[i]))              { usage(EXIT_SUCCESS); }
    else if(STR_EQ(argv[i],"-nv"))                { debug=0; }
    else if(STR_EQ(argv[i],"-v"))                 { debug=1; }
    else if(STR_EQ(argv[i],"-vv"))                { debug=2; }
    else if(STR_EQ(argv[i],"-n") && i+1<argc)     { ++i; n=cli_integer("-n",argv[i],1,INT_MAX); m=n; }
    else if(STR_EQ(argv[i],"-size") && i+2<argc)  { ++i; m=cli_integer("-size",argv[i],1,INT_MAX); ++i; n=cli_integer("-size",argv[i],1,INT_MAX); }
    else if(STR_EQ(argv[i],"-o") && i+1<argc)     { ++i; fname=libis_char_renew(fname,argv[i],NULL); }
    else if(STR_EQ(argv[i],"-O"))                 { autoname=1; }
    else if(STR_EQ(argv[i],"-d") && i+1<argc)     { ++i; size_t len=strlen(argv[i]); LIBIS_FORMAT(dir,"%s%s",argv[i],len && argv[i][len-1]!='/'?"/":""); }
    else if(STR_EQ(argv[i],"-toeplitz"))          { matname=libis_char_renew(matname,"toeplitz",NULL); }
    else if(STR_EQ(argv[i],"-frank"))             { matname=libis_char_renew(matname,"frank",NULL); }
    else if(STR_EQ(argv[i],"-ipjfact"))           { matname=libis_char_renew(matname,"ipjfact",NULL); }
    else if(STR_EQ(argv[i],"-entry") && i+1<argc){
      char *p=argv[++i],*end;
      size_t count=1;
      for(char *q=p;*q;q++) if(*q==',') count++;
      if(count>INT_MAX) usage(EXIT_FAILURE);
      entry=libis_dvec_free(entry);
      entry=libis_dvec_allocate((int)count);
      for(k=0;k<(int)count;k++){
        entry[k]=strtod(p,&end);
        if(end==p || !isfinite(entry[k]) || (*end && *end!=',')) usage(EXIT_FAILURE);
        p=(*end==',') ? end+1 : end;
      }
    }
    else if(STR_EQ(argv[i],"-offset") && i+1<argc){ ++i; offset=cli_integer("-offset",argv[i],INT_MIN,INT_MAX); }
    else if(STR_EQ(argv[i],"-param") && i+1<argc) { ++i; param=cli_integer("-param",argv[i],INT_MIN,INT_MAX); }
    else                                          { usage(EXIT_FAILURE); }
    i++;
  }

  // check
  if(m>0 && n>INT_MAX/m){ fprintf(stderr,"Matrix dimensions exceed the index range.\n"); return EXIT_FAILURE; }
  if(offset<-(INT_MAX-k) || k<=0 || m<=0 || n<=0 || entry==NULL){ begin(matname,m,n,k,entry,offset,param); libis_print_red(); printf("Error!\n\n"); libis_print_reset(); usage(EXIT_FAILURE); }
  if(debug>0){ begin(matname,m,n,k,entry,offset,param); }

  // autoname
  if(autoname){ libis_char_del(fname); fname=set_filename(matname,m,n,offset,k,entry,param); }

  // generator
  A=libis_dmat_allocate(m,n);
  if     (libis_char_eq(matname,"toeplitz")){ libis_dmat_toeplitz(m,n,A,m,k,entry,offset); }
  else if(libis_char_eq(matname,"frank"))   { libis_dmat_frank(m,n,A,m,param); }
  else if(libis_char_eq(matname,"ipjfact")) { libis_dmat_ipjfact(m,n,A,m,param); }
  else{ printf("Error!\n"); exit(EXIT_FAILURE); }

  // show
  if(debug>1 || strlen(fname)<=0){ libis_dmat_print(m,n,A,m,"A=",'f',2); }

  // save
  if(strlen(fname)>0){
    libis_dmat_bin_save(m,n,A,m,"%s%s",dir,fname);
    if(debug>0){ printf("Saved in %s%s\n",dir,fname); }
  }

  // done
  A=libis_dmat_free(A);
  entry=libis_dvec_free(entry);
  fname=libis_char_del(fname);
  matname=libis_char_del(matname);
  return 0;
}

//EOF
