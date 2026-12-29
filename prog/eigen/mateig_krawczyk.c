/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<isys.h>
#include "../common/options.h"
#include <time.h>


#define PROG             "mateig_krawczyk"
#define BIN_SUFFIX       "dat"
#define TXT_SUFFIX       "txt"
#define DEFAULT_PREC     128

#define RMA(A,M,N) { A=libis_rmat_allocate(M,N); }
#define RMF(A,M,N) { A=libis_rmat_free(M,N,A); }
#define RVA(X,N)   { X=libis_rvec_allocate(N); }
#define RVF(X,N)   { X=libis_rvec_free(N,X); }
#define RA(X)      { X=libis_rallocate(); }
#define RF(X)      { X=rfree(X); }
#define CMA(A,M,N) { A=libis_cmat_allocate(M,N); }
#define CMF(A,M,N) { A=libis_cmat_free(M,N,A); }
#define CMR(M,N,A,LDA,B) { libis_cmat_round((M),(N),(A),(LDA),(B)); }
#define CVA(X,N)   { X=libis_cvec_allocate(N); }
#define CVF(X,N)   { X=libis_cvec_free(N,X); }
#define CVR(N,X,B) { cvec_round((N),(X),(B)); }
#define CA(X)      { X=libis_callocate(); }
#define CF(X)      { X=cfree(X); }
#define RR(X,B)    { libis_rround((X),(B)); }



static void usage(int status)
{
  printf("Usage: %s input1.dat input2.dat input3.dat [options]\n",PROG);
  printf("  input1.dat         Binary data file of the eigenvalues.\n");
  printf("  input2.dat         Binary data file of the eigenvectors.\n");
  printf("  input3.dat         Binary data file of the target matrix.\n");
  printf("\n");
  printf("  -prec              Set precition as compute.\n");
  printf("  -real              Set real mode.\n");
  printf("  -complex           Set complex.\n");
  printf("  -o-result fname    The result is saved in the file 'fname'.\n");
  printf("  -o-eigval fname    The error bounds of the eigenvalues are saved in the file 'fname'.\n");
  printf("  -o-eigvec fname    The error bounds of the eigenvectors are saved in the file 'fname'.\n");
  printf("  -O                 The matrix is saved in the file whose name is automatically determined.\n");
  printf("  -d dir             Set the directory of output file as 'dir'.\n");
  printf("  -f num             Set output format as 'f' with num digits.\n");
  printf("  -e num             Set output format as 'e' with num digits.\n");
  printf("  -nv                No verbose mode.\n");
  printf("  -v                 Verbose mode, level=1.\n");
  printf("  -vv                Verbose mode, level=2.\n");
  printf("  -vvv               Verbose mode, level=3.\n");
  printf("  -help              This message.\n");
  printf("\n");
  printf("Examples:\n");
  printf("     # %s A_eigval.dat A_eigvec.dat A.dat\n",PROG);
  printf("\n");
  exit(status);
}

int main(int argc, char *argv[])
{
  FILE *fid=NULL;
  strings *path=NULL,*path2=NULL;
  char *in_fname_eigval=NULL,*in_fname_eigvec=NULL,*in_fname_matrix=NULL;
  char *out_fname_result=NULL,*out_fname_eigval=NULL,*out_fname_eigvec=NULL,*out_dir=NULL,buf[10000];
  char format[]="f",mode='r';
  int debug=0,LDA=0,LDX=0,LDE=0,n_A=0,n_L=0,n_X=0,ret=-1,i,n=0,k=0,ie_max=0;
  int prec=DEFAULT_PREC,autoname=0,digits=2;
  rmulti **rA=NULL,**rLambda=NULL,**rX=NULL,**rE_eigval=NULL,**rE_eigvec=NULL,*E_max=NULL;
  cmulti **cA=NULL,**cLambda=NULL,**cX=NULL,**cE_eigval=NULL,**cE_eigvec=NULL;
  int *iE_eigval=NULL,*iE_eigvec=NULL,*iLambda=NULL,*iX=NULL,iE_eigval_max=0;
  int iLambda_max=0,iX_max=0;
  rmulti  *Lambda_max=NULL,*X_max=NULL;
  clock_t t1,t2;


  t1 = clock();
  // init
  in_fname_eigval=libis_char_new("",NULL);
  in_fname_eigvec=libis_char_new("",NULL);
  in_fname_matrix=libis_char_new("",NULL);
  out_fname_result=libis_char_new("",NULL);
  out_fname_eigval=libis_char_new("",NULL);
  out_fname_eigvec=libis_char_new("",NULL);
  out_dir=libis_char_new("",NULL);

  // options
  i=1;
  while(i<argc){
    if     (cli_help(argv[i]))                 { usage(EXIT_SUCCESS); }
    else if(STR_EQ(argv[i],"-prec") && i+1<argc)     { prec=cli_integer("-prec",argv[++i],2,INT_MAX/2); }
    else if(STR_EQ(argv[i],"-o-result") && i+1<argc) { out_fname_result=libis_char_renew(out_fname_result,argv[++i],NULL); }
    else if(STR_EQ(argv[i],"-o-eigval") && i+1<argc) { out_fname_eigval=libis_char_renew(out_fname_eigval,argv[++i],NULL); }
    else if(STR_EQ(argv[i],"-o-eigvec") && i+1<argc) { out_fname_eigvec=libis_char_renew(out_fname_eigvec,argv[++i],NULL); }
    else if(STR_EQ(argv[i],"-O"))                    { autoname=1; }
    else if(STR_EQ(argv[i],"-d") && i+1<argc)        { out_dir=libis_char_renew(out_dir,argv[++i],NULL); if(out_dir && *out_dir && out_dir[strlen(out_dir)-1]!='/'){ out_dir=libis_char_cat(out_dir,"/"); } }
    else if(STR_EQ(argv[i],"-f") && i+1<argc)        { LIBIS_FORMAT(format,"%s","f"); digits=cli_integer("-f",argv[++i],0,INT_MAX); }
    else if(STR_EQ(argv[i],"-e") && i+1<argc)        { LIBIS_FORMAT(format,"%s","e"); digits=cli_integer("-e",argv[++i],0,INT_MAX); }
    else if(STR_EQ(argv[i],"-real"))                 { mode='r'; }
    else if(STR_EQ(argv[i],"-complex"))              { mode='c'; }
    else if(STR_EQ(argv[i],"-nv"))                   { debug=0; }
    else if(STR_EQ(argv[i],"-v"))                    { debug=1; }
    else if(STR_EQ(argv[i],"-vv"))                   { debug=2; }
    else if(STR_EQ(argv[i],"-vvv"))                  { debug=3; }
    else if(STR_EQ(argv[i],"-vvvv"))                 { debug=4; }
    else if(STR_EQ(argv[i],"-v5"))                   { debug=-1; }
    else if(strlen(in_fname_eigval)<=0)              { in_fname_eigval=libis_char_renew(in_fname_eigval,argv[i],NULL); }
    else if(strlen(in_fname_eigvec)<=0)              { in_fname_eigvec=libis_char_renew(in_fname_eigvec,argv[i],NULL); }
    else if(strlen(in_fname_matrix)<=0)              { in_fname_matrix=libis_char_renew(in_fname_matrix,argv[i],NULL); }
    else if(STR_EQ_N(argv[i],"-",1))                 { usage(EXIT_FAILURE); }
    else                                             { usage(EXIT_FAILURE); }
    i++;
  }

  // check
  if(strlen(in_fname_eigval)<=0 || strlen(in_fname_eigvec)<=0 || strlen(in_fname_matrix)<=0){ usage(EXIT_FAILURE); }

  // set default precision
  libis_set_default_prec(prec);

  // autoname
  if(autoname){
    // split path
    path=libis_strings_split_path(in_fname_matrix,NULL);
    // dir
    if(strlen(out_dir)<=0 && strlen(path->str[0])>0){ out_dir=libis_char_renew(out_dir,path->str[0],NULL); out_dir=libis_char_cat(out_dir,"/"); }
    // basename
    out_fname_result=libis_char_renew(out_fname_result,path->str[1],NULL);
    out_fname_eigval=libis_char_renew(out_fname_eigval,path->str[1],NULL);
    out_fname_eigvec=libis_char_renew(out_fname_eigvec,path->str[1],NULL);
    if(!STR_EQ(path->str[2],BIN_SUFFIX) && strlen(path->str[2])>0){
      out_fname_result=libis_char_cat(out_fname_result,"."); out_fname_result=libis_char_cat(out_fname_result,path->str[2]);
      out_fname_eigval=libis_char_cat(out_fname_eigval,"."); out_fname_eigval=libis_char_cat(out_fname_eigval,path->str[2]);
      out_fname_eigvec=libis_char_cat(out_fname_eigvec,"."); out_fname_eigvec=libis_char_cat(out_fname_eigvec,path->str[2]);
    }
    // split path-eigval
    path=libis_strings_del(path);
    path=libis_strings_split_path(in_fname_eigval,NULL);
    path2=libis_strings_split(path->str[1],"_","{","}",NULL);
    if((path2->n)>0){
      // basename
      out_fname_result=libis_char_cat(out_fname_result,",");
      out_fname_eigval=libis_char_cat(out_fname_eigval,",");
      out_fname_eigvec=libis_char_cat(out_fname_eigvec,",");
      out_fname_result=libis_char_cat(out_fname_result,path2->str[(path2->n)-1]);
      out_fname_eigval=libis_char_cat(out_fname_eigval,path2->str[(path2->n)-1]);
      out_fname_eigvec=libis_char_cat(out_fname_eigvec,path2->str[(path2->n)-1]);
    }
    path=libis_strings_del(path);
    path2=libis_strings_del(path2);
    // split path-eigvec
    path=libis_strings_del(path);
    path=libis_strings_split_path(in_fname_eigvec,NULL);
    path2=libis_strings_split(path->str[1],"_","{","}",NULL);
    if((path2->n)>0){
      // basename
      out_fname_result=libis_char_cat(out_fname_result,",");
      out_fname_eigval=libis_char_cat(out_fname_eigval,",");
      out_fname_eigvec=libis_char_cat(out_fname_eigvec,",");
      out_fname_result=libis_char_cat(out_fname_result,path2->str[(path2->n)-1]);
      out_fname_eigval=libis_char_cat(out_fname_eigval,path2->str[(path2->n)-1]);
      out_fname_eigvec=libis_char_cat(out_fname_eigvec,path2->str[(path2->n)-1]);
    }
    path=libis_strings_del(path);
    path2=libis_strings_del(path2);
    // append
    LIBIS_FORMAT(buf,"_text{%dbits|%ckrawczyk|result}.%s",prec,mode,TXT_SUFFIX); out_fname_result=libis_char_cat(out_fname_result,buf);
    LIBIS_FORMAT(buf,"_rvec{%dbits|%ckrawczyk|eigval}.%s",prec,mode,BIN_SUFFIX); out_fname_eigval=libis_char_cat(out_fname_eigval,buf);
    LIBIS_FORMAT(buf,"_rmat{%dbits|%ckrawczyk|eigvec}.%s",prec,mode,BIN_SUFFIX); out_fname_eigvec=libis_char_cat(out_fname_eigvec,buf);
  }

  // load input-matrix
  rA=libis_rmat_bin_load(&LDA,&n_A,"%s",in_fname_matrix);
  if(rA==NULL){ cA=libis_cmat_bin_load(&LDA,&n_A,"%s",in_fname_matrix); }
  if(rA==NULL && cA==NULL){ printf("\nError! The input file '%s' can NOT be opened, or is NOT supported type.\n\n",in_fname_matrix); usage(EXIT_FAILURE); }
  if(LDA!=n_A){ printf("\nError! The input matrix should be square. The size of '%s' is %d-by-%d.\n\n",in_fname_matrix,LDA,n_A); usage(EXIT_FAILURE); }
  if(debug!=-1){
    if(strlen(out_fname_result)<=0 || debug>0){ printf("Input_Matrix_File: %s\n",in_fname_matrix); }
  }
  if(strlen(out_fname_result)<=0 || debug>1){
    if(debug!=-1){
      printf("Input_Matrix_Size: %d-by-%d\n",LDA,n_A);
    }
    if(rA!=NULL){
      if(debug!=-1){
      printf("Input_Matrix_Type: rmat\n");
      printf("Input_Matrix:\n");
      libis_rmat_print(LDA,n_A,rA,LDA,NULL,format[0],digits);
      }
    }
    if(cA!=NULL){
      if(debug!=-1){
      printf("Input_Matrix_Type: cmat\n");
      printf("Input_Matrix:\n");
      libis_cmat_print(LDA,n_A,cA,LDA,NULL,format[0],digits);
      }
    }
  }

  // load input-eigenvalues
  if(cLambda==NULL && mode=='r') { rLambda=libis_rvec_bin_load(&n_L,"%s",in_fname_eigval); }
  if(rLambda==NULL && mode=='c') { cLambda=libis_cvec_bin_load(&n_L,"%s",in_fname_eigval); }
  if(rLambda==NULL && cLambda==NULL){ printf("\nError! The input file '%s' can NOT be opened, or is NOT supported type.\n\n",in_fname_eigvec); usage(EXIT_FAILURE); }
  if(debug!=-1){
  if(strlen(out_fname_result)<=0 || debug>0){ printf("Input_Eigenvalues_File: %s\n",in_fname_eigval); }
  }
  if(strlen(out_fname_result)<=0 || debug>1){
    if(debug!=-1){
      printf("Input_Eigenvalues_Size: %d\n",n_L);
    }
    if(rLambda!=NULL){
      if(debug!=-1){
      printf("Input_Eigenvalues_Type: rvec\n");
      printf("Input_Eigenvalues:\n");
      libis_rvec_print(n_L,rLambda,NULL,format[0],digits);
      }
    }
    if(cLambda!=NULL){
      if(debug!=-1){
      printf("Input_Eigenvalues_Type: cvec\n");
      printf("Input_Eigenvalues:\n");
      libis_cvec_print_prec(n_L,cLambda,NULL,format,digits);
      }
    }
  }

  // load input-eigenvectors
  rX=libis_rmat_bin_load(&LDX,&n_X,"%s",in_fname_eigvec);
  if(rX==NULL){ cX=libis_cmat_bin_load(&LDX,&n_X,"%s",in_fname_eigvec); }
  if(rX==NULL && cX==NULL){ printf("\nError! The input file '%s' can NOT be opened, or is NOT supported type.\n\n",in_fname_eigval); usage(EXIT_FAILURE); }
  if(debug!=-1){
    if(strlen(out_fname_result)<=0 || debug>0){
      printf("Input_Eigenvectors_File: %s\n",in_fname_eigvec);
    }
  }
  if(strlen(out_fname_result)<=0 || debug>1){
    if(debug!=-1){
    printf("Input_Eigenvectors_Size: %d-by-%d\n",LDX,n_X);
    }
    if(rX!=NULL){
      if(debug!=-1){
	printf("Input_Eigenvectors_Type: rmat\n");
	printf("Input_Eigenvectors:\n");
	libis_rmat_print(LDX,n_X,rX,LDX,NULL,format[0],digits);
      }
    }
    if(cX!=NULL){
      if(debug!=-1){
	printf("Input_Eigenvectors_Type: cmat\n");
      printf("Input_Eigenvectors:\n");
      libis_cmat_print(LDX,n_X,cX,LDX,NULL,format[0],digits);
      }
    }
  }

  // check sizes
  if(LDA!=n_A || n_A!=LDX || n_L!=n_X){ printf("\nError! The sizes of the input files are incompatible.\n\n"); exit(EXIT_FAILURE); }
  n=n_A;
  k=n_X;
  if(debug!=-1){
    if(strlen(out_fname_result)<=0 || debug>1){
      printf("Size: %d\n",n);
      printf("Eigenpairs: %d\n",k);
    }
  }

  // allocate
  E_max=libis_rallocate();
  libis_rset_zero(E_max);


  // compute
  if(mode=='r'){
    // real mode
    LDE=n;
    rE_eigvec=libis_rmat_allocate(LDE,k);
    iE_eigvec=libis_imat_allocate(LDE,k);
    iX=libis_imat_allocate(LDX,n_X);
    rE_eigval=libis_rvec_allocate(k);
    iE_eigval=libis_ivec_allocate(k);
    iLambda=libis_ivec_allocate(k);
    Lambda_max=libis_rallocate();
    X_max=libis_rallocate();
    if(cA!=NULL && rA==NULL){
      rA=libis_rmat_allocate(LDA,n_A);
      libis_rmat_real_cmat_clone(LDA,n_A,rA,LDA,cA,LDA);
      cA=libis_cmat_free(LDA,n_A,cA);
    }
    if(cX!=NULL && rX==NULL){
      rX=libis_rmat_allocate(LDX,n_X);
      libis_rmat_real_cmat_clone(LDX,n_X,rX,LDX,cX,LDX);
      cX=libis_cmat_free(LDX,n_X,cX);
    }
    if(cLambda!=NULL && rLambda==NULL){
      rLambda=libis_rvec_allocate(n_L);
      libis_rvec_real_cvec_clone(n_L,rLambda,cLambda);
      cLambda=libis_cvec_free(n_L,cLambda);
    }
    // compute
    if(rA!=NULL && rX!=NULL && rLambda!=NULL){
      ret=libis_ireig_krawczyk(n,k,rE_eigvec,LDE,rE_eigval,rA,LDA,rX,LDX,rLambda,debug-2);
      libis_rmax_abs_rvec(Lambda_max,k,rLambda);
      iLambda_max=libis_rget_exp(Lambda_max);
      libis_ivec_set_all(k,iLambda,iLambda_max);
      libis_rvec_get_exp(k,iE_eigval,rE_eigval);
      libis_ivec_sub(k,iE_eigval,iLambda);
      libis_ivec_add_scalar(k,iE_eigval,1);
      libis_rmat_max_abs(X_max,LDX,n_X,rX,LDX);
      iX_max=libis_rget_exp(X_max);
      libis_imat_set_all_i(LDX,n_X,iX,LDX,iX_max);
      libis_rmat_get_exp(LDE,k,iE_eigvec,LDE,rE_eigvec,LDE);
      libis_imat_sub(n,k,iE_eigvec,LDE,iX,LDX);
      libis_imat_add_scalar(n,k,iE_eigvec,LDE,1);
      libis_rmax_rvec(E_max,n,rE_eigval);
      /*     libis_rvec_get_exp(k,iLambda,rLambda);
      libis_rmat_get_exp(LDX,n_X,iX,LDX,rX,LDX);
      */
      iE_eigval_max=libis_ivec_max(n,iE_eigval);
    }    
  }else{
    // complex mode
    LDE=n;
    cE_eigvec=libis_cmat_allocate(LDE,k);
    iE_eigvec=libis_imat_allocate(LDE,k);
    iX=libis_imat_allocate(LDX,n_X);
    cE_eigval=libis_cvec_allocate(k);
    iE_eigval=libis_ivec_allocate(k);
    iLambda=libis_ivec_allocate(k);
    Lambda_max=libis_rallocate();
    X_max=libis_rallocate();
    if(cA==NULL && rA!=NULL){
      cA=libis_cmat_allocate(LDA,n_A);
      libis_cmat_clone_rmat(LDA,n_A,cA,LDA,rA,LDA);
      rA=libis_rmat_free(LDA,n_A,rA);
    }
    if(cX==NULL && rX!=NULL){
      cX=libis_cmat_allocate(LDX,n_X);
      libis_cmat_clone_rmat(LDX,n_X,cX,LDX,rX,LDX);
      rX=libis_rmat_free(LDX,n_X,rX);
    }
    if(cLambda==NULL && rLambda!=NULL){
      cLambda=libis_cvec_allocate(n_L);
      libis_cvec_clone_rvec(n_L,cLambda,rLambda);
      rLambda=libis_rvec_free(n_L,rLambda);
    }
    // compute
    if(cA!=NULL && cX!=NULL && cLambda!=NULL){
      ret=libis_iceig_krawczyk(n,k,cE_eigvec,LDE,cE_eigval,cA,LDA,cX,LDX,cLambda,debug-2);
      libis_rmax_abs_cvec(Lambda_max,k,cLambda);
      iLambda_max=libis_rget_exp(Lambda_max);
      libis_ivec_set_all(k,iLambda,iLambda_max);
      libis_cvec_get_exp(k,iE_eigval,cE_eigval);
      libis_ivec_sub(k,iE_eigval,iLambda);
      libis_ivec_add_scalar(k,iE_eigval,1);
      libis_cmat_max_abs(X_max,LDX,n_X,cX,LDX);
      iX_max=libis_rget_exp(X_max);
      libis_imat_set_all_i(LDX,n_X,iX,LDX,iX_max);
      libis_cmat_get_exp(LDE,k,iE_eigvec,LDE,cE_eigvec,LDE);
      libis_imat_sub(n,k,iE_eigvec,LDE,iX,LDX);
      libis_imat_add_scalar(n,k,iE_eigvec,LDE,1);
      
      /*libis_cvec_get_exp(k,iLambda,cLambda);
      libis_cvec_get_exp(k, iE_eigval,cE_eigval);
      libis_ivec_sub(k,iE_eigval,iLambda);
      libis_ivec_add_scalar(k,iE_eigval,1);
      libis_cmat_get_exp(LDX,n_X,iX,LDX,cX,LDX);
      libis_cmat_get_exp(LDE,k,iE_eigvec,LDE,cE_eigvec,LDE);
      libis_imat_sub(n,k,iE_eigvec,LDE,iX,LDX);
      libis_imat_add_scalar(n,k,iE_eigvec,LDE,1);
      */
      }
  }
  // output 
  if(mode=='r'){
    //real mode
    if(debug!=-1){
      if(strlen(out_fname_result)>0 && debug>1){ 
      printf("Absolute_Error_Bounds_Eigenvalues:\n");
      libis_rvec_print(k,rE_eigval,NULL,'e',3);
      printf("Relative_Error_Bounds_Log2_Eigenvalues:\n");
      libis_imat_print(k,1,iE_eigval,k,NULL);
      printf("Relative_Error_Bounds_Log2_Eigenvalues_max:\t");
      printf("%d\n",iE_eigval_max);
      printf("Absolute_Error_Bounds_Eigenvectors:\n");
      libis_rmat_print(LDE,k,rE_eigvec,LDE,NULL,'e',3);
      printf("Relative_Error_Bounds_Log2_Eigenvectors:\n");
      libis_imat_print(LDE,k,iE_eigvec,LDE,NULL);
    }
      if(strlen(out_fname_result)<=0 || debug>0){
	printf("MPFR_Precision: %d\n",prec);
	printf("Result: ");
	if(ret==0){ libis_print_green(); printf("succeeded"); }
      else      { libis_print_red();   printf("failed"); }
	libis_print_reset(); printf("\n");
      }
      if(strlen(out_fname_result)>0 && debug>0){ printf("Output_File_Result:       %s%s\n",out_dir,out_fname_result); }
      if(strlen(out_fname_eigval)>0 && debug>0){ printf("Output_File_Eigenvalues:  %s%s\n",out_dir,out_fname_eigval); }
      if(strlen(out_fname_eigvec)>0 && debug>0){ printf("Output_File_Eigenvectors: %s%s\n",out_dir,out_fname_eigvec); }
    }else{
      mpfr_printf("%d\t%.2Re\n",n,E_max);
    }
  }else{
    //complex mode
    if(strlen(out_fname_result)>0 && debug>1){ 
      printf("Absolute_Error_Bounds_Eigenvalues:\n");
      libis_cvec_print(k,cE_eigval,NULL,'e',3);
      printf("Relative_Error_Bounds_Log2_Eigenvalues:\n");
      libis_imat_print(k,1,iE_eigval,k,NULL);
      printf("Absolute_Error_Bounds_Eigenvectors:\n");
      libis_cmat_print(LDE,k,cE_eigvec,LDE,NULL,'e',3);
      printf("Relative_Error_Bounds_Log2_Eigenvectors:\n");
      libis_imat_print(LDE,k,iE_eigvec,LDE,NULL);
    }
    if(strlen(out_fname_result)<=0 || debug>0){
      printf("MPFR_Precision: %d\n",prec);
      printf("Result: ");
      if(ret==0){ libis_print_green(); printf("succeeded"); }
      else      { libis_print_red();   printf("failed"); }
      libis_print_reset(); printf("\n");
    }
    if(strlen(out_fname_result)>0 && debug>0){ printf("Output_File_Result:       %s%s\n",out_dir,out_fname_result); }
    if(strlen(out_fname_eigval)>0 && debug>0){ printf("Output_File_Eigenvalues:  %s%s\n",out_dir,out_fname_eigval); }
    if(strlen(out_fname_eigvec)>0 && debug>0){ printf("Output_File_Eigenvectors: %s%s\n",out_dir,out_fname_eigvec); }
    if(debug==-1){
      ie_max=libis_ivec_max(k,iE_eigval);
      printf("%d\t%d\n",prec,ie_max);
    }
 }

  // save
  if(strlen(out_fname_result)>0){
    LIBIS_FORMAT(buf,"%s%s",out_dir,out_fname_result);
    fid=fopen(buf,"w");
    if(!fid){ fprintf(stderr,"Cannot open verification result.\n"); return EXIT_FAILURE; }
    if(ret==0){ fprintf(fid,"succeeded\n"); }
    else      { fprintf(fid,"failed\n"); }
    int failed=ferror(fid);
    if(fclose(fid) || failed){ fprintf(stderr,"Cannot save verification result.\n"); return EXIT_FAILURE; }
  }
  if(mode=='r'){
    if(strlen(out_fname_eigval)>0){
      libis_rvec_bin_save(k,rE_eigval,"%s%s",out_dir,out_fname_eigval);
    }
    if(strlen(out_fname_eigvec)>0){
      libis_rmat_bin_save(LDE,k,rE_eigvec,LDE,"%s%s",out_dir,out_fname_eigvec);
    }
  }else{
    if(strlen(out_fname_eigval)>0){
      libis_cvec_bin_save(k,cE_eigval,"%s%s",out_dir,out_fname_eigval);
    }
    if(strlen(out_fname_eigvec)>0){
      libis_cmat_bin_save(LDE,k,cE_eigvec,LDE,"%s%s",out_dir,out_fname_eigvec);
    }
  }
  // done
  rA=libis_rmat_free(LDA,n_A,rA);
  cA=libis_cmat_free(LDA,n_A,cA);
  cLambda=libis_cvec_free(n_L,cLambda);
  rLambda=libis_rvec_free(n_L,rLambda);
  rX=libis_rmat_free(n,n,rX);
  cX=libis_cmat_free(n,n,cX);
  rE_eigvec=libis_rmat_free(LDE,k,rE_eigvec);
  cE_eigvec=libis_cmat_free(LDE,k,cE_eigvec);
  iE_eigvec=libis_imat_free(iE_eigvec);
  rE_eigval=libis_rvec_free(k,rE_eigval);
  cE_eigval=libis_cvec_free(k,cE_eigval);
  iE_eigval=libis_ivec_free(iE_eigval);
  iLambda=libis_ivec_free(iLambda);
  iX=libis_imat_free(iX);
  Lambda_max=libis_rmfree(Lambda_max);
  X_max=libis_rmfree(X_max);
  E_max=libis_rmfree(E_max);
  in_fname_eigval=libis_char_del(in_fname_eigval);
  in_fname_eigvec=libis_char_del(in_fname_eigvec);
  in_fname_matrix=libis_char_del(in_fname_matrix);
  out_fname_result=libis_char_del(out_fname_result);
  out_fname_eigval=libis_char_del(out_fname_eigval);
  out_fname_eigvec=libis_char_del(out_fname_eigvec);
  out_dir=libis_char_del(out_dir);

  t2 = clock();
  printf("実行時間:%f\n",(double)(t2 - t1) / CLOCKS_PER_SEC);

  return 0;
}
