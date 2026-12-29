/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @breif 多倍長型のメモリの解放
 */
multi *multi_free(multi *A)
{
  int i;
  if(A!=NULL && A->type=='r'){ A->p0=(void*)libis_rmat3_free(A->LD1,A->LD2,A->L,(rmulti**)(A->p0)); free(A); A=NULL; }
  if(A!=NULL && A->type=='c'){ A->p0=(void*)libis_cmat3_free(A->LD1,A->LD2,A->L,(cmulti**)(A->p0)); free(A); A=NULL; }
  if(A!=NULL && A->type=='R'){ A->p0=(void*)libis_rmat3_free(A->LD1,A->LD2,A->L,(rmulti**)(A->p0)); A->p1=(void*)libis_rmat3_free(A->LD1,A->LD2,A->L,(rmulti**)(A->p1)); free(A); A=NULL; }
  if(A!=NULL && A->type=='C'){ A->p0=(void*)libis_cmat3_free(A->LD1,A->LD2,A->L,(cmulti**)(A->p0)); A->p1=(void*)libis_cmat3_free(A->LD1,A->LD2,A->L,(cmulti**)(A->p1)); free(A); A=NULL; }
  if(A!=NULL && A->type=='d'){ A->p0=(void*) libis_dvec_free(  (double*)(A->p0)); free(A); A=NULL; }
  if(A!=NULL && A->type=='z'){ A->p0=(void*) libis_zvec_free((dcomplex*)(A->p0)); free(A); A=NULL; }
  if(A!=NULL && A->type=='i'){ A->p0=(void*) libis_ivec_free(     (int*)(A->p0)); free(A); A=NULL; }
  if(A!=NULL && A->type=='s'){
    for(i=0; i<(A->LD1)*(A->LD2)*(A->L); i++){
      if(((char**)A->p0)[i]!=NULL){
    	mxFree(((char**)A->p0)[i]);
    	((char**)A->p0)[i]=NULL;
      }
    }  
    if(A->p0!=NULL){ free(A->p0); }
    A->p0=NULL;
    free(A);
    A=NULL;
  }
  return A;
}

//EOF
