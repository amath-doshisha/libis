/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** Return verified eigenvalues, optionally vectors and componentwise bounds. */
static void multi_eig_verify(int nlhs,mxArray **out,int nrhs,const mxArray **in)
{
  const mxArray *arg=in[N0];
  if((nlhs<1 || nlhs>4) || nrhs>N0+3 || !mxIsStruct(arg) ||
     mxGetNumberOfDimensions(arg)!=2 || mxGetM(arg)!=mxGetN(arg) || mxIsEmpty(arg))
    MATLAB_ERROR("eig_verify expects a square multi matrix and one to four outputs.");
  int options[2]={128,0};
  for(int i=0;i<nrhs-N0-1;i++){
    if(!IS_NUMR(nrhs,in,N0+1+i)) MATLAB_ERROR("Expected a real scalar option.");
    double v=mxGetScalar(in[N0+1+i]);
    if(!isfinite(v) || floor(v)!=v || v<(i?0:2) || v>INT_MAX/4)
      MATLAB_ERROR("Invalid verification option.");
    options[i]=(int)v;
  }
  array *a=mxArray_to_array(arg);
  if(ARRAY_TYPE(a)!='r' && ARRAY_TYPE(a)!='c'){
    libis_array_free(a);
    MATLAB_ERROR("Expected point entries.");
  }
  int n=ARRAY_M(a), matrix[]={n,n},vector[]={n,1},prec,kprec;
  array *ca=libis_array_get_complex(a);
  array *v=libis_array_allocate('c',2,matrix),*d=libis_array_allocate('c',2,vector);
  array *ev=libis_array_allocate('c',2,matrix),*ed=libis_array_allocate('c',2,vector);
  int count=libis_chpeig_verify(n,ARRAY_P0_C(v),n,ARRAY_P0_C(d),ARRAY_P0_C(ev),n,
                          ARRAY_P0_C(ed),ARRAY_P0_C(ca),n,options[0],&prec,&kprec,options[1]);
  if(count==n){
    if(nlhs>1) out[0]=array_to_mxArray(v);
    out[nlhs==1?0:1]=array_to_mxArray(d);
    if(nlhs>=3) out[2]=array_to_mxArray(ev);
    if(nlhs==4) out[3]=array_to_mxArray(ed);
  }
  libis_array_free(a); libis_array_free(ca); libis_array_free(v); libis_array_free(d); libis_array_free(ev); libis_array_free(ed);
  if(count!=n) MATLAB_ERROR("Not all eigenpairs were verified.");
}
