/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** One output returns eigenvalues. Two outputs return V,D with A*V=V*D. */
void multi_eig(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  if(nlhs>2 || nrhs!=N0+1 || !mxIsStruct(prhs[N0]) ||
     mxIsEmpty(prhs[N0]) || mxGetNumberOfDimensions(prhs[N0])!=2 ||
     mxGetM(prhs[N0])!=mxGetN(prhs[N0]))
    MATLAB_ERROR("Expected a nonempty square multi matrix and up to two outputs.");
  array *a=mxArray_to_array(prhs[N0]);
  if(nlhs<2){
    array *d=libis_array_eig(a);
    libis_array_free(a);
    if(!d) MATLAB_ERROR("Unsupported eig input.");
    plhs[0]=array_to_mxArray(d);
    libis_array_free(d);
    return;
  }
  if(ARRAY_TYPE(a)!='r' && ARRAY_TYPE(a)!='c'){
    libis_array_free(a);
    MATLAB_ERROR("Expected point entries.");
  }
  int n=ARRAY_M(a),shape[]={n,n};
  array *ca=libis_array_get_complex(a),*v=libis_array_allocate('c',2,shape);
  array *d=libis_array_allocate('c',2,shape);
  cmulti **w=libis_cvec_allocate(n);
  libis_cmat_set_nan(n,n,ARRAY_P0_C(v),n);
  int count=libis_chpeig(n,ARRAY_P0_C(v),n,w,ARRAY_P0_C(ca),n,0);
  if(count==n){
    libis_cmat_set_zeros(n,n,ARRAY_P0_C(d),n);
    for(int i=0;i<n;i++) libis_cset_c(ARRAY_CVEC(d,i*n+i),w[i]);
    plhs[0]=array_to_mxArray(v);
    plhs[1]=array_to_mxArray(d);
  }
  libis_cvec_free(n,w);
  libis_array_free(ca); libis_array_free(a); libis_array_free(v); libis_array_free(d);
  if(count!=n) MATLAB_ERROR("Incomplete eigenbasis.");
}
