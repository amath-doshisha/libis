/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** Generate a real matrix from spectral data using the existing dhToda solver. */
static void multi_matgen_dhToda(int nlhs,mxArray **out,int nrhs,const mxArray **in)
{
  if(nlhs!=1 || nrhs!=N0+4 || !IS_NUMR(nrhs,in,N0) || !IS_NUMR(nrhs,in,N0+1) ||
     !mxIsStruct(in[N0+2]) || !mxIsStruct(in[N0+3])) MATLAB_ERROR("Expected N,M,lambda,c.");
  double n=mxGetScalar(in[N0]), m=mxGetScalar(in[N0+1]);
  mwSize size=mxGetNumberOfElements(in[N0+2]);
  if(!size || size>INT_MAX/size || size!=mxGetNumberOfElements(in[N0+3]) ||
     !isfinite(n) || !isfinite(m) || n<1 || m<1 || n!=floor(n) || m!=floor(m) ||
     (n+m)*(size-1)+n*m+1>INT_MAX) MATLAB_ERROR("Invalid dhToda dimensions.");
  array *l=mxArray_to_array(in[N0+2]),*c=mxArray_to_array(in[N0+3]);
  if(ARRAY_TYPE(l)!='r' || ARRAY_TYPE(c)!='r'){
    libis_array_free(l); libis_array_free(c);
    MATLAB_ERROR("Expected real spectral data.");
  }
  int dim[]={(int)size,(int)size};
  array *a=libis_array_allocate('r',2,dim);
  libis_riep_ext_dh_toda_tn(dim[0],(int)n,(int)m,ARRAY_P0_R(a),dim[0],NULL,0,NULL,0,
                    ARRAY_P0_R(l),ARRAY_P0_R(c),0);
  out[0]=array_to_mxArray(a);
  libis_array_free(a); libis_array_free(l); libis_array_free(c);
}
