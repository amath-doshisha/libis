/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** Principal phase, using MPFR for real and complex multi arrays. */
void multi_angle(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  if(nlhs>1 || nrhs!=N0+1 || !mxIsStruct(prhs[N0])) MATLAB_ERROR("Expected one multi array.");
  array *x=mxArray_to_array(prhs[N0]);
  if(ARRAY_TYPE(x)!='c' && ARRAY_TYPE(x)!='r'){
    libis_array_free(x);
    MATLAB_ERROR("angle requires a real or complex point array.");
  }
  array *y=libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x));
  for(int i=0;i<ARRAY_SIZE(x);i++){
    rmulti *out=ARRAY_RVEC(y,i);
    if(ARRAY_TYPE(x)=='c'){
      cmulti *z=ARRAY_CVEC(x,i);
      mpfr_atan2(out,C_I(z),C_R(z),libis_get_round_mode());
    }else{
      mpfr_set_zero(out,1);
      mpfr_atan2(out,out,ARRAY_RVEC(x,i),libis_get_round_mode());
    }
  }
  plhs[0]=array_to_mxArray(y);
  libis_array_free(x);
  libis_array_free(y);
}
