/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief y=max(x) or z=max2(x,y)
 */
void multi_max(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  array *x=NULL,*y=NULL,*z=NULL;
  if(nlhs>1){ mexErrMsgIdAndTxt("MATLAB:multi_mex:maxlhs","Too many output arguments."); }
  if(nrhs>N0+2){ mexErrMsgIdAndTxt("MATLAB:multi_mex:maxrhs","Too many input arguments."); }
  if(!(IS_STRT(nrhs,prhs,N0))){ MATLAB_ERROR("multi_max: The 1st-arg should be Struct."); }
  // operation
  libis_ccmp_set_abs_arg();
  libis_zcmp_set_abs_arg();
  if(nrhs==N0+1){
    // z=max(x)
    x=mxArray_to_array(prhs[N0]);
    z=libis_array_max(x);
    if(z==NULL){ MATLAB_ERROR("z=multi_max(x): not supported type, or not supported size."); }
  }else if(nrhs==N0+2){
    // z=max(x,y)
    x=mxArray_to_array(prhs[N0]);
    y=mxArray_to_array(prhs[N0+1]);
    z=libis_array_max2(x,y);
    if(z==NULL){ MATLAB_ERROR("z=multi_max2(x,y): not supported type, or not supported size."); }
  }else{ MATLAB_ERROR("multi_max: error"); }
  if(z==NULL){ MATLAB_ERROR("@multi/max: not supported type, or not supported size."); }
  // done
  plhs[0]=array_to_mxArray(z);
  x=libis_array_free(x);
  y=libis_array_free(y);
  z=libis_array_free(z);
  return;
}

//EOF
