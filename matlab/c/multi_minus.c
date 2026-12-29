/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief z=minus(x,y) // z=x-y
 */
void multi_minus(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  array *x=NULL,*y=NULL,*z=NULL;
  // input
  if(nlhs>1){ mexErrMsgIdAndTxt("MATLAB:multi_mex:maxlhs","Too many output arguments."); }
  if(nrhs-N0!=2){ MATLAB_ERROR("The function z=multi_minus(x,y) needs two input arguments."); }
  x=mxArray_to_array(prhs[N0]);
  y=mxArray_to_array(prhs[N0+1]);
  // z=minus(x,y)
  z=libis_array_sub(x,y);
  // error
  if(z==NULL){ libis_array_free(x); libis_array_free(y); MATLAB_ERROR("z=multi_minus(x,y): not supported type, or not supported size."); }
  // output
  plhs[0]=array_to_mxArray(z);  
  x=libis_array_free(x);
  y=libis_array_free(y);
  z=libis_array_free(z);
  return;
}

//EOF
