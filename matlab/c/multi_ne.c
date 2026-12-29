/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief z=ne(x,y)
 */
void multi_ne(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  array *x=NULL,*y=NULL,*z=NULL;
  // input
  if(nlhs>1){ mexErrMsgIdAndTxt("MATLAB:multi_mex:maxlhs","Too many output arguments."); }
  if(nrhs-N0!=2){ MATLAB_ERROR("The function z=multi_ne(x,y) needs two input arguments."); }
  x=mxArray_to_array(prhs[N0]);
  y=mxArray_to_array(prhs[N0+1]);
  // z=ne(x,y)
  z=libis_array_ne(x,y);
  // error
  if(z==NULL){ MATLAB_ERROR("z=multi_ne(x,y): not supported type, or not supported size."); }
  // output
  plhs[0]=array_to_mxArray(z);  
  x=libis_array_free(x);
  y=libis_array_free(y);
  z=libis_array_free(z);
  return;
}

//EOF
