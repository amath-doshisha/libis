/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief z=fix10(x,y)
 */
void multi_fix10(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  int digits;
  array *x=NULL,*y=NULL,*z=NULL;
  // args
  if(nlhs>1)    { mexErrMsgIdAndTxt("MATLAB:multi_mex:maxlhs","Too many output arguments."); }
  if(nrhs-N0!=2){ MATLAB_ERROR("The function z=multi_fix10(x,y) needs two input arguments."); }
  // intput
  x=mxArray_to_array(prhs[N0]);
  y=mxArray_to_array(prhs[N0+1]);
  // y=fix10(x,y)
  z=libis_array_trunc10(x,y);
  // error
  if(z==NULL){ MATLAB_ERROR("z=multi_fix10(x,y): not supported type, or not supported size."); }
  // output
  plhs[0]=array_to_mxArray(z);
  x=libis_array_free(x);
  y=libis_array_free(y);
  z=libis_array_free(z);
  return;
}

//EOF
