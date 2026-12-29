/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief y=uminus(x) // y=-x
 */
void multi_uminus(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  array *x=NULL,*y=NULL;
  // intput
  if(nlhs>1){ mexErrMsgIdAndTxt("MATLAB:multi_mex:maxlhs","Too many output arguments."); }
  x=mxArray_to_array(prhs[N0]);
  // y=neg(x)
  y=libis_array_neg(x);
  // error
  if(y==NULL){ MATLAB_ERROR("y=multi_uminus(x): not supported type, or not supported size."); }
  // output
  plhs[0]=array_to_mxArray(y);
  x=libis_array_free(x);
  y=libis_array_free(y);
  return;
}

//EOF
