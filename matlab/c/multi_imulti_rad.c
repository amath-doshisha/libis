/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief Return the radius of each interval in x.
 */
void multi_imulti_rad(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  array *x=NULL,*y=NULL;
  // input
  if(nlhs>1){ mexErrMsgIdAndTxt("MATLAB:multi_mex:maxlhs","Too many output arguments."); }
  x=mxArray_to_array(prhs[N0]);
  // y=imulti_rad(x)
  y=libis_array_imulti_rad(x);
  // error
  if(y==NULL){ MATLAB_ERROR("y=multi_imulti_rad(x): not supported type, or not supported size."); }
  // output
  plhs[0]=array_to_mxArray(y);
  x=libis_array_free(x);
  y=libis_array_free(y);
  return;
}

//EOF
