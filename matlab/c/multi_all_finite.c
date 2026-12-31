/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** @brief all_finite(x) はR,Cの全成分が有限なら真を返す。空配列も真。 */
static void multi_all_finite(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  (void)nlhs; (void)nrhs;
  if(!mxIsStruct(prhs[N0])) MATLAB_ERROR("Expected interval records.");
  plhs[0]=record_predicate(prhs[N0],3);
}
