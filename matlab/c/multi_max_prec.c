/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** @brief max_prec(x) は非空レコードの全成分を検証し、最大精度を倍精度スカラーで返す。 */
static void multi_max_prec(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  (void)nlhs; (void)nrhs;
  int best=validate_input(prhs[N0]);
  if(!best) MATLAB_ERROR("Expected nonempty multi records.");
  plhs[0]=mxCreateDoubleScalar(best);
}
