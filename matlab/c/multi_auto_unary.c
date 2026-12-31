/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** @brief auto_unary(x,mode) は非空 r,c,R,C の符号反転(0)・共役(1)を入力全成分の最大精度で返す。 */
static void multi_auto_unary(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  if(!is_record_mode(nrhs,prhs))
    MATLAB_ERROR("Expected nonempty records and unary mode.");
  double mode=mxGetScalar(prhs[N0+1]);
  if(mode==0) multi_uminus(nlhs,plhs,nrhs-1,prhs);
  else if(mode==1) multi_conj(nlhs,plhs,nrhs-1,prhs);
  else MATLAB_ERROR("Invalid unary mode.");
}
