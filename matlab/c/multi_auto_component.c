/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** @brief auto_component(x,mode) は非空 c,C の実部(0)・虚部(1)、r,R の実部(2)・虚部(3)を全成分の最大精度で返す。 */
static void multi_auto_component(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  const mxArray *x=prhs[N0];
  if(!is_record_mode(nrhs,prhs))
    MATLAB_ERROR("Expected nonempty records and component mode.");
  char type=mxGetFieldNameByNumber(x,0)[0];
  double mode=mxGetScalar(prhs[N0+1]);
  if(type=='r' || type=='R') mode-=2;
  if(mode!=0 && mode!=1)
    MATLAB_ERROR("Invalid component arguments.");
  if(mode==0) multi_real(nlhs,plhs,nrhs-1,prhs);
  else multi_imag(nlhs,plhs,nrhs-1,prhs);
}
