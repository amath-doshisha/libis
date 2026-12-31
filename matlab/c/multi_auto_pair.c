/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** @brief auto_pair(x,y,mode) は同形の非空 r 同士または c 同士を加算(0)・乗算(1)・減算(2)・除算(3)する。
 *  モード4～7は同じ順のスカラー展開（片側のみスカラー、最大8192要素）。
 *  精度は指定精度と左右の全成分精度の最大値。 */
static void multi_auto_pair(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  const mxArray *a=prhs[N0], *b=prhs[N0+1];
  if(!is_record_pair(nrhs,prhs))
    MATLAB_ERROR("Expected nonempty point records and operation mode.");
  char t=mxGetFieldNameByNumber(a,0)[0];
  double mode=mxGetScalar(prhs[N0+2]);
  if((t!='r' && t!='c') || t!=mxGetFieldNameByNumber(b,0)[0] || !isfinite(mode) || mode<0 || mode>7 || floor(mode)!=mode)
    MATLAB_ERROR("Invalid point operation.");
  if(mode>=4){
    mwSize na=mxGetNumberOfElements(a), nb=mxGetNumberOfElements(b);
    if((na==1)==(nb==1) || na>8192 || nb>8192) MATLAB_ERROR("Expected scalar expansion.");
    mode-=4;
  }else{
    if(mxGetNumberOfDimensions(a)!=mxGetNumberOfDimensions(b)) MATLAB_ERROR("Different shapes.");
    for(mwIndex i=0;i<mxGetNumberOfDimensions(a);i++)
      if(mxGetDimensions(a)[i]!=mxGetDimensions(b)[i]) MATLAB_ERROR("Different shapes.");
  }
  if(mode==0) multi_plus(nlhs,plhs,nrhs-1,prhs);
  else if(mode==1) multi_times(nlhs,plhs,nrhs-1,prhs);
  else if(mode==2) multi_minus(nlhs,plhs,nrhs-1,prhs);
  else multi_rdivide(nlhs,plhs,nrhs-1,prhs);
}
