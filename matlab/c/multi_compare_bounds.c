/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** Compare validated interval endpoints. A scalar operand always uses index zero. */
static mxArray *compare_intervals(int nrhs,const mxArray *prhs[],int scalar)
{
  const mxArray *a=prhs[N0], *b=prhs[N0+1];
  if(!is_record_pair(nrhs,prhs)) MATLAB_ERROR("Expected two interval arrays and a mode.");
  int left=mxGetNumberOfElements(a)==1, right=mxGetNumberOfElements(b)==1;
  if(scalar){
    if(!left && !right) MATLAB_ERROR("Expected a scalar interval.");
  }else{
    if(mxGetNumberOfDimensions(a)!=mxGetNumberOfDimensions(b)) MATLAB_ERROR("Different shapes.");
    for(mwIndex j=0;j<mxGetNumberOfDimensions(a);j++)
      if(mxGetDimensions(a)[j]!=mxGetDimensions(b)[j]) MATLAB_ERROR("Different shapes.");
  }
  double mode=mxGetScalar(prhs[N0+2]);
  if(mode!=0 && mode!=1 && mode!=2) MATLAB_ERROR("Invalid comparison mode.");
  array *x=mxArray_to_array(a,0);
  array *y=mxArray_to_array(b,1);
  char t=ARRAY_TYPE(x);
  if(t!=ARRAY_TYPE(y) || (t!='R' && !(t=='C' && mode==0)))
    MATLAB_ERROR("Expected compatible intervals.");
  const mxArray *shape=left ? b : a;
  mxArray *result=mxCreateLogicalArray(mxGetNumberOfDimensions(shape),mxGetDimensions(shape));
  mxLogical *out=mxGetData(result);
  int n=left ? ARRAY_SIZE(y) : ARRAY_SIZE(x);
  for(int i=0;i<n;i++){
    int ix=left ? 0 : i, iy=right ? 0 : i;
    if(t=='C'){
      cmulti *l=ARRAY_CVEC0(x,ix), *r=ARRAY_CVEC0(y,iy);
      cmulti *u=ARRAY_CVEC1(x,ix), *v=ARRAY_CVEC1(y,iy);
      out[i]=libis_eq_rr(C_R(l),C_R(r)) && libis_eq_rr(C_I(l),C_I(r)) &&
             libis_eq_rr(C_R(u),C_R(v)) && libis_eq_rr(C_I(u),C_I(v));
    }else if(mode==0){
      out[i]=libis_eq_rr(ARRAY_RVEC0(x,ix),ARRAY_RVEC0(y,iy)) &&
             libis_eq_rr(ARRAY_RVEC1(x,ix),ARRAY_RVEC1(y,iy));
    }else if(mode==1){
      out[i]=libis_lt_rr(ARRAY_RVEC1(x,ix),ARRAY_RVEC0(y,iy));
    }else{
      out[i]=libis_le_rr(ARRAY_RVEC1(x,ix),ARRAY_RVEC0(y,iy));
    }
  }
  return result;
}

/**
 * @brief 同形の区間を中点に変換せず比較し、論理配列を返す。
 * @details compare_bounds(x,y,mode) は 0 で両端一致、1 と 2 で
 *   実区間の左上端と右下端の < と <= を判定する。入力は共通スロットで解放。
 */
static void multi_compare_bounds(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  (void)nlhs;
  plhs[0]=compare_intervals(nrhs,prhs,0);
}
