/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** @brief contains_zero(x) は非空の実区間または複素矩形が原点を含むかを要素別に返す。
 * 第2出力は区間が点零と異なるかを表す。複素矩形では実虚の全端点を調べる。 */
static void multi_contains_zero(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  (void)nrhs;
  const mxArray *v=prhs[N0];
  if(!mxIsStruct(v) || mxIsEmpty(v)) MATLAB_ERROR("Expected nonempty intervals.");
  array *x=mxArray_to_array(v,0);
  char t=ARRAY_TYPE(x);
  if(t!='R' && t!='C') MATLAB_ERROR("Expected interval records.");
  plhs[0]=mxCreateLogicalArray(mxGetNumberOfDimensions(v),mxGetDimensions(v));
  mxLogical *out=mxGetData(plhs[0]);
  mxLogical *possible=NULL;
  if(nlhs==2){
    plhs[1]=mxCreateLogicalArray(mxGetNumberOfDimensions(v),mxGetDimensions(v));
    possible=mxGetData(plhs[1]);
  }
  for(int i=0;i<ARRAY_SIZE(x);i++){
    rmulti *lo=t=='R' ? ARRAY_RVEC0(x,i) : C_R(ARRAY_CVEC0(x,i));
    rmulti *hi=t=='R' ? ARRAY_RVEC1(x,i) : C_R(ARRAY_CVEC1(x,i));
    if(possible) possible[i]=!mpfr_zero_p(lo) || !mpfr_zero_p(hi);
    out[i]=!mpfr_nan_p(lo) && !mpfr_nan_p(hi) && mpfr_sgn(lo)<=0 && mpfr_sgn(hi)>=0;
    if(t=='C' && out[i]){
      lo=C_I(ARRAY_CVEC0(x,i)); hi=C_I(ARRAY_CVEC1(x,i));
      if(possible && !possible[i]) possible[i]=!mpfr_zero_p(lo) || !mpfr_zero_p(hi);
      out[i]=!mpfr_nan_p(lo) && !mpfr_nan_p(hi) && mpfr_sgn(lo)<=0 && mpfr_sgn(hi)>=0;
    }
  }
}
