/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef LIBIS_MULTI_TRUNCATE_H
#define LIBIS_MULTI_TRUNCATE_H
#include <stdio.h>

/* Parse the truncated string once, rounding outward for an interval. */
static void truncate_axis(mpfr_ptr a,int base,size_t n,mpfr_rnd_t rnd)
{
  if(!mpfr_number_p(a)||mpfr_zero_p(a)) return;
  if(!n){ mpfr_set_zero(a,mpfr_sgn(a)); return; }
  if(base==2 && n>=(size_t)mpfr_get_prec(a)) return;
  mpfr_exp_t e;
  char *s=mpfr_get_str(NULL,&e,base,n,a,MPFR_RNDZ);
  char *buffer=mxMalloc(n+64);
  snprintf(buffer,n+64,"%s0.%s@%lld",s[0]=='-'?"-":"",s+(s[0]=='-'),(long long)e);
  mpfr_set_str(a,buffer,base,rnd);
  mxFree(buffer);
  mpfr_free_str(s);
}

static void truncate_array(mxArray *plhs[],const mxArray *prhs[],int base)
{
  const mxArray *v=prhs[N0],*d=prhs[N0+1];
  if(!mxIsStruct(v)||!mxIsDouble(d)||mxIsComplex(d)||mxIsSparse(d)) MATLAB_ERROR("Expected MPFR records and real digits.");
  int scalar=mxGetNumberOfElements(d)==1;
  if(!scalar && (mxGetNumberOfDimensions(v)!=mxGetNumberOfDimensions(d) ||
      memcmp(mxGetDimensions(v),mxGetDimensions(d),sizeof(mwSize)*mxGetNumberOfDimensions(v))))
    MATLAB_ERROR("Digit shape mismatch.");
  for(mwSize i=0;i<mxGetNumberOfElements(d);i++){
    double n=GET_DOUBLE(d)[i];
    if(!isfinite(n)||n<0||n>1000000||floor(n)!=n) MATLAB_ERROR("Invalid digit count.");
  }
  array *x=mxArray_to_array(v,0);
  for(int i=0;i<ARRAY_SIZE(x);i++){
    size_t n=(size_t)GET_DOUBLE(d)[scalar?0:i];
    switch(ARRAY_TYPE(x)){
    case 'r': truncate_axis(ARRAY_RVEC(x,i),base,n,libis_get_round_mode()); break;
    case 'c':
      truncate_axis(C_R(ARRAY_CVEC(x,i)),base,n,libis_get_round_mode());
      truncate_axis(C_I(ARRAY_CVEC(x,i)),base,n,libis_get_round_mode());
      break;
    case 'R':
      truncate_axis(ARRAY_RVEC0(x,i),base,n,MPFR_RNDD);
      truncate_axis(ARRAY_RVEC1(x,i),base,n,MPFR_RNDU);
      break;
    case 'C':
      truncate_axis(C_R(ARRAY_CVEC0(x,i)),base,n,MPFR_RNDD);
      truncate_axis(C_I(ARRAY_CVEC0(x,i)),base,n,MPFR_RNDD);
      truncate_axis(C_R(ARRAY_CVEC1(x,i)),base,n,MPFR_RNDU);
      truncate_axis(C_I(ARRAY_CVEC1(x,i)),base,n,MPFR_RNDU);
      break;
    }
  }
  plhs[0]=array_to_mxArray(x);
}
#endif
