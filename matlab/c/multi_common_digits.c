/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <stdio.h>

/* Compare normalized significands before re-rounding either endpoint.
 * A zero component shared by both ends imposes no additional constraint. */
static size_t digit_prefix(mpfr_srcptr a,mpfr_srcptr b,int base)
{
  size_t p=(size_t)mpfr_get_prec(a);
  if((size_t)mpfr_get_prec(b)<p) p=(size_t)mpfr_get_prec(b);
  size_t n=base==2?p:mpfr_get_str_ndigits(base,(mpfr_prec_t)p)-1;
  if(!mpfr_number_p(a)||!mpfr_number_p(b)||mpfr_sgn(a)!=mpfr_sgn(b)) return 0;
  if(mpfr_equal_p(a,b)) return n;
  mpfr_exp_t ea,eb;
  char *u=mpfr_get_str(NULL,&ea,base,n,a,MPFR_RNDZ);
  char *v=mpfr_get_str(NULL,&eb,base,n,b,MPFR_RNDZ);
  size_t k=0,offset=mpfr_sgn(a)<0;
  if(ea==eb) while(k<n && u[offset+k]==v[offset+k]) ++k;
  mpfr_free_str(u);
  mpfr_free_str(v);
  return k;
}

/**
 * @brief 端点の共通有効桁数を返す。
 * @param nlhs 出力数（1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details common_digits の演算引数は interval,base の順。
 */
void multi_common_digits(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  if(!IS_STRT(nrhs,prhs,N0)||!IS_NUMR(nrhs,prhs,N0+1)) MATLAB_ERROR("Expected interval and radix.");
  double radix=mxGetScalar(prhs[N0+1]);
  if(radix!=2 && radix!=10) MATLAB_ERROR("Invalid radix.");
  array *x=mxArray_to_array(prhs[N0],0);
  int rect=ARRAY_TYPE(x)=='C',ok=rect || ARRAY_TYPE(x)=='R';
  mxArray *result=mxCreateNumericArray(mxGetNumberOfDimensions(prhs[N0]),mxGetDimensions(prhs[N0]),mxDOUBLE_CLASS,mxREAL);
  for(int i=0;ok && i<ARRAY_SIZE(x);i++){
    size_t k;
    if(rect){
      cmulti *a=ARRAY_CVEC0(x,i),*b=ARRAY_CVEC1(x,i);
      k=digit_prefix(C_R(a),C_R(b),(int)radix);
      size_t j=digit_prefix(C_I(a),C_I(b),(int)radix);
      if(j<k) k=j;
    }else k=digit_prefix(ARRAY_RVEC0(x,i),ARRAY_RVEC1(x,i),(int)radix);
    GET_DOUBLE(result)[i]=(double)k;
    ok=k>0;
  }
  if(!ok){
    mxDestroyArray(result);
    MATLAB_ERROR("No common significant digit.");
  }
  plhs[0]=result;
}
