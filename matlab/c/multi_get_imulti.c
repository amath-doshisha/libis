/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/* Check the original coordinates before precision conversion. A reversed
 * pair can otherwise disappear when lower and upper are rounded apart. */
static int ordered_bounds(array *a,array *b)
{
  char ta=ARRAY_TYPE(a),tb=ARRAY_TYPE(b);
  if(!libis_array_same_dim_check(a,b)) return 0;
  int native=(ta=='d' || ta=='z') && (tb=='d' || tb=='z');
  if(!native && !((ta=='r' || ta=='c') && (tb=='r' || tb=='c'))) return 0;
  for(int i=0;i<ARRAY_SIZE(a);i++){
    if(native){
      double ar=ta=='d'?ARRAY_DVEC(a,i):Z_R(ARRAY_ZVEC(a,i));
      double ai=ta=='d'?0:Z_I(ARRAY_ZVEC(a,i));
      double br=tb=='d'?ARRAY_DVEC(b,i):Z_R(ARRAY_ZVEC(b,i));
      double bi=tb=='d'?0:Z_I(ARRAY_ZVEC(b,i));
      if(!isfinite(ar)||!isfinite(ai)||!isfinite(br)||!isfinite(bi)||ar>br||ai>bi) return 0;
    }else{
      mpfr_srcptr ar=ta=='r'?ARRAY_RVEC(a,i):C_R(ARRAY_CVEC(a,i));
      mpfr_srcptr ai=ta=='r'?NULL:C_I(ARRAY_CVEC(a,i));
      mpfr_srcptr br=tb=='r'?ARRAY_RVEC(b,i):C_R(ARRAY_CVEC(b,i));
      mpfr_srcptr bi=tb=='r'?NULL:C_I(ARRAY_CVEC(b,i));
      if(!mpfr_number_p(ar)||!mpfr_number_p(br)||mpfr_greater_p(ar,br)||
         (ai&&!mpfr_number_p(ai))||(bi&&!mpfr_number_p(bi))) return 0;
      if(ai && bi){ if(mpfr_greater_p(ai,bi)) return 0; }
      else if((ai && mpfr_sgn(ai)>0)||(bi && mpfr_sgn(bi)<0)) return 0;
    }
  }
  return 1;
}

static int finite_axis(mpfr_srcptr lo,mpfr_srcptr hi)
{
  return mpfr_number_p(lo) && mpfr_number_p(hi) && mpfr_lessequal_p(lo,hi);
}

static void return_interval(mxArray *plhs[],array *y)
{
  own_array(2,y);
  int valid=y && (ARRAY_TYPE(y)=='R' || ARRAY_TYPE(y)=='C');
  for(int i=0;valid && i<ARRAY_SIZE(y);i++){
    if(ARRAY_TYPE(y)=='R') valid=finite_axis(ARRAY_RVEC0(y,i),ARRAY_RVEC1(y,i));
    else{
      cmulti *a=ARRAY_CVEC0(y,i),*b=ARRAY_CVEC1(y,i);
      valid=finite_axis(C_R(a),C_R(b)) && finite_axis(C_I(a),C_I(b));
    }
  }
  if(valid) plhs[0]=array_to_mxArray(y);
  if(!valid) MATLAB_ERROR("Expected ordered finite bounds with matching dimensions.");
}

/**
 * @brief 区間を生成する。
 * @param nlhs 出力数（0..2）。上下限指定時のみ第2出力に丸め前の有限性・順序判定を返す。不成立時の第1出力は空。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details get_imulti の演算引数は x または lo,hi の順。
 * 2入力は同形の点配列同士（ともに d/z またはともに r/c）。丸め前後に各軸の有限性と順序を検査する。
 */
void multi_get_imulti(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  if(nlhs==2 && nrhs!=N0+2) MATLAB_ERROR("Expected two bounds.");
  array *lo=mxArray_to_array(prhs[N0],0);
  if(nrhs==N0+1){
    return_interval(plhs,libis_array_get_imulti(lo));
    return;
  }
  array *hi=mxArray_to_array(prhs[N0+1],1);
  int valid=ordered_bounds(lo,hi);
  if(nlhs==2){
    plhs[1]=mxCreateLogicalScalar(valid);
    if(!valid){ plhs[0]=mxCreateDoubleMatrix(0,0,mxREAL); return; }
  }
  return_interval(plhs,valid ? libis_array_interval_from_bounds(lo,hi) : NULL);
}
