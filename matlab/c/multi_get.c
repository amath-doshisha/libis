/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** Parse a real decimal scalar directly into the requested precision.
 * Interval bounds are parsed independently, without an intermediate point.
 */
static mxArray *decimal_value(const mxArray *text, char type)
{
  if(mxGetM(text)!=1 || !mxGetNumberOfElements(text) || !strchr("rcRC",type))
    MATLAB_ERROR("Expected decimal text and a multiple precision target.");
  char *s=mxArrayToString(text);
  if(!s || strlen(s)!=mxGetNumberOfElements(text) || strspn(s,"0123456789.eE+-")!=strlen(s))
    MATLAB_ERROR("Invalid decimal text.");
  int dims[]={1,1};
  array *a=own_array(2,libis_array_allocate(type,2,dims));
  int interval=(type=='R' || type=='C');
  int complex_type=(type=='c' || type=='C');
  int valid=1;
  for(int k=0;k<=interval;k++){
    rmulti *dest;
    if(complex_type){
      cmulti *z=k ? ARRAY_CVEC1(a,0) : ARRAY_CVEC0(a,0);
      dest=C_R(z);
      mpfr_set_zero(C_I(z),1);
    }else{
      dest=k ? ARRAY_RVEC1(a,0) : ARRAY_RVEC0(a,0);
    }
    mpfr_rnd_t rnd=interval ? (k ? MPFR_RNDU : MPFR_RNDD) : libis_get_round_mode();
    char *end=NULL;
    int inexact=mpfr_strtofr(dest,s,&end,10,rnd);
    if(end==s || *end || !mpfr_number_p(dest) || (inexact && mpfr_zero_p(dest))) valid=0;
  }
  mxFree(s);
  mxArray *out=valid ? array_to_mxArray(a) : NULL;
  if(!valid) MATLAB_ERROR("Invalid decimal or out of range.");
  return out;
}

/**
 * @brief 指定の格納型へ変換する。
 * @param nlhs 出力数（0..2）。第2出力は r→d,z または c→z で有限値の範囲逸脱がなければ真。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details get の演算引数は x,type の順。
 * 十進文字列は r,c,R,C のみ。区間は下向き・上向きに個別変換する。
 */
void multi_get(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  (void)nrhs;
  char type=(char)mxGetChars(prhs[N0+1])[0];
  if(nlhs==2 && !mxIsStruct(prhs[N0])) MATLAB_ERROR("Expected point records for checked conversion.");
  if(mxIsChar(prhs[N0])){
    plhs[0]=decimal_value(prhs[N0],type);
    return;
  }
  array *x=mxArray_to_array(prhs[N0],0);
  char src=ARRAY_TYPE(x);
  if(nlhs==2 && !((src=='r' && (type=='d' || type=='z')) || (src=='c' && type=='z')))
    MATLAB_ERROR("Expected r to d/z or c to z.");
  array *y=libis_array_get(type,x);
  plhs[0]=finish_operation(y,
      "y=multi_get(x): not supported type, or not supported size.");
  if(nlhs==2){
    int ok=1;
    for(int i=0;ok && i<ARRAY_SIZE(y);i++){
      for(int part=0;part<=(src=='c');part++){
        double v=type=='d' ? ARRAY_DVEC(y,i) :
            (part ? Z_I(ARRAY_ZVEC(y,i)) : Z_R(ARRAY_ZVEC(y,i)));
        if(v!=0 && isfinite(v)) continue;
        mpfr_srcptr a=src=='r' ? ARRAY_RVEC(x,i) :
            (part ? C_I(ARRAY_CVEC(x,i)) : C_R(ARRAY_CVEC(x,i)));
        if(mpfr_number_p(a) && (v!=0 || !mpfr_zero_p(a))){ ok=0; break; }
      }
    }
    plhs[1]=mxCreateLogicalScalar(ok);
  }
}
