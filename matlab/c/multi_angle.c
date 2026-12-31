/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/** Build owned principal angles in slot 2 at the current working precision. */
static array *point_angles(array *x)
{
  array *y=own_array(2,libis_array_allocate('r',ARRAY_NDIM(x),ARRAY_DIM_P(x)));
  for(int i=0;i<ARRAY_SIZE(x);i++){
    rmulti *out=ARRAY_RVEC(y,i);
    if(ARRAY_TYPE(x)=='c'){
      cmulti *z=ARRAY_CVEC(x,i);
      mpfr_atan2(out,C_I(z),C_R(z),libis_get_round_mode());
    }else{
      mpfr_set_zero(out,1);
      mpfr_atan2(out,out,ARRAY_RVEC(x,i),libis_get_round_mode());
    }
  }
  return y;
}

/**
 * @brief 主偏角をラジアンで返す。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details angle の演算引数は x の順。
 * @note r,c 入力から r を返す。区間の定義域と対応可否は MATLAB メソッドで判定する。
 */
void multi_angle(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  if(nlhs>1 || nrhs!=N0+1 || !mxIsStruct(prhs[N0])) MATLAB_ERROR("Expected one multi array.");
  array *x=mxArray_to_array(prhs[N0],0);
  if(ARRAY_TYPE(x)!='c' && ARRAY_TYPE(x)!='r'){
    MATLAB_ERROR("angle requires a real or complex point array.");
  }
  plhs[0]=array_to_mxArray(point_angles(x));
}
