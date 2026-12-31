/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 非空の r,c 行列の各列の最小値または最大値を行ベクトルで返す。
 * @details extreme_axis(x,maximum) の maximum は倍精度の 0（最小）か 1（最大）。
 *   既存の単入力比較と同じ順序で列を借用し、入力・結果は共通スロットで管理する。
 */
static void multi_extreme_axis(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  (void)nlhs;
  const mxArray *v=prhs[N0];
  if(!is_axis_matrix(v) ||
     !IS_NUMR(nrhs,prhs,N0+1))
    MATLAB_ERROR("extreme_axis expects a nonempty point matrix and a flag.");
  double flag=mxGetScalar(prhs[N0+1]);
  if(flag!=0 && flag!=1) MATLAB_ERROR("Expected zero or one.");
  array *x=mxArray_to_array(v,0);
  if(ARRAY_TYPE(x)!='r' && ARRAY_TYPE(x)!='c') MATLAB_ERROR("Expected r or c.");
  libis_ccmp_set_abs_arg();
  libis_zcmp_set_abs_arg();
  int n=(int)mxGetM(v), dims[2]={1,(int)mxGetN(v)};
  array *y=own_array(2,libis_array_allocate(ARRAY_TYPE(x),2,dims));
  if(!y) MATLAB_ERROR("Missing extreme result.");
  for(int j=0;j<dims[1];j++){
    if(ARRAY_TYPE(x)=='r'){
      if(flag) libis_rmax_rvec(ARRAY_RVEC(y,j),n,ARRAY_P0_R(x)+j*n);
      else libis_rmin_rvec(ARRAY_RVEC(y,j),n,ARRAY_P0_R(x)+j*n);
    }else{
      if(flag) libis_cmax_cvec(ARRAY_CVEC(y,j),n,ARRAY_P0_C(x)+j*n);
      else libis_cmin_cvec(ARRAY_CVEC(y,j),n,ARRAY_P0_C(x)+j*n);
    }
  }
  plhs[0]=array_to_mxArray(y);
}
