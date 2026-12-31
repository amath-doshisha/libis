/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 非空の多倍長行列を列ごとに加算し、同じ型の行ベクトルを返す内部命令。
 * @details sum_axis(x,dim) の dim は 1。M 側で集約軸を先頭にそろえた
 *   列群を渡す。元の sum と同じ順序で借用した各列を読み、入力と結果は
 *   共通スロットで管理する。入力の成分ポインタは解放しない。
 */
static void multi_sum_axis(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  (void)nlhs; (void)nrhs;
  const mxArray *v=prhs[N0];
  if(!is_axis_matrix(v) ||
     !IS_NUMR(nrhs,prhs,N0+1) || mxIsComplex(prhs[N0+1]) || mxGetScalar(prhs[N0+1])!=1)
    MATLAB_ERROR("sum_axis expects a nonempty multi matrix and dimension 1.");
  array *x=mxArray_to_array(v,0);
  int n=(int)mxGetM(v), dims[2]={1,(int)mxGetN(v)};
  array *y=own_array(2,libis_array_allocate(ARRAY_TYPE(x),2,dims));
  if(!y) MATLAB_ERROR("Missing sum result.");
  for(int j=0;j<dims[1];j++){
    /* validate_input bounds the product n*dims[1] by INT_MAX. */
    int k=j*n;
    switch(ARRAY_TYPE(x)){
      case 'r': libis_rsum_rvec(ARRAY_RVEC(y,j),n,ARRAY_P0_R(x)+k); break;
      case 'c': libis_csum_cvec(ARRAY_CVEC(y,j),n,ARRAY_P0_C(x)+k); break;
      case 'R': libis_irsum_irvec(ARRAY_RVEC0(y,j),ARRAY_RVEC1(y,j),n,
                                 ARRAY_P0_R(x)+k,ARRAY_P1_R(x)+k); break;
      case 'C': libis_icsum_icvec(ARRAY_CVEC0(y,j),ARRAY_CVEC1(y,j),n,
                                 ARRAY_P0_C(x)+k,ARRAY_P1_C(x)+k); break;
    }
  }
  plhs[0]=array_to_mxArray(y);
}
