/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 非空の多倍長行列を列ごとに上から順に乗算する。
 * @details prod_axis(x,1) は1を初期値とし、入力と独立な作業配列を交互に使う。
 *   単列の prod_axis(x,1,seed) は同型の直前の積から再開する。
 *   非有限区間はその段階で停止し、M側の範囲検査に渡す。
 */
static void multi_prod_axis(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  (void)nlhs;
  const mxArray *v=prhs[N0];
  if(!is_axis_matrix(v) ||
     !IS_NUMR(nrhs,prhs,N0+1) || mxGetScalar(prhs[N0+1])!=1)
    MATLAB_ERROR("prod_axis expects a nonempty multi matrix and dimension 1.");
  array *x=mxArray_to_array(v,0);
  int n=(int)mxGetM(v), dims[2]={1,(int)mxGetN(v)};
  char t=ARRAY_TYPE(x);
  array *a=own_array(2,libis_array_allocate(t,2,dims));
  array *b=own_array(3,libis_array_allocate(t,2,dims));
  if(!a || !b) MATLAB_ERROR("Missing product workspace.");
  array *seed=NULL;
  if(nrhs==N0+3){
    const mxArray *s=prhs[N0+2];
    if(dims[1]!=1 || !mxIsStruct(s) || mxGetNumberOfElements(s)!=1)
      MATLAB_ERROR("Expected a single column and scalar product.");
    seed=mxArray_to_array(s,1);
    if(ARRAY_TYPE(seed)!=t) MATLAB_ERROR("Incompatible product type.");
  }else{
    libis_array_set_ones(a);
  }
  for(int i=0;i<n;i++){
    array *prev=(i==0 && seed) ? seed : a;
    int finite=1;
    for(int j=0;j<dims[1];j++){
      int k=j*n+i;
      switch(t){
        case 'r': libis_rmul_rr(ARRAY_RVEC(b,j),ARRAY_RVEC(prev,j),ARRAY_RVEC(x,k)); break;
        case 'c': libis_cmul_cc(ARRAY_CVEC(b,j),ARRAY_CVEC(prev,j),ARRAY_CVEC(x,k)); break;
        case 'R':
          libis_irmul_rr(ARRAY_RVEC0(b,j),ARRAY_RVEC1(b,j),ARRAY_RVEC0(prev,j),ARRAY_RVEC1(prev,j),
                         ARRAY_RVEC0(x,k),ARRAY_RVEC1(x,k));
          finite &= !!libis_iris_finite(ARRAY_RVEC0(b,j),ARRAY_RVEC1(b,j));
          break;
        case 'C':
          libis_icmul_cc(ARRAY_CVEC0(b,j),ARRAY_CVEC1(b,j),ARRAY_CVEC0(prev,j),ARRAY_CVEC1(prev,j),
                         ARRAY_CVEC0(x,k),ARRAY_CVEC1(x,k));
          finite &= !!libis_icis_finite(ARRAY_CVEC0(b,j),ARRAY_CVEC1(b,j));
          break;
      }
    }
    array *tmp=a; a=b; b=tmp;
    if(!finite) break;
  }
  plhs[0]=array_to_mxArray(a);
}
