/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 固有値または固有ベクトルと対角行列を返す。
 * @param nlhs 出力数（0..2）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details eig の演算引数は x の順。非空の正方構造体配列に限る。
 * @note 点入力専用。区間の定義域と対応可否は MATLAB メソッドで判定する。
 */
void multi_eig(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  if(!is_square_record(prhs[N0]))
    MATLAB_ERROR("Expected a nonempty square multi matrix and up to two outputs.");
  array *a=mxArray_to_array(prhs[N0],0);
  if(nlhs<2){
    array *d=libis_array_eig(a);
    plhs[0]=finish_operation(d,"Unsupported eig input.");
    return;
  }
  if(ARRAY_TYPE(a)!='r' && ARRAY_TYPE(a)!='c'){
    MATLAB_ERROR("Expected point entries.");
  }
  int n=ARRAY_M(a),shape[]={n,n};
  array *ca=own_array(2,libis_array_get_complex(a));
  array *v=own_array(3,libis_array_allocate('c',2,shape));
  array *d=own_array(4,libis_array_allocate('c',2,shape));
  int vector[]={n,1};
  array *work=own_array(5,libis_array_allocate('c',2,vector));
  cmulti **w=ARRAY_P0_C(work);
  libis_cmat_set_nan(n,n,ARRAY_P0_C(v),n);
  int count=libis_chpeig(n,ARRAY_P0_C(v),n,w,ARRAY_P0_C(ca),n,0);
  if(count==n){
    libis_cmat_set_zeros(n,n,ARRAY_P0_C(d),n);
    for(int i=0;i<n;i++) libis_cset_c(ARRAY_CVEC(d,i*n+i),w[i]);
    plhs[0]=array_to_mxArray(v);
    plhs[1]=array_to_mxArray(d);
  }
  if(count!=n) MATLAB_ERROR("Incomplete eigenbasis.");
}
