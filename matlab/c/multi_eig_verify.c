/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 固有対を検証する。
 * @param nlhs 出力数（1..4）。
 * @param out MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param in 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details eig_verify の演算引数は A[,prec_verify[,debug]] の順。非空正方 r,c、既定値は128と0。
 * 1出力は d、複数出力は V,d[,EV[,Ed]]。d は列ベクトル。
 * @note 点入力専用。区間の定義域と対応可否は MATLAB メソッドで判定する。
 */
static void multi_eig_verify(int nlhs,mxArray **out,int nrhs,const mxArray **in)
{
  const mxArray *arg=in[N0];
  if(!is_square_record(arg))
    MATLAB_ERROR("eig_verify expects a square multi matrix and one to four outputs.");
  int options[2]={128,0};
  for(int i=0;i<nrhs-N0-1;i++){
    if(!IS_NUMR(nrhs,in,N0+1+i)) MATLAB_ERROR("Expected a real scalar option.");
    double v=mxGetScalar(in[N0+1+i]);
    if(!isfinite(v) || floor(v)!=v || v<(i?0:2) || v>INT_MAX/4)
      MATLAB_ERROR("Invalid verification option.");
    options[i]=(int)v;
  }
  array *a=mxArray_to_array(arg,0);
  if(ARRAY_TYPE(a)!='r' && ARRAY_TYPE(a)!='c'){
    MATLAB_ERROR("Expected point entries.");
  }
  int n=ARRAY_M(a), matrix[]={n,n},vector[]={n,1},prec,kprec;
  array *ca=own_array(2,libis_array_get_complex(a));
  array *v=own_array(3,libis_array_allocate('c',2,matrix));
  array *d=own_array(4,libis_array_allocate('c',2,vector));
  array *ev=own_array(5,libis_array_allocate('c',2,matrix));
  array *ed=own_array(6,libis_array_allocate('c',2,vector));
  int count=libis_chpeig_verify(n,ARRAY_P0_C(v),n,ARRAY_P0_C(d),ARRAY_P0_C(ev),n,
                          ARRAY_P0_C(ed),ARRAY_P0_C(ca),n,options[0],&prec,&kprec,options[1]);
  if(count==n){
    if(nlhs>1) out[0]=array_to_mxArray(v);
    out[nlhs==1?0:1]=array_to_mxArray(d);
    if(nlhs>=3) out[2]=array_to_mxArray(ev);
    if(nlhs==4) out[3]=array_to_mxArray(ed);
  }
  if(count!=n) MATLAB_ERROR("Not all eigenpairs were verified.");
}
