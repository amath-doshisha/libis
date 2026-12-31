/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief スペクトルから実行列を生成する。
 * @param nlhs 出力数（1）。
 * @param out MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param in 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details matgen_dhToda の演算引数は N,M,lambda,c の順。N,M は正整数。
 * lambda,c は要素数が等しい非空の有限正値 r 配列で、lambda は狭義昇順。
 * 節点数を m とし、(N+M)(m-1)+NM+1 は INT_MAX 未満とする。
 * @note 点入力専用。区間の定義域と対応可否は MATLAB メソッドで判定する。
 */
static void multi_matgen_dhToda(int nlhs,mxArray **out,int nrhs,const mxArray **in)
{
  if(nlhs!=1 || nrhs!=N0+4 || !IS_NUMR(nrhs,in,N0) || !IS_NUMR(nrhs,in,N0+1) ||
     !mxIsStruct(in[N0+2]) || !mxIsStruct(in[N0+3])) MATLAB_ERROR("Expected N,M,lambda,c.");
  double n=mxGetScalar(in[N0]), m=mxGetScalar(in[N0+1]);
  mwSize size=mxGetNumberOfElements(in[N0+2]);
  if(!size || size>INT_MAX/size || size!=mxGetNumberOfElements(in[N0+3]) ||
     !isfinite(n) || !isfinite(m) || n<1 || m<1 || n!=floor(n) || m!=floor(m) ||
     (n+m)*(size-1)+n*m+1>=INT_MAX) MATLAB_ERROR("Invalid dhToda dimensions.");
  array *l=mxArray_to_array(in[N0+2],0);
  array *c=mxArray_to_array(in[N0+3],1);
  if(ARRAY_TYPE(l)!='r' || ARRAY_TYPE(c)!='r'){
    MATLAB_ERROR("Expected real spectral data.");
  }
  for(int i=0;i<(int)size;i++){
    rmulti *node=ARRAY_RVEC(l,i),*weight=ARRAY_RVEC(c,i);
    if(!mpfr_number_p(node) || !mpfr_number_p(weight) ||
       mpfr_sgn(node)<=0 || mpfr_sgn(weight)<=0 ||
       (i>0 && mpfr_cmp(ARRAY_RVEC(l,i-1),node)>=0)){
      MATLAB_ERROR("Expected positive weights and strictly increasing positive nodes.");
    }
  }
  int dim[]={(int)size,(int)size};
  array *a=own_array(2,libis_array_allocate('r',2,dim));
  libis_riep_ext_dh_toda_tn(dim[0],(int)n,(int)m,ARRAY_P0_R(a),dim[0],NULL,0,NULL,0,
                    ARRAY_P0_R(l),ARRAY_P0_R(c),0);
  out[0]=array_to_mxArray(a);
}
