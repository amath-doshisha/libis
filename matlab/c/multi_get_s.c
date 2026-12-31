/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 書式と桁数から文字セルを返す。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details get_s の演算引数は x,format,digits の順。x は構造体配列。
 * MEX 入口は書式 eEfFgGaA の1文字と -1 以上 INT_MAX 以下の整数を検査する。
 */
void multi_get_s(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
  int i,digits;
  mwSize ndim=3,*dim=NULL;
  mxArray *s=NULL;
  array *x=NULL,*y=NULL;
  (void)nlhs;
  if(!IS_STRT(nrhs,prhs,N0)) MATLAB_ERROR("multi_get_s: The 1st-arg should be Struct.");
  /* The gateway has checked the single ASCII letter and the digit range. */
  char format=(char)mxGetChars(prhs[N0+1])[0];
  digits=(int)mxGetScalar(prhs[N0+2]);
  x=mxArray_to_array(prhs[N0],0);
  y=own_array(2,libis_array_get_char(x,format,digits));
  // output
  if(!y){ MATLAB_ERROR("Unsupported string conversion."); }
  ndim=ARRAY_NDIM(y);
  dim=(mwSize*)mxMalloc(sizeof(mwSize)*ndim);
  for(i=0; i<ndim; i++){ dim[i]=ARRAY_DIM(y,i); } 
  plhs[0]=mxCreateCellArray(ndim,dim);
  for(i=0; i<ARRAY_SIZE(y); i++){
    s=mxCreateString(ARRAY_SVEC(y,i));
    mxSetCell(plhs[0],i,s);
  }
  // done
  if(dim!=NULL){ mxFree(dim); }
}

//EOF
