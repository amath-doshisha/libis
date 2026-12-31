/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 新規出力専用。x の精度・符号・指数・仮数を y の第 i 要素の offset から始まる4フィールドに格納する。
 */
void rmulti_to_mxArray(mxArray *y, int i, rmulti *x, int offset)
{
  int t;
  mwSize scalar[2]={1,1},size[2]={1,1};
  mxArray *value=NULL;
  // prec
  value=mxCreateNumericArray(2,scalar,mxINT64_CLASS,mxREAL);
  (*(int64_t*)mxGetData(value))=x->_mpfr_prec;
  mxSetFieldByNumber(y,i,offset+0,value);
  // sign
  value=mxCreateNumericArray(2,scalar,mxINT32_CLASS,mxREAL);
  (*(int32_t*)mxGetData(value))=x->_mpfr_sign;
  mxSetFieldByNumber(y,i,offset+1,value);
  // exp
  value=mxCreateNumericArray(2,scalar,mxINT64_CLASS,mxREAL);
  (*(int64_t*)mxGetData(value))=x->_mpfr_exp;
  mxSetFieldByNumber(y,i,offset+2,value);
  // digits
  size[1]=libis_rget_limb_count(x);
  value=mxCreateNumericArray(2,size,mxUINT64_CLASS,mxREAL);
  if(mpfr_regular_p(x)){
    uint64_t *digits=mxGetData(value);
    for(t=0; t<size[1]; t++) digits[t]=x->_mpfr_d[t];
  }
  mxSetFieldByNumber(y,i,offset+3,value);
}

//EOF
