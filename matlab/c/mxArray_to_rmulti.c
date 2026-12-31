/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief 検査済みの構造体 x の第 i 要素から1成分を初期化済みの y に読み込む。入力ごとに名前から解決した4欄の番号を使い、精度も置換する。
 */
void mxArray_to_rmulti(rmulti *y, const mxArray *x, int i, const int index[4])
{
  /* validate_input has already checked all field types, ranges and lengths.
   * Set the precision without rounding an old value that will be discarded. */
  const int64_t *prec=mxGetData(mxGetFieldByNumber(x,i,index[0]));
  const int32_t *sign=mxGetData(mxGetFieldByNumber(x,i,index[1]));
  const int64_t *exp=mxGetData(mxGetFieldByNumber(x,i,index[2]));
  const uint64_t *digits=mxGetData(mxGetFieldByNumber(x,i,index[3]));
  mpfr_set_prec(y,(mpfr_prec_t)*prec);
  y->_mpfr_sign=(mpfr_sign_t)*sign;
  y->_mpfr_exp=(mpfr_exp_t)*exp;
  int n=libis_rget_limb_count(y);
  if(mpfr_regular_p(y)){
    for(int t=0;t<n;t++) y->_mpfr_d[t]=(mp_limb_t)digits[t];
  }else{
    /* Older records can contain arbitrary unused bits. */
    memset(y->_mpfr_d,0,(size_t)n*sizeof *y->_mpfr_d);
  }
}
