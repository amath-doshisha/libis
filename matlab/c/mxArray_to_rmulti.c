/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/**
 * @brief MATLABの構造体から多倍長型へ変換
 */
void mxArray_to_rmulti(rmulti *y, const mxArray *x, int i, const char *field_names[])
{
  /* validate_input has already checked all field types, ranges and lengths.
   * Set the precision without rounding an old value that will be discarded. */
  const int64_t *prec=mxGetData(mxGetField(x,i,field_names[0]));
  const int32_t *sign=mxGetData(mxGetField(x,i,field_names[1]));
  const int64_t *exp=mxGetData(mxGetField(x,i,field_names[2]));
  const uint64_t *digits=mxGetData(mxGetField(x,i,field_names[3]));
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
