/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <float.h>

int main(void)
{
  rmulti **lo=rvec_allocate_prec(2,128), **hi=rvec_allocate_prec(2,128);
  rmulti *a=rallocate_prec(17), *b=rallocate_prec(73);
  int failed=0;
  irset_d(lo[0],hi[0],1,1);
  irset_d(lo[1],hi[1],3,3);
  irdiv_rr(a,b,lo[0],hi[0],lo[1],hi[1]);
  mpq_t q;
  mpq_init(q);
  mpq_set_ui(q,1,3);
  failed |= !mpfr_number_p(a) || !mpfr_number_p(b) ||
            mpfr_cmp_q(a,q)>=0 || mpfr_cmp_q(b,q)<=0;
  mpq_clear(q);
  for(int j=-1;j<=1;j++){
    irset_d(lo[1],hi[1],j>0?0:-1,j<0?0:1);
    irdiv_rr(lo[1],hi[1],lo[0],hi[0],lo[1],hi[1]);
    failed |= !mpfr_nan_p(lo[1]) || !mpfr_nan_p(hi[1]);
  }
  func_eval(func_script("begin(x,y)"));
  func_t *f=func_eval(func_script("x^y"));
  irset_d(lo[0],hi[0],-3,2);
  irset_d(lo[1],hi[1],4,4);
  irvec_func(a,b,f,2,lo,hi);
  failed |= !mpfr_zero_p(a) || !mpfr_number_p(b) || mpfr_cmp_ui(b,81)!=0;
  irset_d(lo[1],hi[1],2,3);
  irvec_func(a,b,f,2,lo,hi);
  failed |= !mpfr_nan_p(a) || !mpfr_nan_p(b);
  func_del(f);
  func_clear();
  rvec_free(2,lo); rvec_free(2,hi);
  rmfree(a); rmfree(b);
  return failed;
}
