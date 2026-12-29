/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <float.h>

int main(void)
{
  rmulti **lo=libis_rvec_allocate_prec(2,128), **hi=libis_rvec_allocate_prec(2,128);
  rmulti *a=libis_rallocate_prec(17), *b=libis_rallocate_prec(73);
  int failed=0;
  libis_irset_d(lo[0],hi[0],1,1);
  libis_irset_d(lo[1],hi[1],3,3);
  libis_irdiv_rr(a,b,lo[0],hi[0],lo[1],hi[1]);
  mpq_t q;
  mpq_init(q);
  mpq_set_ui(q,1,3);
  failed |= !mpfr_number_p(a) || !mpfr_number_p(b) ||
            mpfr_cmp_q(a,q)>=0 || mpfr_cmp_q(b,q)<=0;
  mpq_clear(q);
  for(int j=-1;j<=1;j++){
    libis_irset_d(lo[1],hi[1],j>0?0:-1,j<0?0:1);
    libis_irdiv_rr(lo[1],hi[1],lo[0],hi[0],lo[1],hi[1]);
    failed |= !mpfr_nan_p(lo[1]) || !mpfr_nan_p(hi[1]);
  }
  libis_func_eval(libis_func_script("begin(x,y)"));
  func_t *f=libis_func_eval(libis_func_script("x^y"));
  libis_irset_d(lo[0],hi[0],-3,2);
  libis_irset_d(lo[1],hi[1],4,4);
  libis_irvec_func(a,b,f,2,lo,hi);
  failed |= !mpfr_zero_p(a) || !mpfr_number_p(b) || mpfr_cmp_ui(b,81)!=0;
  libis_irset_d(lo[1],hi[1],2,3);
  libis_irvec_func(a,b,f,2,lo,hi);
  failed |= !mpfr_nan_p(a) || !mpfr_nan_p(b);
  libis_func_del(f);
  libis_func_clear();
  libis_rvec_free(2,lo); libis_rvec_free(2,hi);
  libis_rmfree(a); libis_rmfree(b);
  return failed;
}
