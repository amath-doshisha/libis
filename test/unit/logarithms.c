/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

/* Distinguish log2 from log and log10 at the C array layer used by MEX. */
int main(void)
{
  if(libis_dis_integer(INFINITY) || libis_dis_integer(-INFINITY) ||
     libis_dis_integer(NAN) || !libis_dis_integer(-3) || libis_dis_integer(0.5)) return 2;
  dcomplex (*logs[])(double)={libis_zlog_d,libis_zlog2_d,libis_zlog10_d};
  double divisor[]={1,log(2),log(10)};
  for(int i=0;i<3;i++){
    dcomplex zero=logs[i](0), negative=logs[i](-1);
    if(zero.r!=-INFINITY || zero.i!=0 || negative.r!=0 ||
       !(fabs(negative.i-acos(-1.0)/divisor[i])<1e-14)) return 3;
  }
  int dims[]={2,2};
  libis_set_default_prec(128);
  array *a=libis_array_allocate('r',2,dims);
  for(int i=0;i<4;i++) libis_rset_d(ARRAY_RVEC(a,i),1<<i);
  array *b=libis_array_log2(a);
  if(!b || ARRAY_M(b)!=2 || ARRAY_N(b)!=2 || ARRAY_TYPE(b)!='r') return 1;
  int failed=0;
  for(int i=0;i<4;i++){
    if(mpfr_cmp_si(ARRAY_RVEC(b,i),i) || mpfr_cmp_si(ARRAY_RVEC(a,i),1<<i)) failed=1;
  }
  libis_array_free(a); libis_array_free(b);
  return failed;
}
