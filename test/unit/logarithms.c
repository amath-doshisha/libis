/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

/* Distinguish log2 from log and log10 at the C array layer used by MEX. */
int main(void)
{
  int dims[]={2,2};
  set_default_prec(128);
  array *a=array_allocate('r',2,dims);
  for(int i=0;i<4;i++) rset_d(ARRAY_RVEC(a,i),1<<i);
  array *b=array_log2(a);
  if(!b || ARRAY_M(b)!=2 || ARRAY_N(b)!=2 || ARRAY_TYPE(b)!='r') return 1;
  int failed=0;
  for(int i=0;i<4;i++){
    if(mpfr_cmp_si(ARRAY_RVEC(b,i),i) || mpfr_cmp_si(ARRAY_RVEC(a,i),1<<i)) failed=1;
  }
  array_free(a); array_free(b);
  return failed;
}
