/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

/* The manual distinguishes allocation precision from conversion rounding. */
static int rounding(void)
{
  rmulti *x=rallocate_prec(3);
  int failed=!mpfr_nan_p(x);
  set_default_prec(128);
  set_round_mode(MPFR_RNDD);
  rset_d(x,1.125);
  failed |= rget_d(x)!=1.0 || rget_prec(x)!=3;
  set_round_mode(MPFR_RNDU);
  rset_d(x,1.125);
  failed |= rget_d(x)!=1.25;
  x=rmfree(x);
  return failed || x!=NULL || rmfree(NULL)!=NULL;
}

/* A is preserved. B is overwritten only in its active rows. */
static int solve(void)
{
  const double data[]={0,2,99,1,3,99};
  rmulti **a=rmat_allocate(3,2), **b=rvec_allocate(4);
  int failed=0,info=-1;
  for(int i=0;i<6;i++) rset_d(a[i],data[i]);
  for(int i=0;i<4;i++) rset_d(b[i],i==0?2:i==1?8:98);
  rsolve(2,1,b,4,a,3,&info);
  failed |= info!=0 || rget_d(b[0])!=1 || rget_d(b[1])!=2;
  for(int i=0;i<6;i++) failed |= rget_d(a[i])!=data[i];
  failed |= rget_d(b[2])!=98 || rget_d(b[3])!=98;
  rset_d(a[3],0);
  rsolve(2,1,b,4,a,3,&info);
  failed |= info!=2;
  a=rmat_free(3,2,a);
  b=rvec_free(4,b);
  return failed || a!=NULL || b!=NULL;
}

/* Use unequal midpoint and radius to detect swapped documentation examples. */
static int midpoint_radius(void)
{
  int shape[]={1,1};
  array *lo=array_allocate('d',2,shape), *hi=array_allocate('d',2,shape);
  ARRAY_P0_D(lo)[0]=2;
  ARRAY_P0_D(hi)[0]=8;
  array *interval=array_get_imulti2(lo,hi);
  array *mid=array_imulti_mid(interval), *rad=array_imulti_rad(interval);
  int failed=!mid || !rad || ARRAY_TYPE(mid)!='r' || ARRAY_TYPE(rad)!='r' ||
             rget_d(ARRAY_P0_R(mid)[0])!=5 || rget_d(ARRAY_P0_R(rad)[0])!=3;
  array_free(mid); array_free(rad); array_free(interval);
  array_free(lo); array_free(hi);
  return failed;
}

int main(void)
{
  int prec=get_default_prec();
  mpfr_rnd_t mode=get_round_mode();
  int failed=rounding();
  set_round_mode(MPFR_RNDN);
  failed |= solve();
  failed |= midpoint_radius();
  set_round_mode(mode);
  set_default_prec(prec);
  return failed;
}
