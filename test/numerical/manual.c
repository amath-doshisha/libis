/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

/* The manual distinguishes allocation precision from conversion rounding. */
static int rounding(void)
{
  rmulti *x=libis_rallocate_prec(3);
  int failed=!mpfr_nan_p(x);
  libis_set_default_prec(128);
  libis_set_round_mode(MPFR_RNDD);
  libis_rset_d(x,1.125);
  failed |= libis_rget_d(x)!=1.0 || libis_rget_prec(x)!=3;
  libis_set_round_mode(MPFR_RNDU);
  libis_rset_d(x,1.125);
  failed |= libis_rget_d(x)!=1.25;
  x=libis_rmfree(x);
  return failed || x!=NULL || libis_rmfree(NULL)!=NULL;
}

/* A is preserved. B is overwritten only in its active rows. */
static int solve(void)
{
  const double data[]={0,2,99,1,3,99};
  rmulti **a=libis_rmat_allocate(3,2), **b=libis_rvec_allocate(4);
  int failed=0,info=-1;
  for(int i=0;i<6;i++) libis_rset_d(a[i],data[i]);
  for(int i=0;i<4;i++) libis_rset_d(b[i],i==0?2:i==1?8:98);
  libis_rsolve(2,1,b,4,a,3,&info);
  failed |= info!=0 || libis_rget_d(b[0])!=1 || libis_rget_d(b[1])!=2;
  for(int i=0;i<6;i++) failed |= libis_rget_d(a[i])!=data[i];
  failed |= libis_rget_d(b[2])!=98 || libis_rget_d(b[3])!=98;
  libis_rset_d(a[3],0);
  libis_rsolve(2,1,b,4,a,3,&info);
  failed |= info!=2;
  a=libis_rmat_free(3,2,a);
  b=libis_rvec_free(4,b);
  return failed || a!=NULL || b!=NULL;
}

/* Use unequal midpoint and radius to detect swapped documentation examples. */
static int midpoint_radius(void)
{
  int shape[]={1,1};
  array *lo=libis_array_allocate('d',2,shape), *hi=libis_array_allocate('d',2,shape);
  ARRAY_P0_D(lo)[0]=2;
  ARRAY_P0_D(hi)[0]=8;
  array *interval=libis_array_interval_from_bounds(lo,hi);
  array *mid=libis_array_imulti_mid(interval), *rad=libis_array_imulti_rad(interval);
  int failed=!mid || !rad || ARRAY_TYPE(mid)!='r' || ARRAY_TYPE(rad)!='r' ||
             libis_rget_d(ARRAY_P0_R(mid)[0])!=5 || libis_rget_d(ARRAY_P0_R(rad)[0])!=3;
  libis_array_free(mid); libis_array_free(rad); libis_array_free(interval);
  libis_array_free(lo); libis_array_free(hi);
  return failed;
}

int main(void)
{
  int prec=libis_get_default_prec();
  mpfr_rnd_t mode=libis_get_round_mode();
  int failed=rounding();
  libis_set_round_mode(MPFR_RNDN);
  failed |= solve();
  failed |= midpoint_radius();
  libis_set_round_mode(mode);
  libis_set_default_prec(prec);
  return failed;
}
