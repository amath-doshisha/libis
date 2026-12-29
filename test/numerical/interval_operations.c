/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <stdio.h>

static int failures;
#define CHECK(expr) do { if(!(expr)){ \
  fprintf(stderr,"line %d: %s\n",__LINE__,#expr); ++failures; \
} } while(0)

static void comparisons(void)
{
  rmulti *a=rallocate_prec(53), *b=rallocate_prec(128);
  rmulti *c=rallocate_prec(128), *d=rallocate_prec(53);
  cmulti *x=callocate_prec(53), *y=callocate_prec(128);
  cmulti *u=callocate_prec(128), *v=callocate_prec(53);
  dcomplex low={1,0}, high={5,0};
  ccmp_set_real_imag();
  irset_d(a,b,2,6);
  irset_d(c,d,1,5);
  CHECK(cmp_irr(a,b,c,d)>0 && cmp_irr(c,d,a,b)<0);
  CHECK(gt_irr(a,b,c,d) && !eq_irr(a,b,c,d));
  CHECK(cmp_ird(a,b,1,5)>0 && cmp_idr(2,6,c,d)>0);
  icset_d(x,y,2,6);
  CHECK(cmp_icd(x,y,1,5)>0 && cmp_idc(5,5,x,y)>0);
  CHECK(cmp_icr(x,y,c,d)>0 && cmp_irc(a,b,x,y)==0);
  CHECK(cmp_icz(x,y,low,high)>0 && cmp_izc(low,high,x,y)<0);
  CHECK(cmp_irz(a,b,low,high)>0 && cmp_izr(low,high,c,d)==0);
  icset_d(x,y,0,4);
  CHECK(cmp_izc(low,high,x,y)>0);
  irset_d(c,d,3,5);
  CHECK(cmp_irr(a,b,c,d)==0); /* same midpoint, different radii */
  icset_dddd(x,y,2,-4,6,0);
  icset_dddd(u,v,3,0,5,2);
  CHECK(cmp_icc(x,y,u,v)<0 && cmp_icc(u,v,x,y)>0);
  ccmp_set_abs_arg();
  CHECK(cmp_icc(x,y,u,v)>0); /* sqrt(20) > sqrt(17) */
  ccmp_set_real_imag();
  rmfree(a); rmfree(b); rmfree(c); rmfree(d);
  cmfree(x); cmfree(y); cmfree(u); cmfree(v);
}

static void exponents(void)
{
  rmulti **lo=rvec_allocate_prec(4,53), **hi=rvec_allocate_prec(4,128);
  int result[4]={0}, expected[]={4,-2,0,0};
  irset_d(lo[0],hi[0],4,12);
  irset_d(lo[1],hi[1],-0.25,-0.125);
  irset_d(lo[2],hi[2],-1,1);
  irset_d(lo[3],hi[3],0.5,0.5);
  irvec_get_exp(4,result,lo,hi);
  for(int i=0;i<4;i++){
    CHECK(irget_exp(lo[i],hi[i])==expected[i]);
    CHECK(result[i]==expected[i]);
  }
  mpfr_set_inf(hi[0],1);
  CHECK(irget_exp(lo[0],hi[0])==0);
  mpfr_set_nan(lo[0]);
  CHECK(irget_exp(lo[0],hi[0])==0);
  rvec_free(4,lo); rvec_free(4,hi);
}

static int matches(cmulti *x, double re, double im)
{
  return mpfr_number_p(C_R(x)) && mpfr_number_p(C_I(x)) &&
         mpfr_cmp_d(C_R(x),re)==0 && mpfr_cmp_d(C_I(x),im)==0;
}

static void rounding(void)
{
  cmulti *a=callocate_prec(128), *b=callocate_prec(128);
  cmulti *c=callocate_prec(53), *d=callocate_prec(53);
  icset_dddd(a,b,12.5,-8.75,15.75,-6.25);
  icintfloor_c(c,d,a,b);
  CHECK(matches(c,12,-9) && matches(d,15,-7));
  icintceil_c(c,d,a,b);
  CHECK(matches(c,13,-8) && matches(d,16,-6));
  icintround_c(c,d,a,b);
  CHECK(matches(c,13,-9) && matches(d,16,-6));
  icinttrunc_c(c,d,a,b);
  CHECK(matches(c,12,-8) && matches(d,15,-6));
  ictrunc10_c(c,d,a,b,1);
  CHECK(matches(c,10,-8) && matches(d,10,-6));
  ictrunc2_c(c,d,a,b,2);
  CHECK(matches(c,12,-8) && matches(d,12,-6));
  icset_d(a,b,12.5,15.75);
  ictrunc10_c(c,d,a,b,1);
  CHECK(matches(c,10,0) && matches(d,10,0));
  ictrunc2_c(c,d,a,b,2);
  CHECK(matches(c,12,0) && matches(d,12,0));
  cmfree(a); cmfree(b); cmfree(c); cmfree(d);
}

int main(void)
{
  comparisons();
  exponents();
  rounding();
  return failures!=0;
}
