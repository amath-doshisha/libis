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
  rmulti *a=libis_rallocate_prec(53), *b=libis_rallocate_prec(128);
  rmulti *c=libis_rallocate_prec(128), *d=libis_rallocate_prec(53);
  cmulti *x=libis_callocate_prec(53), *y=libis_callocate_prec(128);
  cmulti *u=libis_callocate_prec(128), *v=libis_callocate_prec(53);
  dcomplex low={1,0}, high={5,0};
  libis_ccmp_set_real_imag();
  libis_irset_d(a,b,2,6);
  libis_irset_d(c,d,1,5);
  CHECK(libis_cmp_irr(a,b,c,d)>0 && libis_cmp_irr(c,d,a,b)<0);
  CHECK(libis_gt_irr(a,b,c,d) && !libis_eq_irr(a,b,c,d));
  CHECK(libis_cmp_ird(a,b,1,5)>0 && libis_cmp_idr(2,6,c,d)>0);
  libis_icset_d(x,y,2,6);
  CHECK(libis_cmp_icd(x,y,1,5)>0 && libis_cmp_idc(5,5,x,y)>0);
  CHECK(libis_cmp_icr(x,y,c,d)>0 && libis_cmp_irc(a,b,x,y)==0);
  CHECK(libis_cmp_icz(x,y,low,high)>0 && libis_cmp_izc(low,high,x,y)<0);
  CHECK(libis_cmp_irz(a,b,low,high)>0 && libis_cmp_izr(low,high,c,d)==0);
  libis_icset_d(x,y,0,4);
  CHECK(libis_cmp_izc(low,high,x,y)>0);
  libis_irset_d(c,d,3,5);
  CHECK(libis_cmp_irr(a,b,c,d)==0); /* same midpoint, different radii */
  libis_icset_dddd(x,y,2,-4,6,0);
  libis_icset_dddd(u,v,3,0,5,2);
  CHECK(libis_cmp_icc(x,y,u,v)<0 && libis_cmp_icc(u,v,x,y)>0);
  libis_ccmp_set_abs_arg();
  CHECK(libis_cmp_icc(x,y,u,v)>0); /* sqrt(20) > sqrt(17) */
  libis_ccmp_set_real_imag();
  libis_rmfree(a); libis_rmfree(b); libis_rmfree(c); libis_rmfree(d);
  libis_cmfree(x); libis_cmfree(y); libis_cmfree(u); libis_cmfree(v);
}

static void exponents(void)
{
  rmulti **lo=libis_rvec_allocate_prec(4,53), **hi=libis_rvec_allocate_prec(4,128);
  int result[4]={0}, expected[]={4,-2,0,0};
  libis_irset_d(lo[0],hi[0],4,12);
  libis_irset_d(lo[1],hi[1],-0.25,-0.125);
  libis_irset_d(lo[2],hi[2],-1,1);
  libis_irset_d(lo[3],hi[3],0.5,0.5);
  libis_irvec_get_mid_exp(4,result,lo,hi);
  for(int i=0;i<4;i++){
    CHECK(libis_irget_mid_exp(lo[i],hi[i])==expected[i]);
    CHECK(result[i]==expected[i]);
  }
  mpfr_set_inf(hi[0],1);
  CHECK(libis_irget_mid_exp(lo[0],hi[0])==0);
  mpfr_set_nan(lo[0]);
  CHECK(libis_irget_mid_exp(lo[0],hi[0])==0);
  libis_rvec_free(4,lo); libis_rvec_free(4,hi);
}

static int matches(cmulti *x, double re, double im)
{
  return mpfr_number_p(C_R(x)) && mpfr_number_p(C_I(x)) &&
         mpfr_cmp_d(C_R(x),re)==0 && mpfr_cmp_d(C_I(x),im)==0;
}

static void rounding(void)
{
  cmulti *a=libis_callocate_prec(128), *b=libis_callocate_prec(128);
  cmulti *c=libis_callocate_prec(53), *d=libis_callocate_prec(53);
  libis_icset_dddd(a,b,12.5,-8.75,15.75,-6.25);
  libis_icintfloor_c(c,d,a,b);
  CHECK(matches(c,12,-9) && matches(d,15,-7));
  libis_icintceil_c(c,d,a,b);
  CHECK(matches(c,13,-8) && matches(d,16,-6));
  libis_icintround_c(c,d,a,b);
  CHECK(matches(c,13,-9) && matches(d,16,-6));
  libis_icinttrunc_c(c,d,a,b);
  CHECK(matches(c,12,-8) && matches(d,15,-6));
  libis_ictrunc10_c(c,d,a,b,1);
  CHECK(matches(c,10,-8) && matches(d,10,-6));
  libis_ictrunc2_c(c,d,a,b,2);
  CHECK(matches(c,12,-8) && matches(d,12,-6));
  libis_icset_d(a,b,12.5,15.75);
  libis_ictrunc10_c(c,d,a,b,1);
  CHECK(matches(c,10,0) && matches(d,10,0));
  libis_ictrunc2_c(c,d,a,b,2);
  CHECK(matches(c,12,0) && matches(d,12,0));
  libis_cmfree(a); libis_cmfree(b); libis_cmfree(c); libis_cmfree(d);
}

static void radius(void)
{
  rmulti *lo=libis_rallocate_prec(53), *hi=libis_rallocate_prec(53);
  rmulti *r=libis_rallocate_prec(3);
  libis_irset_d(lo,hi,17,17);
  libis_irrad_r(r,lo,hi);
  CHECK(mpfr_zero_p(r));
  libis_irset_d(lo,hi,17,19);
  libis_irrad_r(r,lo,hi);
  CHECK(mpfr_number_p(r) && mpfr_cmp_ui(r,1)==0);
  mpfr_set_inf(lo,-1);
  libis_irrad_r(r,lo,hi);
  CHECK(mpfr_inf_p(r) && mpfr_sgn(r)>0);
  /* The width can overflow even though its half is finite. */
  mpfr_set_ui_2exp(hi,1,mpfr_get_emax()-1,MPFR_RNDN);
  mpfr_neg(lo,hi,MPFR_RNDN);
  libis_irrad_r(r,lo,hi);
  CHECK(mpfr_number_p(r) && mpfr_equal_p(r,hi));
  rmulti *center=libis_rallocate_prec(53);
  libis_irmat_center_radius(1,1,&center,1,&r,1,&lo,1,&hi,1);
  CHECK(mpfr_zero_p(center) && mpfr_equal_p(r,hi));
  libis_irvec_mid_rad_irvec(1,&center,&r,&lo,&hi);
  CHECK(mpfr_zero_p(center) && mpfr_equal_p(r,hi));
  cmulti **z=libis_cvec_allocate_prec(4,53);
  mpfr_set(C_R(z[0]),lo,MPFR_RNDN); mpfr_set(C_R(z[1]),hi,MPFR_RNDN);
  mpfr_set(C_I(z[0]),lo,MPFR_RNDN); mpfr_set(C_I(z[1]),hi,MPFR_RNDN);
  libis_icmat_center_radius(1,1,z+2,1,z+3,1,z,1,z+1,1);
  CHECK(mpfr_zero_p(C_R(z[2])) && mpfr_equal_p(C_R(z[3]),hi));
  CHECK(mpfr_zero_p(C_I(z[2])) && mpfr_equal_p(C_I(z[3]),hi));
  libis_icvec_mid_rad_icvec(1,z+2,z+3,z,z+1);
  CHECK(mpfr_zero_p(C_R(z[2])) && mpfr_equal_p(C_R(z[3]),hi));
  CHECK(mpfr_zero_p(C_I(z[2])) && mpfr_equal_p(C_I(z[3]),hi));
  libis_cvec_free(4,z); libis_rmfree(center);
  libis_rmfree(lo); libis_rmfree(hi); libis_rmfree(r);
}

static void midpoint_selection(void)
{
  rmulti **x=libis_rvec_allocate_prec(4,53);
  cmulti **z=libis_cvec_allocate_prec(4,53);
  rmulti *lo=libis_rallocate_prec(2), *hi=libis_rallocate_prec(2);
  cmulti *a=libis_callocate_prec(2), *b=libis_callocate_prec(2);
  libis_ccmp_set_real_imag();
  /* At two bits the first interval becomes [1,1.5] with midpoint 1.25. */
  for(int max=0;max<=1;max++){
    double u=max?1.125:1.1875, v=max?1.25:1.5, w=max?2.4375:2.625;
    libis_irset_d(x[0],x[2],u,v); libis_irset_d(x[1],x[3],0,w);
    libis_icset_d(z[0],z[2],u,v); libis_icset_d(z[1],z[3],0,w);
    if(max){
      libis_irmax_irvec(lo,hi,2,x,x+2);
      libis_icmax_icvec(a,b,2,z,z+2);
    }else{
      libis_irmin_irvec(lo,hi,2,x,x+2);
      libis_icmin_icvec(a,b,2,z,z+2);
    }
    CHECK(mpfr_zero_p(lo) && mpfr_cmp_ui(hi,3)==0);
    CHECK(matches(a,0,0) && matches(b,3,0));
  }
  libis_rvec_free(4,x); libis_cvec_free(4,z);
  libis_rmfree(lo); libis_rmfree(hi); libis_cmfree(a); libis_cmfree(b);
}

int main(void)
{
  comparisons();
  exponents();
  rounding();
  radius();
  midpoint_selection();
  return failures!=0;
}
