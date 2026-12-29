/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>

/* Exact dyadic reference endpoints, independent of the implementation. */
static const struct { double lo, hi; int n; double lower, upper; } cases[] = {
  {-0.5, -0.25, 2, 0.0625, 0.25},
  {-3, -2, 4, 16, 81},
  {-2, -1, 3, -8, -1},
  {-3, 2, 2, 0, 9},
  {-2, 0, 2, 0, 4},
  {1, 3, 2, 1, 9},
  {-2, -1, -2, 0.25, 1},
  {-2, -1, -3, -1, -0.125},
  {1, 2, 0, 1, 1},
  {-1, -1, INT_MIN, 1, 1}
};

int main(int argc, char **argv)
{
  if(argc!=2) return 2;
  int bits=atoi(argv[1]), failed=0;
  libis_set_default_prec(bits);
  rmulti **v=libis_rvec_allocate(4);
  for(size_t i=0;i<sizeof(cases)/sizeof(cases[0]);++i){
    for(int j=2;j>=0;j-=2){
      libis_irset_d(v[0],v[1],cases[i].lo,cases[i].hi);
      libis_irpow_ri(v[j],v[j+1],v[0],v[1],cases[i].n);
      if(!mpfr_number_p(v[j]) || !mpfr_number_p(v[j+1]) ||
         mpfr_cmp_d(v[j],cases[i].lower) || mpfr_cmp_d(v[j+1],cases[i].upper)){
        mpfr_printf("bits=%d case=%d inplace=%d result=[%Rg,%Rg]\n",
                    bits,(int)i,j==0,v[j],v[j+1]);
        failed=1;
      }
    }
  }
  /* Rational reference checks the direction of rounding for a reciprocal. */
  mpq_t third;
  mpq_init(third);
  mpq_set_ui(third,1,3);
  libis_irset_d(v[0],v[1],3,3);
  libis_irpow_ri(v[0],v[1],v[0],v[1],-1);
  if(!mpfr_number_p(v[0]) || !mpfr_number_p(v[1]) ||
     mpfr_cmp_q(v[0],third)>=0 || mpfr_cmp_q(v[1],third)<=0) failed=1;
  mpq_clear(third);
  libis_irset_d(v[0],v[1],-1,1);
  libis_irpow_ri(v[0],v[1],v[0],v[1],-2);
  if(!mpfr_nan_p(v[0]) || !mpfr_nan_p(v[1])) failed=1;
  for(int sign=-1;sign<=1;sign++){
    libis_irset_d(v[0],v[1],sign,sign);
    libis_irset_d(v[2],v[3],-1,1);
    libis_irdiv_rr(v[0],v[1],v[0],v[1],v[2],v[3]);
    if(!mpfr_nan_p(v[0]) || !mpfr_nan_p(v[1])) failed=1;
  }
  /* x^2 underflows in this range but x^(-2) is exactly representable. */
  mpfr_exp_t emin=mpfr_get_emin();
  if(mpfr_set_emin(-8)) failed=1;
  libis_irset_d(v[0],v[1],0.03125,0.03125);
  libis_irpow_ri(v[0],v[1],v[0],v[1],-2);
  if(mpfr_set_emin(emin)) failed=1;
  if(!mpfr_number_p(v[0]) || !mpfr_number_p(v[1]) ||
     mpfr_cmp_ui(v[0],1024) || mpfr_cmp_ui(v[1],1024)) failed=1;
  libis_rvec_free(4,v);
  return failed;
}
