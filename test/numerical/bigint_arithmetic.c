/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <limits.h>

/* Compare the stored numerator and denominator directly, including signs. */
static int check(bigint *x, long num, long den, const char *operation)
{
  if(mpfr_number_p(x->num) && mpfr_number_p(x->den) &&
     mpfr_cmp_si(x->num,num)==0 && mpfr_cmp_si(x->den,den)==0) return 0;
  fprintf(stderr,"%s: expected %ld/%ld\n",operation,num,den);
  return 1;
}

int main(void)
{
  bigint *a=libis_bigint_allocate_int(6,-8), *b=libis_bigint_allocate_str("10","15");
  bigint *c=libis_bigint_allocate();
  int failed=check(a,-3,4,"negative denominator") | check(b,2,3,"reduction");
  libis_bigint_add(c,a,b);
  failed |= check(c,-1,12,"addition");
  libis_bigint_sub(c,a,b);
  failed |= check(c,-17,12,"subtraction");
  libis_bigint_mul(c,a,b);
  failed |= check(c,-1,2,"multiplication");
  libis_bigint_div(c,a,b);
  failed |= check(c,-9,8,"division");
  libis_bigint_pow_n(c,a,0);
  failed |= check(c,1,1,"zero exponent");
  libis_bigint_pow_n(c,a,1);
  failed |= check(c,-3,4,"first power");
  libis_bigint_pow_n(a,a,-3);
  failed |= check(a,-64,27,"in-place negative power");
  libis_bigint_inv(b,b);
  failed |= check(b,3,2,"in-place inverse");
  libis_bigint_sub(c,c,c);
  failed |= check(c,0,1,"self subtraction");
  libis_bigint_set_int(a,-1,1);
  libis_bigint_pow_n(a,a,INT_MIN);
  failed |= check(a,1,1,"INT_MIN power");
  libis_bigint_set_int(a,-42,1);
  libis_rgcd_rr(b->num,a->num,c->num);
  if(mpfr_cmp_ui(b->num,42)) return 2;
  libis_rset_i(c->num,18);
  libis_rgcd_rr(b->num,a->num,c->num);
  if(mpfr_cmp_ui(b->num,6)) return 3;
  libis_bigint_set_int(c,1,0);
  libis_bigint_normalize(c);
  if(!libis_bigint_is_inf(c) || libis_bigint_is_integer(c)) return 4;
  libis_bigint_inv(c,c);
  failed |= check(c,0,1,"inverse of infinity");
  /* Check raw pairs before normalization as well as canonical values. */
  for(int i=0;i<3;i++){
    if(i==0){
      mpfr_set_zero(c->num,1);
      mpfr_set_zero(c->den,1);
    }else{
      mpfr_set_inf(c->num,1);
      mpfr_set_inf(c->den,i==1 ? 1 : -1);
    }
    if(!libis_bigint_is_nan(c) || libis_bigint_is_inf(c) ||
       libis_bigint_is_zero(c) || libis_bigint_is_one(c) ||
       libis_bigint_is_neg_one(c)) return 5+i;
  }
  mpfr_set_si(c->num,-7,MPFR_RNDN);
  if(!libis_bigint_is_zero(c) || libis_bigint_is_inf(c)) return 8;
  mpfr_set_zero(c->den,1);
  if(!libis_bigint_is_inf(c) || libis_bigint_is_zero(c)) return 9;
  mpfr_set_si(c->den,7,MPFR_RNDN);
  if(!libis_bigint_is_neg_one(c) || libis_bigint_is_one(c)) return 10;
  mpfr_set_si(c->den,-7,MPFR_RNDN);
  if(!libis_bigint_is_one(c) || libis_bigint_is_neg_one(c)) return 11;
  libis_bigint_free(a);
  libis_bigint_free(b);
  libis_bigint_free(c);
  return failed;
}
