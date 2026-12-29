/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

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
  bigint *a=bigint_allocate_int(6,-8), *b=bigint_allocate_str("10","15");
  bigint *c=bigint_allocate();
  int failed=check(a,-3,4,"negative denominator") | check(b,2,3,"reduction");
  bigint_add(c,a,b);
  failed |= check(c,-1,12,"addition");
  bigint_sub(c,a,b);
  failed |= check(c,-17,12,"subtraction");
  bigint_mul(c,a,b);
  failed |= check(c,-1,2,"multiplication");
  bigint_div(c,a,b);
  failed |= check(c,-9,8,"division");
  bigint_pow_n(c,a,0);
  failed |= check(c,1,1,"zero exponent");
  bigint_pow_n(c,a,1);
  failed |= check(c,-3,4,"first power");
  bigint_pow_n(a,a,-3);
  failed |= check(a,-64,27,"in-place negative power");
  bigint_inv(b,b);
  failed |= check(b,3,2,"in-place inverse");
  bigint_sub(c,c,c);
  failed |= check(c,0,1,"self subtraction");
  bigint_free(a);
  bigint_free(b);
  bigint_free(c);
  return failed;
}
