/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
int main(void)
{
  rmulti *x=libis_rallocate_prec(128);
  mpfr_set_ui(x,1,MPFR_RNDN);
  mpfr_div_ui(x,x,3,MPFR_RNDN);
  mpfr_printf("%.36Rg\n",x);
  /* The nearest 128-bit value to 1/3 has 3*x = 1 + 2^-129.
   * Use enough bits to evaluate this identity without rounding. */
  mpfr_t error;
  mpfr_init2(error,130);
  mpfr_mul_ui(error,x,3,MPFR_RNDN);
  mpfr_sub_ui(error,error,1,MPFR_RNDN);
  int ok=mpfr_get_prec(x)==128 && mpfr_number_p(x) &&
         mpfr_cmp_ui_2exp(error,1,-129)==0;
  mpfr_clear(error);
  libis_rmfree(x);
  return !ok;
}
