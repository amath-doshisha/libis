/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
int main(void)
{
  rmulti *lo=rallocate_prec(53),*hi=rallocate_prec(128);
  irset_d(lo,hi,-3,-2);
  /* The lower and upper endpoints keep their own precision in place. */
  irpow_r(lo,hi,lo,hi,4);
  mpfr_printf("[%Rg, %Rg]\n",lo,hi);
  int ok=rget_prec(lo)==53 && rget_prec(hi)==128 &&
         mpfr_number_p(lo) && mpfr_number_p(hi) &&
         !mpfr_cmp_ui(lo,16) && !mpfr_cmp_ui(hi,81);
  rmfree(lo); rmfree(hi);
  return !ok;
}
