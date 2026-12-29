/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
int main(void)
{
  rmulti *lo=libis_rallocate_prec(53),*hi=libis_rallocate_prec(128);
  libis_irset_d(lo,hi,-3,-2);
  /* The lower and upper endpoints keep their own precision in place. */
  libis_irpow_ri(lo,hi,lo,hi,4);
  mpfr_printf("[%Rg, %Rg]\n",lo,hi);
  int ok=libis_rget_prec(lo)==53 && libis_rget_prec(hi)==128 &&
         mpfr_number_p(lo) && mpfr_number_p(hi) &&
         !mpfr_cmp_ui(lo,16) && !mpfr_cmp_ui(hi,81);
  libis_rmfree(lo); libis_rmfree(hi);
  return !ok;
}
