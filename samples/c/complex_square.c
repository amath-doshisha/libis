/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

/* (2 + 3i)^2 = (4 - 9) + 12i. Both parts are exactly representable. */
int main(void)
{
  cmulti *z = callocate_prec(128);
  cmulti *square = callocate_prec(128);
  cset_dd(z, 2, 3);
  cmul_cc(square, z, z);

  mpfr_printf("(2 + 3i)^2 = %Rg %+Rg i\n", C_R(square), C_I(square));
  int ok = mpfr_number_p(C_R(square)) && mpfr_number_p(C_I(square)) &&
           mpfr_cmp_si(C_R(square), -5) == 0 && mpfr_cmp_ui(C_I(square), 12) == 0;
  cmfree(square);
  cmfree(z);
  return !ok;
}
