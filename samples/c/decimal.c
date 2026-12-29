/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

/* Adjacent integers above 2^53 can round to the same binary64 value. */
int main(void)
{
  rmulti *a = rallocate_prec(128);
  rmulti *b = rallocate_prec(128);
  rmulti *difference = rallocate_prec(128);

  /* Parse at the destination precision, without an intermediate double. */
  int ok = mpfr_set_str(a, "9007199254740993", 10, MPFR_RNDN) == 0 &&
           mpfr_set_str(b, "9007199254740992", 10, MPFR_RNDN) == 0;
  if (ok) {
    rsub_rr(difference, a, b);
    mpfr_printf("%.0Rf - %.0Rf = %.0Rf\n", a, b, difference);
    ok = mpfr_number_p(difference) && mpfr_cmp_ui(difference, 1) == 0;
  }
  rmfree(difference);
  rmfree(b);
  rmfree(a);
  return !ok;
}
