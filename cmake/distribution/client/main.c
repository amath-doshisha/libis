/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

int main(void)
{
    rmulti *x = rallocate_prec(128);
    rmulti *y = rallocate_prec(128);
    rmulti *delta = rallocate_prec(128);
    int ok = mpfr_set_str(x, "9007199254740993", 10, MPFR_RNDN) == 0 &&
             mpfr_set_str(y, "9007199254740992", 10, MPFR_RNDN) == 0;
    if (ok) {
        rsub_rr(delta, x, y);
        ok = mpfr_number_p(delta) && mpfr_cmp_ui(delta, 1) == 0;
        if (ok) mpfr_printf("difference = %.0Rf\n", delta);
    }
    rmfree(delta);
    rmfree(y);
    rmfree(x);
    return !ok;
}
