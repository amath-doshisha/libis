/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

int main(void)
{
    rmulti *x = libis_rallocate_prec(128);
    rmulti *y = libis_rallocate_prec(128);
    rmulti *delta = libis_rallocate_prec(128);
    int ok = mpfr_set_str(x, "9007199254740993", 10, MPFR_RNDN) == 0 &&
             mpfr_set_str(y, "9007199254740992", 10, MPFR_RNDN) == 0;
    if (ok) {
        libis_rsub_rr(delta, x, y);
        ok = mpfr_number_p(delta) && mpfr_cmp_ui(delta, 1) == 0;
        if (ok) mpfr_printf("difference = %.0Rf\n", delta);
    }
    libis_rmfree(delta);
    libis_rmfree(y);
    libis_rmfree(x);
    return !ok;
}
