/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <math.h>

static int failures;

static void check(int bits, const char *label, rmulti *value, int ok)
{
  printf("%d\t%s\t%s\t", bits, label, ok ? "PASS" : "FAIL");
  mpfr_printf("%Ra\n", value);
  if (!ok) ++failures;
}

static void run_precision(int bits)
{
  libis_set_default_prec(bits);
  rmulti *one = libis_rallocate(), *three = libis_rallocate(), *lo = libis_rallocate();
  rmulti *hi = libis_rallocate(), *ref = libis_rallocate();
  libis_rset_d(one, 1);
  libis_rset_d(three, 3);
  libis_rdiv_rr(lo, one, three);
  mpfr_div_ui(ref, one, 3, MPFR_RNDN);
  check(bits, "1/3", lo, mpfr_get_prec(lo) == bits && mpfr_equal_p(lo, ref));
  libis_irdiv_rr(lo, hi, one, one, three, three);
  mpfr_div_ui(ref, one, 3, MPFR_RNDD);
  check(bits, "lower_1/3", lo, mpfr_equal_p(lo, ref));
  mpfr_div_ui(ref, one, 3, MPFR_RNDU);
  check(bits, "upper_1/3", hi, mpfr_equal_p(hi, ref));
  libis_rset_d(three, 2);
  libis_rsqrt_r(lo, three);
  mpfr_sqrt_ui(ref, 2, MPFR_RNDN);
  check(bits, "sqrt2", lo, mpfr_equal_p(lo, ref));
  mpfr_set_ui_2exp(ref, 1, 1 - bits, MPFR_RNDN);
  libis_radd_rr(lo, one, ref);
  libis_rsub_rr(hi, lo, one);
  check(bits, "one_ulp", hi, mpfr_equal_p(hi, ref));

  cmulti *a = libis_callocate(), *b = libis_callocate(), *product = libis_callocate();
  libis_cset_dd(a, 2, 3);
  libis_cset_dd(b, 4, -5);
  libis_cmul_cc(product, a, b);
  check(bits, "complex_re", C_R(product), mpfr_cmp_ui(C_R(product), 23) == 0);
  check(bits, "complex_im", C_I(product), mpfr_cmp_ui(C_I(product), 2) == 0);
  libis_cmfree(a);
  libis_cmfree(b);
  libis_cmfree(product);

  int info = -1;
  rmulti **matrix = libis_rmat_allocate(2, 2), **rhs = libis_rvec_allocate(2);
  libis_rset_d(matrix[0], 3);
  libis_rset_d(matrix[1], 1);
  libis_rset_d(matrix[2], 1);
  libis_rset_d(matrix[3], 2);
  libis_rset_d(rhs[0], 5);
  libis_rset_d(rhs[1], 5);
  libis_rsolve(2, 1, rhs, 2, matrix, 2, &info);
  for (int i = 0; i < 2; ++i) {
    mpfr_sub_ui(lo, rhs[i], i + 1, MPFR_RNDN);
    check(bits, i ? "solve_y_error" : "solve_x_error", lo,
          info == 0 && mpfr_number_p(lo) && fabs(libis_rget_d(lo)) <= ldexp(1, 5 - bits));
  }
  libis_rmat_free(2, 2, matrix);
  libis_rvec_free(2, rhs);
  libis_rmfree(one);
  libis_rmfree(three);
  libis_rmfree(lo);
  libis_rmfree(hi);
  libis_rmfree(ref);
}

int main(void)
{
  run_precision(53);
  run_precision(128);
  run_precision(256);
  run_precision(512);
  return failures != 0;
}
