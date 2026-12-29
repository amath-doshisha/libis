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
  set_default_prec(bits);
  rmulti *one = rallocate(), *three = rallocate(), *lo = rallocate();
  rmulti *hi = rallocate(), *ref = rallocate();
  rset_d(one, 1);
  rset_d(three, 3);
  rdiv_rr(lo, one, three);
  mpfr_div_ui(ref, one, 3, MPFR_RNDN);
  check(bits, "1/3", lo, mpfr_get_prec(lo) == bits && mpfr_equal_p(lo, ref));
  irdiv_rr(lo, hi, one, one, three, three);
  mpfr_div_ui(ref, one, 3, MPFR_RNDD);
  check(bits, "lower_1/3", lo, mpfr_equal_p(lo, ref));
  mpfr_div_ui(ref, one, 3, MPFR_RNDU);
  check(bits, "upper_1/3", hi, mpfr_equal_p(hi, ref));
  rset_d(three, 2);
  rsqrt_r(lo, three);
  mpfr_sqrt_ui(ref, 2, MPFR_RNDN);
  check(bits, "sqrt2", lo, mpfr_equal_p(lo, ref));
  mpfr_set_ui_2exp(ref, 1, 1 - bits, MPFR_RNDN);
  radd_rr(lo, one, ref);
  rsub_rr(hi, lo, one);
  check(bits, "one_ulp", hi, mpfr_equal_p(hi, ref));

  cmulti *a = callocate(), *b = callocate(), *product = callocate();
  cset_dd(a, 2, 3);
  cset_dd(b, 4, -5);
  cmul_cc(product, a, b);
  check(bits, "complex_re", C_R(product), mpfr_cmp_ui(C_R(product), 23) == 0);
  check(bits, "complex_im", C_I(product), mpfr_cmp_ui(C_I(product), 2) == 0);
  cmfree(a);
  cmfree(b);
  cmfree(product);

  int info = -1;
  rmulti **matrix = rmat_allocate(2, 2), **rhs = rvec_allocate(2);
  rset_d(matrix[0], 3);
  rset_d(matrix[1], 1);
  rset_d(matrix[2], 1);
  rset_d(matrix[3], 2);
  rset_d(rhs[0], 5);
  rset_d(rhs[1], 5);
  rsolve(2, 1, rhs, 2, matrix, 2, &info);
  for (int i = 0; i < 2; ++i) {
    mpfr_sub_ui(lo, rhs[i], i + 1, MPFR_RNDN);
    check(bits, i ? "solve_y_error" : "solve_x_error", lo,
          info == 0 && mpfr_number_p(lo) && fabs(rget_d(lo)) <= ldexp(1, 5 - bits));
  }
  rmat_free(2, 2, matrix);
  rvec_free(2, rhs);
  rmfree(one);
  rmfree(three);
  rmfree(lo);
  rmfree(hi);
  rmfree(ref);
}

int main(void)
{
  run_precision(53);
  run_precision(128);
  run_precision(256);
  run_precision(512);
  return failures != 0;
}
