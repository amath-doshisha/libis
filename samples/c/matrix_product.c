/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

/* Multiply [1 2 3; 4 5 6] by [7 8; 9 10; 11 12].
 * Store each column contiguously. The leading dimension is the column stride. */
int main(void)
{
  const int rows = 2, inner = 3, cols = 2;
  double a[] = {1, 4, 2, 5, 3, 6};
  double b[] = {7, 9, 11, 8, 10, 12};
  double c[4] = {0};
  const double expected[] = {58, 139, 64, 154};

  libis_dmat_mmul_dmat_dmat(rows, inner, cols, c, rows, a, rows, b, inner);
  for (int i = 0; i < rows; ++i) {
    for (int j = 0; j < cols; ++j) {
      int index = i + rows * j;
      printf("%g%c", c[index], j + 1 == cols ? '\n' : ' ');
      if (c[index] != expected[index]) return 1;
    }
  }
  return 0;
}
