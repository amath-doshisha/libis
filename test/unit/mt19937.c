/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <stdio.h>
#include <mt19937ar.h>

static int check(const char *method, const unsigned long *expected, size_t count)
{
  for (size_t i = 0; i < count; ++i) {
    unsigned long actual = genrand_int32();
    if (actual != expected[i]) {
      fprintf(stderr, "%s[%u]: got %lu, expected %lu\n",
              method, (unsigned)i, actual, expected[i]);
      return 1;
    }
  }
  return 0;
}

int main(void)
{
  /* Reference prefixes for the default seed and MT19937 example key. */
  const unsigned long seeded[] = {
    3499211612UL, 581869302UL, 3890346734UL, 3586334585UL, 545404204UL
  };
  unsigned long key[] = {0x123UL, 0x234UL, 0x345UL, 0x456UL};
  const unsigned long keyed[] = {
    1067595299UL, 955945823UL, 477289528UL, 4107218783UL, 4228976476UL
  };
  init_genrand(5489UL);
  if (check("seed", seeded, sizeof seeded / sizeof seeded[0])) return 1;
  init_by_array(key, 4);
  return check("array", keyed, sizeof keyed / sizeof keyed[0]);
}
