/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <limits.h>
#include <isys.h>
#include <GeneralHashFunctions.h>

/* Reference outputs from 7fdf340b, compiled with both plain-char modes. */
static const struct {
  const char *name;
  unsigned int (*run)(const char *);
  unsigned int expected[4];
} cases[] = {
#define ENTRY(fn, empty, key, abc, s, u) {#fn, fn, {empty, key, abc, CHAR_MIN < 0 ? s : u}}
    ENTRY(RSHash, 0u, 4097835502u, 2969643692u, 3969389249u, 1938703041u),
    ENTRY(JSHash, 1315423911u, 1651003062u, 446371745u, 446491503u, 445683967u),
    ENTRY(PJWHash, 0u, 126631744u, 26499u, 268394938u, 36938u),
    ENTRY(ELFHash, 0u, 126631744u, 26499u, 268394938u, 36938u),
    ENTRY(BKDRHash, 0u, 3153586616u, 1677554u, 4292770647u, 2230103u),
    ENTRY(SDBMHash, 0u, 3449571336u, 807794786u, 3237429147u, 1074200475u),
    ENTRY(DJBHash, 5381u, 729241521u, 193485963u, 193237662u, 193524894u),
    ENTRY(DEKHash, 0u, 2923964919u, 2083u, 31834u, 237498u),
    ENTRY(BPHash, 0u, 1726880944u, 1601891u, 2097114u, 2129882u),
    ENTRY(FNVHash, 0u, 3243095106u, 4082485056u, 2826972897u, 2826972897u),
    ENTRY(APHash, 2863311530u, 882643939u, 633864072u, 1641293053u, 2732972195u),
#undef ENTRY
};

int main(void)
{
  const char *inputs[] = {"", "abcdefghijklmnopqrstuvwxyz1234567890",
                          "abc\0ignored", "\x80\xffZ"};
  for (size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
    for (size_t j = 0; j < sizeof inputs / sizeof inputs[0]; ++j) {
      unsigned int actual = cases[i].run(inputs[j]);
      if (actual != cases[i].expected[j]) {
        fprintf(stderr, "%s input %u: got %u, expected %u\n",
                cases[i].name, (unsigned)j, actual, cases[i].expected[j]);
        return 1;
      }
    }
  }

  /* A collision must not hide the second definition or replace the first. */
  func_init();
  func_t *table = func_table();
  func_t *a = func_def("Aa", func_var1(0,1), 0, 0);
  func_t *b = func_def("BQ", func_var1(1,1), 0, 0);
  func_table_set(table, a);
  func_table_set(table, b);
  int failed = PJWHash("Aa") != PJWHash("BQ") ||
               func_table_find(table, "Aa") != a ||
               func_table_find(table, "BQ") != b ||
               func_table_find(table, "CA") != NULL;
  if (failed) fprintf(stderr, "PJWHash collision lookup failed\n");
  func_del(table);
  func_clear();
  return failed || func_new_del_check_sum() != 0;
}
