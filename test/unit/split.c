/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
int main(void)
{
  strings *a=strings_split("  a,(b,c),d  ",",","(",")"," ");
  if(a->n!=3 || strcmp(a->str[1],"(b,c)") || strcmp(a->str[2],"d")) return 1;
  strings_del(a);
  a=strings_split_mask("  a(b(c)d)e  ","(",")"," ");
  if(a->n!=3 || strcmp(a->str[1],"b(c)d") || strcmp(a->str[2],"e")) return 2;
  strings_del(a);
  a=strings_split(" [] ",",",NULL,NULL," []");
  if(a->n) return 3;
  strings_del(a);
  a=strings_split_path("",NULL);
  if(a->n!=3 || *a->str[1]) return 4;
  strings_del(a);
  return 0;
}
