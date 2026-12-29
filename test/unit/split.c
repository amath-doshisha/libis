/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
int main(void)
{
  strings *a=libis_strings_split("  a,(b,c),d  ",",","(",")"," ");
  if(a->n!=3 || strcmp(a->str[1],"(b,c)") || strcmp(a->str[2],"d")) return 1;
  libis_strings_del(a);
  a=libis_strings_split_mask("  a(b(c)d)e  ","(",")"," ");
  if(a->n!=3 || strcmp(a->str[1],"b(c)d") || strcmp(a->str[2],"e")) return 2;
  libis_strings_del(a);
  a=libis_strings_split(" [] ",",",NULL,NULL," []");
  if(a->n) return 3;
  libis_strings_del(a);
  a=libis_strings_split_path("",NULL);
  if(a->n!=3 || *a->str[1]) return 4;
  libis_strings_del(a);
  if(libis_char_cmp(NULL,NULL)!=0 || !libis_char_eq(NULL,NULL) ||
     libis_char_cmp(NULL,"")>=0 || libis_char_cmp("",NULL)<=0) return 5;
  char *text=libis_char_clone("prefix abc  ");
  text=libis_char_renew(text,text+6," ");
  if(!text || strcmp(text,"abc")) return 6;
  text=libis_char_renew_sprintf(text,text+2,"%s",text);
  if(!text || strcmp(text,"ab")) return 7;
  libis_char_del(text);
  a=libis_strings_new(0);
  libis_strings_item_set(a,2,"  last ",NULL);
  libis_strings_item_set(a,2,libis_strings_at(a,2)," ");
  if(libis_strings_index(a,"last")!=2 || libis_strings_at(a,-1) ||
     libis_strings_at(a,3) || libis_strings_index(a,NULL)!=-1) return 8;
  strings *copy=libis_strings_new_clone(a);
  if(libis_strings_cmp(a,copy)) return 9;
  libis_strings_del(copy);
  libis_strings_item_replace(a,1,libis_strings_new(0));
  if(a->n!=2 || libis_strings_index(a,"last")!=1) return 10;
  libis_strings_item_replace(a,0,a);
  libis_strings_item_replace(a,-1,libis_strings_split("a,b",",",NULL,NULL,NULL));
  libis_strings_item_replace(a,4,libis_strings_split("c,d",",",NULL,NULL,NULL));
  if(a->n!=6 || libis_strings_index(a,"b")!=1 || libis_strings_index(a,"last")!=3 ||
     libis_strings_index(a,"d")!=5) return 11;
  libis_strings_resize(a,0);
  if(a->n || a->str) return 12;
  libis_strings_del(a);
  a=libis_strings_split_path("dir/plain","dat");
  if(strcmp(a->str[1],"plain") || *a->str[2]) return 13;
  libis_strings_del(a);
  a=libis_strings_split_path("dir/file.txt","dat");
  if(strcmp(a->str[1],"file.txt") || *a->str[2]) return 14;
  libis_strings_del(a);
  a=libis_strings_split_number("12 34,5.6e-7+8i");
  if(a->n!=4 || strcmp(a->str[0],"12") || strcmp(a->str[1],"34") ||
     strcmp(a->str[2],"5.6e-7") || strcmp(a->str[3],"+8")) return 15;
  libis_strings_del(a);
  a=libis_strings_split_number("");
  if(a->n) return 16;
  libis_strings_del(a);
  if(libis_str_match("abc","",NULL,NULL) || libis_str_match("abc","^*",NULL,NULL) ||
     libis_str_match("abc","^+",NULL,NULL) || !libis_str_match("abc","^%A%I*$",NULL,NULL)) return 17;
  a=libis_strings_split_complex_interval_parts("[I,j]");
  if(a->n!=4 || !libis_char_eq(a->str[0],"0") || !libis_char_eq(a->str[1],"1") ||
     !libis_char_eq(a->str[2],"0") || !libis_char_eq(a->str[3],"1")) return 18;
  libis_strings_del(a);
  /* Overlapping starts, alternate repetition lengths and terminal anchors. */
  if(!libis_str_match("aab","ab",NULL,NULL)) return 19;
  if(!libis_str_match("aba","a$",NULL,NULL)) return 20;
  if(!libis_str_match("aaa","^a+a$",NULL,NULL)) return 21;
  if(libis_str_match("b","a+",NULL,NULL)) return 22;
  if(!libis_str_match("baa","a+",NULL,NULL)) return 23;
  if(!libis_str_match("a(b+c)","^a%(%m+%)$","(",")")) return 24;
  if(libis_str_match("a(b+c)","%+","(",")")) return 25;
  if(!libis_str_match("+","^%+$",NULL,NULL)) return 26;
  if(!libis_str_match("","^$",NULL,NULL)) return 27;
  if(libis_str_match("abc","^^abc",NULL,NULL)) return 28;
  return 0;
}
