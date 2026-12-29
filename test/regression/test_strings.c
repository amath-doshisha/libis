/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

static const struct {
  char *input;
  const char *part[4];
} cases[]={
  {"[1+2i,-3-4i]", {"1","+2","-3","-4"}},
  {"[1+i,-1-i]", {"1","1","-1","-1"}},
  {"[i,-1]", {"0","1","-1","0"}},
  {"1+2i", {"1","+2",NULL,NULL}},
  {"2i", {"0","2",NULL,NULL}},
  {"i", {"0","1",NULL,NULL}},
  {"[i,i]", {"0","1","0","1"}},
  {"[-i,+i]", {"0","-1","0","1"}},
  {"[2-i,2+i]", {"2","-1","2","1"}},
  {"[2.345-3.4567i,-5.7890+6.7890i]", {"2.345","-3.4567","-5.7890","+6.7890"}},
  {"[0,-5.7890+6.7890i]", {"0","0","-5.7890","+6.7890"}},
  /* Repeat the same input as in the saved regression output. */
  {"[0,-5.7890+6.7890i]", {"0","0","-5.7890","+6.7890"}},
  {"[2.345e12-3.4567e-12i,-5.7890e+34+6.7890e-24i]",
   {"2.345e12","-3.4567e-12","-5.7890e+34","+6.7890e-24"}},
  {"[-3.4567e-12i,6.7890e-24i]", {"0","-3.4567e-12","0","6.7890e-24"}}
};

int main(int argc, char **argv)
{
  char *input=argc>1 ? argv[1] : "1234567890";
  printf("s=%s\n",input);
  strings *list=libis_strings_split_number(input);
  if(!list) return 1;
  int failed=argc==1 && (list->n!=1 || !list->str[0] || strcmp(list->str[0],input));
  libis_strings_print(list);
  putchar('\n');
  libis_strings_del(list);

  for(size_t i=0;i<sizeof cases/sizeof cases[0];i++){
    printf("s=%s\n",cases[i].input);
    list=libis_strings_split_complex_interval_parts(cases[i].input);
    if(!list) return 1;
    libis_strings_print(list);
    putchar('\n');
    if(list->n!=4) failed=1;
    else for(int j=0;j<4;j++){
      const char *want=cases[i].part[j], *got=list->str[j];
      if(want ? (!got || strcmp(want,got)) : got!=NULL){
        fprintf(stderr,"%s: unexpected field %d\n",cases[i].input,j);
        failed=1;
      }
    }
    libis_strings_del(list);
  }
  return failed;
}
