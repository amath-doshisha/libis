/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

static int check_length(rmulti *x, int expected)
{
  int length=rget_length(x);
  mpfr_printf("x=%0.40Rf\tlen=%d\t",x,length);
  rput(x);
  if(length==expected) return 0;
  fprintf(stderr,"rget_length: expected %d, got %d\n",expected,length);
  return 1;
}

int main(int argc, const char *argv[])
{
  if(argc>1){
    int help=argc==2 && (!strcmp(argv[1],"--h") || !strcmp(argv[1],"--help") || !strcmp(argv[1],"-h"));
    fprintf(help ? stdout : stderr,"Usage: test_rmulti\n");
    return help ? 0 : 1;
  }

  const int bits=128;
  set_default_prec(bits);
  rmulti *x=rallocate();
  int failed=rget_prec(x)!=bits;
  rset_nan(x);
  failed |= check_length(x,0) | !mpfr_nan_p(x);
  rset_zero(x);
  failed |= check_length(x,0) | !mpfr_zero_p(x);
  rset_one(x);
  failed |= check_length(x,1);
  rneg_r(x,x);
  failed |= check_length(x,1);
  rset_d(x,0.5);
  failed |= check_length(x,1);
  rset_d(x,2);
  failed |= check_length(x,1);

  /* 1 + 2^(-i) is exact until the final tie rounds to even (1). */
  for(int i=1;i<=bits;i++){
    rsub_rd(x,x,1);
    rdiv_rd(x,x,2);
    radd_rd(x,x,1);
    failed |= check_length(x,i<bits ? i+1 : 1);
  }
  failed |= !mpfr_number_p(x) || mpfr_cmp_ui(x,1)!=0;
  rmfree(x);
  return failed;
}
