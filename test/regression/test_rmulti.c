/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

static int check_length(rmulti *x, int expected)
{
  int length=libis_rget_significand_bits(x);
  mpfr_printf("x=%0.40Rf\tlen=%d\t",x,length);
  libis_rput(x);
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
  libis_set_default_prec(bits);
  rmulti *x=libis_rallocate();
  int failed=libis_rget_prec(x)!=bits;
  libis_rset_nan(x);
  failed |= check_length(x,0) | !mpfr_nan_p(x);
  libis_rset_zero(x);
  failed |= check_length(x,0) | !mpfr_zero_p(x);
  libis_rset_one(x);
  failed |= check_length(x,1);
  libis_rneg_r(x,x);
  failed |= check_length(x,1);
  libis_rset_d(x,0.5);
  failed |= check_length(x,1);
  libis_rset_d(x,2);
  failed |= check_length(x,1);

  /* 1 + 2^(-i) is exact until the final tie rounds to even (1). */
  for(int i=1;i<=bits;i++){
    libis_rsub_rd(x,x,1);
    libis_rdiv_rd(x,x,2);
    libis_radd_rd(x,x,1);
    failed |= check_length(x,i<bits ? i+1 : 1);
  }
  failed |= !mpfr_number_p(x) || mpfr_cmp_ui(x,1)!=0;
  libis_rmfree(x);
  return failed;
}
