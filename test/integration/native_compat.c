/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/* Build against both releases, then run write and read in a scratch directory.
 * Uses only the legacy public interface so the writer and reader can differ. */
#include <isys.h>
#include <limits.h>
#include <stdint.h>
#include <string.h>
#define CHECK(c) do { if(!(c)){fprintf(stderr,"failure at %d\n",__LINE__);return 1;} }while(0)
enum { ROWS=7, COLS=11, N=ROWS*COLS };
static void initialize(rmulti *x,int i)
{
  int bits[COLS]={2,53,63,64,65,127,128,129,256,512,1024};
  mpfr_set_prec(x,bits[i/ROWS]);
  switch(i%ROWS){
  case 0: case 1: mpfr_set_zero(x,i%ROWS?-1:1); break;
  case 2: case 3: mpfr_set_inf(x,i%ROWS==3?-1:1); break;
  case 4: mpfr_set_nan(x); break;
  default:
    mpfr_set_si(x,i%ROWS==5?1:-1,MPFR_RNDN);
    mpfr_div_ui(x,x,3,MPFR_RNDN);
    mpfr_mul_2si(x,x,i%ROWS==5?4096:-4096,MPFR_RNDN);
  }
}
static int same(rmulti *x,rmulti *y)
{
  if(mpfr_get_prec(x)!=mpfr_get_prec(y)) return 0;
  if(mpfr_nan_p(x)) return mpfr_nan_p(y);
  return mpfr_equal_p(x,y) && mpfr_signbit(x)==mpfr_signbit(y);
}
int main(int argc,char **argv)
{
  uint16_t one=1;
  printf("byte=%d endian=%s int=%zu prec=%zu sign=%zu exp=%zu limb=%zu usable=%d\n",
         CHAR_BIT,*(unsigned char *)&one?"little":"big",sizeof(int),sizeof(mpfr_prec_t),
         sizeof(mpfr_sign_t),sizeof(mpfr_exp_t),sizeof(mp_limb_t),GMP_NUMB_BITS);
  CHECK(argc==1 || (argc==2 && (!strcmp(argv[1],"write") || !strcmp(argv[1],"read"))));
  rmulti **r=libis_rvec_allocate(N);
  cmulti **c=libis_cvec_allocate(N);
  for(int i=0;i<N;i++){
    initialize(r[i],i);
    initialize(C_R(c[i]),i);
    initialize(C_I(c[i]),N-i-1);
  }
  if(argc==1 || !strcmp(argv[1],"write")){
    libis_rvec_bin_save(N,r,"native-rvec.bin");
    libis_cvec_bin_save(N,c,"native-cvec.bin");
    libis_rmat_bin_save(ROWS,COLS,r,ROWS,"native-rmat.bin");
    libis_cmat_bin_save(ROWS,COLS,c,ROWS,"native-cmat.bin");
  }
  if(argc==1 || !strcmp(argv[1],"read")){
    for(int matrix=0;matrix<=1;matrix++){
      int m=1,n=0;
      rmulti **a=matrix?libis_rmat_bin_load(&m,&n,"native-rmat.bin"):libis_rvec_bin_load(&n,"native-rvec.bin");
      CHECK(a && m==(matrix?ROWS:1) && n==(matrix?COLS:N));
      m=1; n=0;
      cmulti **b=matrix?libis_cmat_bin_load(&m,&n,"native-cmat.bin"):libis_cvec_bin_load(&n,"native-cvec.bin");
      CHECK(b && m==(matrix?ROWS:1) && n==(matrix?COLS:N));
      for(int i=0;i<N;i++){
        CHECK(same(r[i],a[i]));
        CHECK(same(C_R(c[i]),C_R(b[i])) && same(C_I(c[i]),C_I(b[i])));
      }
      libis_rvec_free(N,a); libis_cvec_free(N,b);
    }
    puts("4 containers, 462 MPFR records PASS");
  }
  if(argc==1){
    CHECK(!remove("native-rvec.bin") && !remove("native-cvec.bin"));
    CHECK(!remove("native-rmat.bin") && !remove("native-cmat.bin"));
  }
  libis_rvec_free(N,r); libis_cvec_free(N,c);
  return 0;
}
