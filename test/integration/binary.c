/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <setjmp.h>
#include <limits.h>
#define CHECK(c) do { if(!(c)){fprintf(stderr,"line %d: %s\n",__LINE__,#c);return 1;} }while(0)

static jmp_buf failure;
static void caught(const char *function,int line)
{
  (void)function; (void)line;
  longjmp(failure,1);
}

/* The legacy interface expands the fixed format once. All eleven
 * conversions must use the resulting path verbatim. */
static int conversions(char *path)
{
  double a[]={-3,9,4,8};
  int m=0,n=0;
  libis_dmat_bin_save(2,2,a,2,"%s",path);
  dcomplex *z=libis_zmat_bin_load(&m,&n,"%s",path);
  CHECK(z && m==2 && n==2 && Z_R(z[1])==9 && Z_I(z[1])==0);
  rmulti **r=libis_rmat_bin_load(&m,&n,"%s",path);
  CHECK(r && mpfr_cmp_d(r[2],4)==0);
  cmulti **c=libis_cmat_bin_load(&m,&n,"%s",path);
  CHECK(c && !mpfr_cmp_d(C_R(c[3]),8));
  libis_cmat_free(m,n,c);
  Z_I(z[2])=-7;
  libis_zmat_bin_save(m,n,z,m,"%s",path);
  c=libis_cmat_bin_load(&m,&n,"%s",path);
  CHECK(c && !mpfr_cmp_d(C_R(c[2]),4) && !mpfr_cmp_d(C_I(c[2]),-7));
  libis_cmat_free(m,n,c);
  libis_rmat_bin_save(m,n,r,m,"%s",path);
  c=libis_cmat_bin_load(&m,&n,"%s",path);
  CHECK(c && !mpfr_cmp_d(C_R(c[0]),-3));
  libis_cmat_free(m,n,c); libis_rmat_free(m,n,r); libis_zmat_free(z);
  libis_dvec_bin_save(4,a,"%s",path);
  z=libis_zvec_bin_load(&n,"%s",path);
  CHECK(z && n==4 && Z_R(z[2])==4 && Z_I(z[2])==0);
  r=libis_rvec_bin_load(&n,"%s",path);
  CHECK(r && !mpfr_cmp_d(r[3],8));
  c=libis_cvec_bin_load(&n,"%s",path);
  CHECK(c && !mpfr_cmp_d(C_R(c[1]),9));
  libis_cvec_free(n,c); libis_rvec_free(n,r);
  Z_I(z[2])=-7;
  libis_zvec_bin_save(n,z,"%s",path);
  r=libis_rvec_bin_load(&n,"%s",path);
  CHECK(r && !mpfr_cmp_d(r[0],-3));
  c=libis_cvec_bin_load(&n,"%s",path);
  CHECK(c && !mpfr_cmp_d(C_R(c[2]),4) && !mpfr_cmp_d(C_I(c[2]),-7));
  libis_cvec_free(n,c); libis_zvec_free(z);
  libis_rvec_bin_save(n,r,"%s",path);
  c=libis_cvec_bin_load(&n,"%s",path);
  CHECK(c && !mpfr_cmp_d(C_R(c[3]),8));
  libis_cvec_free(n,c); libis_rvec_free(n,r);
  CHECK(!remove(path));
  return 0;
}
int main(int argc,char **argv)
{
  CHECK(argc==2);
  if(!strcmp(argv[1],"paths")){
    char *paths[]={"libis-plain.bin","libis-100%%-test.bin","libis-%s-%d-%n.bin","libis-end%"};
    for(size_t i=0;i<sizeof paths/sizeof *paths;i++){
      CHECK(!conversions(paths[i]));
      int m=2,n=2;
      CHECK(!libis_cmat_bin_load(&m,&n,"%s",paths[i]) && !m && !n);
      n=4;
      CHECK(!libis_cvec_bin_load(&n,"%s",paths[i]) && !n);
    }
    return 0;
  }
  libis_set_error_handler(caught);
  if(!strcmp(argv[1],"invalid")){
    FILE *f=tmpfile();
    CHECK(f);
    mpfr_prec_t p=53;
    mpfr_sign_t s=0;
    mpfr_exp_t e=1;
    mp_limb_t limbs[2]={0,0};
    fwrite(&p,sizeof p,1,f); fwrite(&s,sizeof s,1,f);
    fwrite(&e,sizeof e,1,f); fwrite(limbs,sizeof limbs,1,f);
    rewind(f);
    if(!setjmp(failure)){rmulti *x=libis_rbin_load(f); libis_rmfree(x); fclose(f); return 1;}
    fclose(f); return 0;
  }
  if(!strcmp(argv[1],"write")){
    FILE *f=fopen("write-test.bin","wb");
    CHECK(f); fclose(f);
    f=fopen("write-test.bin","rb");
    CHECK(f);
    rmulti *x=libis_rallocate_prec(53);
    mpfr_set_ui(x,1,MPFR_RNDN);
    int ok=0;
    if(setjmp(failure)) ok=1;
    else libis_rbin_save(x,f);
    fclose(f); remove("write-test.bin"); libis_rmfree(x);
    CHECK(ok);
    return 0;
  }
  return 2;
}
