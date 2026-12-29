/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <stdint.h>
#define CHECK(c) do { if(!(c)){fprintf(stderr,"line %d: %s\n",__LINE__,#c);return 1;} }while(0)

/* Each rejected input is followed by a successful read in the same process. */
static int records(int bits)
{
  rmulti *x=libis_rallocate_prec(bits),*y=NULL;
  for(int i=0;i<7;i++){
    FILE *f=tmpfile();
    CHECK(f);
    if(i<2) mpfr_set_zero(x,i?-1:1);
    else if(i<4) mpfr_set_inf(x,i==3?-1:1);
    else if(i==4) mpfr_set_nan(x);
    else mpfr_set_si_2exp(x,i==5?7:-9,-12,MPFR_RNDN);
    CHECK(!libis_real_write(f,x));
    rewind(f);
    CHECK(!libis_real_read(f,&y) && mpfr_get_prec(y)==bits);
    CHECK(mpfr_nan_p(x)?mpfr_nan_p(y):(mpfr_equal_p(x,y) && mpfr_signbit(x)==mpfr_signbit(y)));
    libis_rmfree(y); y=NULL;
    CHECK(libis_real_read(f,&y) && !y);
    fclose(f);
  }
  libis_rmfree(x);
  return 0;
}

/* Construct native records independently of the current writer. */
static int raw_record(mpfr_prec_t p,mpfr_sign_t sign,mpfr_exp_t exp,
                      const mp_limb_t *digits,size_t bytes,int accept)
{
  FILE *f=tmpfile();
  CHECK(f);
  CHECK(fwrite(&p,sizeof p,1,f)==1 && fwrite(&sign,sizeof sign,1,f)==1 &&
        fwrite(&exp,sizeof exp,1,f)==1 && fwrite(digits,1,bytes,f)==bytes);
  rewind(f);
  rmulti sentinel,*y=&sentinel;
  int rc=libis_real_read(f,&y);
  if(!accept){
    CHECK(rc && !y);
  }else{
    CHECK(!rc && y && mpfr_get_prec(y)==p);
    if(exp==__MPFR_EXP_ZERO) CHECK(mpfr_zero_p(y));
    else if(exp==__MPFR_EXP_INF) CHECK(mpfr_inf_p(y));
    else if(exp==__MPFR_EXP_NAN) CHECK(mpfr_nan_p(y));
    else CHECK(mpfr_regular_p(y) && mpfr_get_exp(y)==exp);
    CHECK(!!mpfr_signbit(y)==(sign<0));
    libis_rmfree(y);
  }
  CHECK(!fclose(f));
  return 0;
}

static int boundaries(void)
{
  mp_limb_t high=(mp_limb_t)1<<(GMP_NUMB_BITS-1);
  mp_limb_t d[]={high,high};
  mpfr_prec_t p=GMP_NUMB_BITS+1;
  for(size_t n=0;n<sizeof d;n++) CHECK(!raw_record(p,1,1,d,n,0));
  CHECK(!raw_record(p,-1,mpfr_get_emin_min(),d,sizeof d,1));
  CHECK(!raw_record(p,1,mpfr_get_emax_max(),d,sizeof d,1));
  CHECK(!raw_record(p,1,mpfr_get_emin_min()-1,d,sizeof d,0));
  CHECK(!raw_record(p,1,mpfr_get_emax_max()+1,d,sizeof d,0));
  CHECK(!raw_record(p,2,1,d,sizeof d,0));
  CHECK(!raw_record(-1,1,1,d,sizeof d,0));
  CHECK(!raw_record(INT_MAX,1,1,d,0,0));
  if(MPFR_PREC_MAX>INT_MAX)
    CHECK(!raw_record((mpfr_prec_t)((uintmax_t)INT_MAX+1),1,1,d,sizeof d,0));
  d[1]=1;
  CHECK(!raw_record(p,1,1,d,sizeof d,0));
  d[0]=1; d[1]=high;
  CHECK(!raw_record(p,1,1,d,sizeof d,0));
  mpfr_exp_t specials[]={__MPFR_EXP_ZERO,__MPFR_EXP_INF,__MPFR_EXP_NAN};
  for(int i=0;i<3;i++) for(int s=-1;s<=1;s+=2){
    CHECK(!raw_record(p,s,specials[i],d,sizeof d,1));
    CHECK(!raw_record(p,s,specials[i],d,sizeof d-1,0));
  }
  return 0;
}

static int invalid_writes(void)
{
  FILE *f=tmpfile();
  CHECK(f);
  rmulti *x=libis_rallocate_prec(GMP_NUMB_BITS+1);
  libis_rset_d(x,1);
  rmulti bad=*x;
  bad._mpfr_sign=0;
  CHECK(libis_real_write(f,&bad));
  bad=*x; bad._mpfr_prec=0;
  CHECK(libis_real_write(f,&bad));
  bad=*x; bad._mpfr_exp=mpfr_get_emax_max()+1;
  CHECK(libis_real_write(f,&bad));
  mp_limb_t limbs[]={1,x->_mpfr_d[1]};
  bad=*x; bad._mpfr_d=limbs;
  CHECK(libis_real_write(f,&bad));
  limbs[0]=limbs[1]=0;
  CHECK(libis_real_write(f,&bad));
  CHECK(ftell(f)==0 && !libis_real_write(f,x));
  libis_rmfree(x);
  CHECK(!fclose(f));
  return 0;
}

int main(void)
{
  CHECK(!invalid_writes());
  CHECK(!boundaries());
  int bits[]={2,53,63,64,65,127,128,129,256,512,1024,513*GMP_NUMB_BITS+1};
  for(size_t i=0;i<sizeof bits/sizeof *bits;i++) CHECK(!records(bits[i]));
  for(int i=0;i<5;i++){
    FILE *f=tmpfile();
    CHECK(f);
    mpfr_prec_t p=i==0?0:3;
    mpfr_sign_t s=i==1?0:1;
    mpfr_exp_t e=1;
    mp_limb_t d=i==2?0:((mp_limb_t)1<<(GMP_NUMB_BITS-1))+(i==3);
    fwrite(&p,sizeof p,1,f); fwrite(&s,sizeof s,1,f); fwrite(&e,sizeof e,1,f);
    if(i!=4) fwrite(&d,sizeof d,1,f);
    rewind(f);
    rmulti *r=NULL;
    CHECK(libis_real_read(f,&r) && !r);
    fclose(f);
  }
  char path[]="libis-records.bin";
  int m=INT_MAX,n=2;
  FILE *f=fopen(path,"wb");
  CHECK(f);
  fwrite("dmat",1,4,f); fwrite(&m,sizeof m,1,f); fwrite(&n,sizeof n,1,f); fclose(f);
  void *data=NULL;
  CHECK(libis_binary_load(path,'d',1,&m,&n,&data)==2 && !data && !m && !n);
  double a[]={1,2,99,3,4,99};
  CHECK(!libis_binary_save(path,'d',1,2,2,a,3));
  rmulti *bad[]={NULL};
  CHECK(libis_binary_save(path,'r',0,1,1,bad,1));
  CHECK(!libis_binary_load(path,'d',1,&m,&n,&data));
  CHECK(m==2 && n==2 && ((double*)data)[2]==3 && ((double*)data)[3]==4);
  free(data);
  f=fopen(path,"wb"); CHECK(f);
  fwrite("cvec",1,4,f); fwrite(&n,sizeof n,1,f);
  cmulti *z=libis_callocate_prec(128); libis_cset_dd(z,4,-3);
  libis_cbin_save(z,f); libis_rbin_save(C_R(z),f); fclose(f);
  CHECK(libis_binary_load(path,'c',0,&m,&n,&data)==2 && !data && !m && !n);
  libis_cvec_bin_save(1,&z,"%s",path);
  cmulti **v=libis_cvec_bin_load(&n,"%s",path);
  CHECK(n==1 && v && mpfr_equal_p(C_I(v[0]),C_I(z)));
  libis_cvec_free(n,v); libis_cmfree(z);
  CHECK(!remove(path));
  return 0;
}
