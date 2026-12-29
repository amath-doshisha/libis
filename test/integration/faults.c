/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef _WIN32
#define _POSIX_C_SOURCE 200809L
#endif
/* Compile a private test copy of the I/O implementation with fault injection.
 * Simulate allocation, short write, stream, flush and close errors. */
#include <isys.h>
static int remaining;
static void *allocate(size_t n){return remaining--==0?NULL:malloc(n);}
static int close_error;
static int close_file(FILE *f){int rc=fclose(f);return close_error?EOF:rc;}
static int short_at=-1, calls, flush_error, stream_error;
static size_t write_file(const void *data,size_t size,size_t count,FILE *f)
{
  if(calls++==short_at && count) --count;
  return fwrite(data,size,count,f);
}
static int flush_file(FILE *f){int rc=fflush(f);return flush_error?EOF:rc;}
static int stream_failed(FILE *f){return stream_error || ferror(f);}
#undef ferror
#define ferror stream_failed
#define fwrite write_file
#define fflush flush_file
static int fail_growth;
static void *grow(void *p,size_t bytes){return fail_growth?NULL:realloc(p,bytes);}
/* When enabled, any attempt to reopen a path for conversion fails. */
static int opens, single_open;
static FILE *open_once(const char *path,const char *mode)
{
  if(single_open && ++opens>1) return NULL;
  return fopen(path,mode);
}
#define fopen open_once
#define realloc grow
#define malloc allocate
#define fclose close_file
#define libis_binary_load injected_load
#define libis_binary_save injected_save
#define libis_real_write injected_write
#define libis_complex_read_record injected_complex
#include "../../src/core/binary.c"
#undef fwrite
#undef fflush
#undef ferror
#undef fopen
#undef realloc
#undef malloc
#undef fclose
#undef libis_binary_load
#undef libis_binary_save
#undef libis_real_write
#undef libis_complex_read_record

static int check_single_open(void)
{
  const char *path="one-open-%s%%.bin";
  double d=5;
  dcomplex z={5,7};
  rmulti *r=libis_rallocate_prec(65);
  libis_rset_d(r,5);
  const void *values[]={&d,&z,&r};
  int routes=0;
  single_open=1;
  remaining=100;
  for(int matrix=0;matrix<=1;matrix++){
    for(int i=0;i<3;i++){
      char src="dzr"[i];
      if(libis_binary_save(path,src,matrix,1,1,values[i],1)) return 1;
      const char *targets=i==0?"zrc":(i==1 && !matrix?"rc":"c");
      for(;*targets;targets++){
        int m=0,n=0;
        void *out=NULL;
        opens=0;
        if(injected_load(path,*targets,matrix,&m,&n,&out) ||
           opens!=1 || !out || m!=1 || n!=1) return 2;
        if(*targets=='c') libis_cvec_free(1,out);
        else if(*targets=='r') libis_rvec_free(1,out);
        else free(out);
        routes++;
      }
    }
  }
  single_open=0;
  libis_rmfree(r);
  return remove(path)!=0 || routes!=11;
}

int main(void)
{
  if(check_single_open()) return 12;
  char path[]="faults.dat";
  double x[]={1,2,3};
  if(libis_binary_save(path,'d',0,3,1,x,3)) return 1;
  int m,n;
  void *out=NULL;
  for(int i=0;i<10;i++){
    remaining=i;
    if(injected_load(path,'c',0,&m,&n,&out)!=2 || out || m || n) return 2;
  }
  rmulti *r=libis_rallocate_prec(128);
  cmulti *z=libis_callocate_prec(128);
  libis_rset_d(r,2);
  libis_cset_dd(z,1,-2);
  mpfr_set_zero(C_I(z),-1);
  dcomplex d[]={{1,2},{3,4}};
  rmulti *rv[]={r,r};
  cmulti *cv[]={z,z};
  const void *values[]={x,d,rv,cv};
  for(int t=0;t<4;t++) for(int matrix=0;matrix<=1;matrix++){
    char type="dzrc"[t];
    int rows=matrix?1:2, cols=matrix?2:1;
    calls=0;
    if(injected_save("probe.dat",type,matrix,rows,cols,values[t],rows)) return 3;
    int writes=calls;
    if(remove("probe.dat") || writes<3) return 4;
    for(int i=-3;i<writes;i++){
      close_error=i==-3;
      flush_error=i==-2;
      stream_error=i==-1;
      short_at=i;
      calls=0;
      if(!injected_save(path,type,matrix,rows,cols,values[t],rows)) return 5;
      if(i>=0 && calls!=i+1) return 6;
      if(libis_binary_load(path,'d',0,&m,&n,&out) || m!=3 || n!=1 ||
         memcmp(out,x,sizeof x)) return 7;
      free(out);
    }
    short_at=-1;
  }
  double large[2049]={0};
  large[2048]=42;
  if(libis_binary_save(path,'d',0,2049,1,large,2049)) return 9;
  remaining=4000;
  fail_growth=1;
  if(injected_load(path,'c',0,&m,&n,&out)!=2 || m || n || out) return 10;
  fail_growth=0;
  if(injected_load(path,'d',0,&m,&n,&out) || m!=2049 || n!=1 ||
     memcmp(out,large,sizeof large)) return 11;
  free(out);
  stream_error=1;
  FILE *f=tmpfile();
  if(!f || !injected_write(f,r) || fclose(f)) return 8;
  libis_rmfree(r);
  libis_cmfree(z);
  return remove(path)!=0;
}
