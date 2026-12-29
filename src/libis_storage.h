/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#ifndef LIBIS_STORAGE_H
#define LIBIS_STORAGE_H
#include "is_cmulti.h"

/* Matrix and tensor subscripts are signed int, independently of size_t. */
static inline int libis_count(int a,int b)
{
  if(a<0 || b<0 || (b && a>INT_MAX/b)) LIBIS_FAIL();
  return a*b;
}

/* These helpers return NULL so the owner can release a partially built
 * object before invoking the non-returning legacy error handler. */
static inline rmulti *libis_try_real(mpfr_prec_t p,rmulti *source)
{
  if(source) p=mpfr_get_prec(source);
  if(p<MPFR_PREC_MIN || p>MPFR_PREC_MAX) return NULL;
  rmulti *x=malloc(sizeof *x);
  if(!x) return NULL;
  mpfr_init2(x,p);
  if(source) mpfr_set(x,source,get_round_mode());
  return x;
}

static inline cmulti *libis_try_complex(mpfr_prec_t p,cmulti *source,rmulti *real)
{
  if(source && (!C_R(source) || !C_I(source))) return NULL;
  cmulti *z=malloc(sizeof *z);
  if(!z) return NULL;
  C_R(z)=libis_try_real(p,source?C_R(source):real);
  C_I(z)=C_R(z)?libis_try_real(p,source?C_I(source):NULL):NULL;
  if(!C_I(z)) return cmfree(z);
  if(real) rset_zero(C_I(z));
  return z;
}

static inline rmulti **libis_try_reals(int n,mpfr_prec_t p,rmulti **source)
{
  if(n<0 || (size_t)n>SIZE_MAX/sizeof(rmulti *)) return NULL;
  rmulti **v=malloc((size_t)n*sizeof *v);
  if(!v) return NULL;
  for(int i=0;i<n;i++){
    v[i]=source && !source[i]?NULL:libis_try_real(p,source?source[i]:NULL);
    if(!v[i]){
      while(i>0) rmfree(v[--i]);
      free(v);
      return NULL;
    }
  }
  return v;
}

static inline cmulti **libis_try_complexes(int n,mpfr_prec_t p,cmulti **source,rmulti **real)
{
  if(n<0 || (size_t)n>SIZE_MAX/sizeof(cmulti *)) return NULL;
  cmulti **v=malloc((size_t)n*sizeof *v);
  if(!v) return NULL;
  for(int i=0;i<n;i++){
    v[i]=(source && !source[i]) || (real && !real[i]) ? NULL :
      libis_try_complex(p,source?source[i]:NULL,real?real[i]:NULL);
    if(!v[i]){
      while(i>0) cmfree(v[--i]);
      free(v);
      return NULL;
    }
  }
  return v;
}
#endif
