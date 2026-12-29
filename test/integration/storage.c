/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <setjmp.h>

/* Count only libis-owned allocations, not MPFR's internal storage. */
static int left, live;
static void *take(size_t bytes)
{
  if(!left--) return NULL;
  void *p=malloc(bytes);
  if(p) live++;
  return p;
}
static void drop(void *p){ if(p) live--; free(p); }
static rmulti *drop_real(rmulti *p){ if(p) live--; return libis_rmfree(p); }
static cmulti *drop_complex(cmulti *p)
{
  if(p) live-=1+(C_R(p)!=NULL)+(C_I(p)!=NULL);
  return libis_cmfree(p);
}
#define malloc take
#define free drop
#define libis_rmfree drop_real
#define libis_cmfree drop_complex
#include "../../src/libis_storage.h"
#undef malloc
#undef free
#undef libis_rmfree
#undef libis_cmfree

static jmp_buf env;
static void caught(const char *name,int line)
{
  (void)name; (void)line;
  longjmp(env,1);
}
#define REJECT(expr) do { if(!setjmp(env)){ (void)(expr); return __LINE__; } } while(0)

int main(void)
{
  for(int i=0;i<5;i++){
    left=i;
    if(libis_try_reals(4,128,NULL) || live) return 1;
  }
  for(int i=0;i<13;i++){
    left=i;
    if(libis_try_complexes(4,128,NULL,NULL) || live) return 2;
  }
  libis_error_handler old=libis_set_error_handler(caught);
  int dims[]={65536,65536};
  REJECT(libis_array_allocate('C',2,dims));
  REJECT(libis_checked_storage(2,1,SIZE_MAX));
  REJECT(libis_dmat_allocate(INT_MAX,2));
  REJECT(libis_zmat_allocate(-1,2));
  REJECT(libis_imat_allocate(65536,65536));
  REJECT(libis_rmat_allocate(INT_MAX,2));
  REJECT(libis_cmat_allocate_prec(65536,65536,53));
  REJECT(libis_rmat3_allocate(1024,1024,2048));
  REJECT(libis_cmat3_allocate(2,2,INT_MAX));
  REJECT(libis_rallocate_prec(0));
  REJECT(libis_cvec_allocate_prec(3,-1));
  int i[]={0,1}, j[]={0}, k[]={0,INT_MAX};
  rmulti **r=libis_rvec_allocate_prec(2,65);
  REJECT(libis_rmat3_allocate_clone_index(2,1,2,r,2,1,i,j,k));
  libis_set_error_handler(old);
  libis_rset_d(r[0],3); libis_rset_d(r[1],5);
  cmulti **z=libis_cmat_allocate_clone_rmat(2,1,r);
  if(!mpfr_equal_p(C_R(z[1]),r[1]) || !mpfr_zero_p(C_I(z[1])) ||
     mpfr_get_prec(C_R(z[0]))!=65) return 3;
  libis_cmat_free(2,1,z);
  libis_rvec_free(2,r);
  return 0;
}
