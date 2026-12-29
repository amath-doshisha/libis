/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

/* Pin the public C signatures independently of the installed headers.
 * A conflicting declaration must fail at compile time, before linking. */
extern double *libis_dvec_allocate_clone(int, double *);
extern double *libis_dvec_allocate_clone_dvec(int, double *);
extern dcomplex libis_zaverage_zvec(int, dcomplex *);
extern void libis_rmat_div_rmat_dscalar(int, int, rmulti **, int, rmulti **, int, double);

int main(void)
{
  double v[] = {2, 5};
  double *copies[] = {libis_dvec_clone(2,v), libis_dvec_allocate_clone(2,v),
                      libis_dvec_allocate_clone_dvec(2,v)};
  dcomplex z[] = {{2,4},{4,8}};
  dcomplex means[] = {libis_zvec_average(2,z), libis_zaverage_zvec(2,z)};
  rmulti **a = libis_rvec_allocate_prec(4,128);
  rmulti **b = libis_rvec_allocate_prec(4,128);
  for(int i=0;i<3;i++){
    if(!copies[i] || copies[i]==v || copies[i][0]!=2 || copies[i][1]!=5) return 1;
    libis_dvec_free(copies[i]);
    if(i<2 && (Z_R(means[i])!=3 || Z_I(means[i])!=6)) return 2;
  }
  for(int i=0;i<4;i++) libis_rset_d(a[i],2*(i+1));
  libis_rmat_div_rmat_dscalar(1,2,b,2,a,3,2);
  if(libis_rget_d(b[0])!=1 || libis_rget_d(b[2])!=4) return 3;
  libis_rmat_div_rmat_dscalar(1,2,b,2,a,3,4);
  if(libis_rget_d(b[0])!=0.5 || libis_rget_d(b[2])!=2) return 4;
  libis_rvec_free(4,a);
  libis_rvec_free(4,b);
  return 0;
}
