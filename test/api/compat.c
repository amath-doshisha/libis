/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>

/* Pin the legacy C signatures independently of the installed headers.
 * A conflicting declaration must fail at compile time, before linking. */
extern double *dvec_allocate_clone(int, double *);
extern double *dvec_allocate_clone_dvec(int, double *);
extern dcomplex zvec_avarage(int, dcomplex *);
extern dcomplex zaverage_zvec(int, dcomplex *);
extern void rmat_div_d2(int, int, rmulti **, int, rmulti **, int, double);
extern void rmat_div_rmat_dscalar(int, int, rmulti **, int, rmulti **, int, double);

int main(void)
{
  double v[] = {2, 5};
  double *copies[] = {libis_dvec_clone(2,v), dvec_allocate_clone(2,v),
                      dvec_allocate_clone_dvec(2,v)};
  dcomplex z[] = {{2,4},{4,8}};
  dcomplex means[] = {libis_zvec_average(2,z), zvec_avarage(2,z), zaverage_zvec(2,z)};
  rmulti **a = rvec_allocate_prec(4,128);
  rmulti **b = rvec_allocate_prec(4,128);
  for(int i=0;i<3;i++){
    if(!copies[i] || copies[i]==v || copies[i][0]!=2 || copies[i][1]!=5) return 1;
    dvec_free(copies[i]);
    if(Z_R(means[i])!=3 || Z_I(means[i])!=6) return 2;
  }
  for(int i=0;i<4;i++) rset_d(a[i],2*(i+1));
  rmat_div_d2(1,2,b,2,a,3,2);
  if(rget_d(b[0])!=1 || rget_d(b[2])!=4) return 3;
  rmat_div_rmat_dscalar(1,2,b,2,a,3,4);
  if(rget_d(b[0])!=0.5 || rget_d(b[2])!=2) return 4;
  rvec_free(4,a);
  rvec_free(4,b);
  return 0;
}
