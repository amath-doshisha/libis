/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
/** Solve 3x+y=5, x+2y=5. Columns are contiguous. */
int main(void)
{
  libis_set_default_prec(128);
  rmulti **a=libis_rmat_allocate(2,2),**b=libis_rvec_allocate(2);
  libis_rset_d(a[0],3); libis_rset_d(a[1],1); libis_rset_d(a[2],1); libis_rset_d(a[3],2);
  libis_rset_d(b[0],5); libis_rset_d(b[1],5);
  int info=-1;
  /* libis_rsolve overwrites A with its factors and b with the solution. */
  libis_rsolve(2,1,b,2,a,2,&info);
  if(info!=0){
    fprintf(stderr,"rsolve failed (info=%d)\n",info);
    libis_rmat_free(2,2,a);
    libis_rvec_free(2,b);
    return 1;
  }
  double x=libis_rget_d(b[0]),y=libis_rget_d(b[1]);
  double err=fmax(fabs(3*x+y-5),fabs(x+2*y-5))/(4*fmax(fabs(x),fabs(y))+5);
  printf("x=%g y=%g backward error=%g\n",x,y,err);
  libis_rmat_free(2,2,a); libis_rvec_free(2,b);
  return !isfinite(x) || !isfinite(y) ||
         fabs(x-1)>1e-14 || fabs(y-2)>1e-14 || !(err<=1e-14);
}
