/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <float.h>

/* Force a row exchange. Verify each right-hand side from the original
 * equations, without calling the library's own residual routine. */
int main(void)
{
  double a[]={0,2,99, 1,3,99};
  double b[]={2,8,98,98, -4,-6,98,98};
  if(libis_dsolve(2,2,b,4,a,3)) return 1;
  for(int j=0;j<2;j++){
    double x=b[4*j],y=b[4*j+1];
    double f=j?-4:2,g=j?-6:8;
    if(!isfinite(x) || !isfinite(y) || y!=f ||
       fabs(2*x+3*y-g)>32*DBL_EPSILON*fabs(g)) return 2;
    double residual=fmax(fabs(y-f),fabs(2*x+3*y-g));
    double scale=5*fmax(fabs(x),fabs(y))+fmax(fabs(f),fabs(g));
    if(!(residual/scale<=32*DBL_EPSILON)) return 6;
    if(b[4*j+2]!=98 || b[4*j+3]!=98 || a[3*j+2]!=99) return 3;
  }
  double singular[]={1,2,2,4},rhs[]={1,2};
  dcomplex zs[]={{1,1},{2,2},{2,2},{4,4}},zr[]={{1,0},{2,0}};
  if(libis_dsolve(2,1,rhs,2,singular,2)!=2) return 4;
  if(libis_zsolve(2,1,zr,2,zs,2)!=2) return 5;
  for(int i=0;i<2;i++){
    double t=i?1e200:1e-200;
    dcomplex p={t,t},q={-t,t};
    if(libis_zsolve_gauss_lu(1,1,&q,1,&p,1) || !(hypot(Z_R(q),Z_I(q)-1)<=4*DBL_EPSILON)) return 7;
    Z_SET(p,t,t);
    Z_SET(q,-t,t);
    if(libis_zsolve_gauss_sweeper(1,1,&q,1,&p,1) || !(hypot(Z_R(q),Z_I(q)-1)<=4*DBL_EPSILON)) return 8;
  }
  {
    double p=DBL_MIN/16,q=p;
    if(libis_dsolve_gauss_sweeper(1,1,&q,1,&p,1) || q!=1) return 9;
  }
  return 0;
}
