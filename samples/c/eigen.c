/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
/** Check each eigenpair independently of order, scale and sign. */
int main(void)
{
  double a[]={2,1,1,2},v[]={1,0,0,1},w[]={0,0};
  /* Only the first count columns are valid. This example has two simple roots. */
  int count=libis_dhpeig(2, v, 2, w, a, 2, 0);
  if(count!=2){
    fprintf(stderr,"Expected two eigenpairs, found %d\n",count);
    return 1;
  }
  for(int j=0;j<count;j++){
    double x=v[2*j],y=v[2*j+1],l=w[j];
    if(!isfinite(x)||!isfinite(y)||!isfinite(l)) return 1;
    double scale=(3+fabs(l))*fmax(fabs(x),fabs(y));
    double residual=fmax(fabs(2*x+y-l*x),fabs(x+2*y-l*y));
    if(!(scale>0) || !isfinite(scale) || !(residual/scale<=1e-12)) return 1;
    printf("lambda=%g relative residual=%g\n",l,residual/scale);
  }
  return fabs(fmin(w[0],w[1])-1)>1e-12 || fabs(fmax(w[0],w[1])-3)>1e-12;
}
