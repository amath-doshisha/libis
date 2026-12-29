/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <float.h>

static int eigenspace(void)
{
  /* Rotated orthonormal basis of the double eigenvalue 2. */
  double a[]={2,0,0, 0,2,0, 0,0,5}, vectors[]={0.6,0.8,0, 0,0,1, -0.8,0.6,0};
  double lambda[]={2,5,2};
  deig_sort(3,3,lambda,vectors,3);
  if(lambda[0]!=5 || lambda[1]!=2 || lambda[2]!=2) return 3;
  double *v=vectors+3;
  double residual[3];
  for(int j=0;j<2;j++){
    double *x=v+3*j;
    deig_residual(3,residual,a,3,x,2);
    double scale=7*fmax(fabs(x[0]),fabs(x[1]));
    for(int i=0;i<3;i++)
      if(!(fabs(residual[i])/scale<=32*DBL_EPSILON)) return 1;
  }
  for(int i=0;i<3;i++) for(int j=0;j<3;j++){
    double p=v[i]*v[j]+v[3+i]*v[3+j];
    if(fabs(p-(i==j && i<2))>32*DBL_EPSILON) return 2;
  }
  return 0;
}

static int repeated_pairs(void)
{
  /* Put the simple eigenvalue first and last to exercise partial convergence. */
  for(int j=0;j<=2;j+=2){
    double a[]={2,0,0, 0,2,0, 0,0,2}, x[9], lambda[3], r[3];
    a[4*j]=5;
    int k=dhpeig(3,a,3,x,3,lambda,0);
    if(k<0 || k>3) return 1;
    for(int i=0;i<k;i++){
      double *v=x+3*i;
      if(!isfinite(lambda[i]) || !dvec_is_finite(3,v)) return 1;
      double scale=(5+fabs(lambda[i]))*dnorm_max_dvec(3,v);
      deig_residual(3,r,a,3,v,lambda[i]);
      if(!(scale>0) || !isfinite(scale) || !dvec_is_finite(3,r)
         || !(dnorm_max_dvec(3,r)/scale<=1e-12)) return 1;
    }
  }
  return 0;
}

int main(void)
{
  if(eigenspace()) return 2;
  return repeated_pairs()?3:0;
}
