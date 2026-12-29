/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <float.h>

static int eigenspace(void)
{
  /* Rotated orthonormal basis of the double eigenvalue 2. */
  double a[]={2,0,0, 0,2,0, 0,0,5}, vectors[]={0.6,0.8,0, 0,0,1, -0.8,0.6,0};
  double lambda[]={2,5,2};
  {
    rmulti **a=libis_rvec_allocate_prec(7,120);
    double u=1,v=1,z=2,p=3,sigma,e;
    int steps;
    libis_rset_d(a[0],1);
    libis_rset_d(a[1],1);
    libis_rset_d(a[2],1);
    libis_reig_sym2x2(a[3],a[4],a[0],a[1],a[2]);
    if(!(fabs(libis_rget_d(a[3])-(3+sqrt(5))/2)<1e-15)) return 26;
    libis_reig_dqds(1,a+4,a,NULL,0);
    if(libis_rget_d(a[4])!=1) return 27;
    libis_riep_dh_toda_tn(1,1,NULL,0,a+5,1,a+6,a,a+1,0);
    if(libis_rget_d(a[5])!=1) return 28;
    libis_rvec_free(7,a);
    libis_dhpsvd_1pair(1,1,&p,1,&z,&u,&v,&sigma,&e,&steps,0);
    if(sigma!=3 || e!=0) return 29;
  }
  {
    rmulti **a=libis_rvec_allocate(9),*s=libis_rallocate();
    for(int i=0;i<9;i++) libis_rset_d(a[i],i+1);
    libis_reig_hqr_calculate_norm(s,3,a,3);
    if(libis_rget_d(s)!=42) return 24;
    libis_reig_hqr_calculate_norm(s,0,NULL,0);
    if(!mpfr_zero_p(s)) return 25;
    libis_rvec_free(9,a);
    libis_rmfree(s);
  }
  {
    int prec,kprec;
    cmulti **a=libis_cvec_allocate_prec(7,100);
    libis_cset_d(a[0],1);
    libis_cset_d(a[1],2);
    libis_cset_d(a[2],7);
    libis_cset_d(a[5],9);
    if(libis_chpeig_verify(1,a,2,a+3,a+4,2,a+6,a+1,1,40,&prec,&kprec,0)!=1) return 22;
    if(libis_rget_d(C_R(a[3]))!=2 || libis_rget_d(C_R(a[2]))!=7 ||
       libis_rget_d(C_R(a[5]))!=9) return 23;
    libis_cvec_free(7,a);
  }
  {
    double lambda[]={10,0,20},x[]={1,0,2},guide[]={0,1,20};
    libis_deig_sort_value_guide(1,3,lambda,x,1,guide);
    if(lambda[0]!=0 || lambda[1]!=10 || x[0]!=0 || x[1]!=1) return 20;
    guide[1]=0.1;
    libis_deig_sort_vector_guide(1,3,lambda,x,1,guide,1);
    if(lambda[0]!=0 || lambda[1]!=10 || x[0]!=0 || x[1]!=1) return 21;
  }
  libis_deig_sort(3,3,lambda,vectors,3);
  if(lambda[0]!=5 || lambda[1]!=2 || lambda[2]!=2) return 3;
  double *v=vectors+3;
  double residual[3];
  for(int j=0;j<2;j++){
    double *x=v+3*j;
    libis_deig_residual(3,residual,a,3,x,2);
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
    int k=libis_dhpeig(3, x, 3, lambda, a, 3, 0);
    if(k<0 || k>3) return 1;
    for(int i=0;i<k;i++){
      double *v=x+3*i;
      if(!isfinite(lambda[i]) || !libis_dvec_is_finite(3,v)) return 1;
      double scale=(5+fabs(lambda[i]))*libis_dnorm_max_dvec(3,v);
      libis_deig_residual(3,r,a,3,v,lambda[i]);
      if(!(scale>0) || !isfinite(scale) || !libis_dvec_is_finite(3,r)
         || !(libis_dnorm_max_dvec(3,r)/scale<=1e-12)) return 1;
    }
  }
  return 0;
}

int main(void)
{
  if(eigenspace()) return 2;
  return repeated_pairs()?3:0;
}
