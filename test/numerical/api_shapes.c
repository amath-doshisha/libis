/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <string.h>
#include <limits.h>

static int shapes(void)
{
  int i[]={2,0,1}, v[]={2,5,9};
  libis_ivec_swap_index(3,v,i);
  if(v[0]!=9 || v[1]!=2 || v[2]!=5) return 1;
  int repeated[]={1,1,0};
  libis_ivec_swap_index(3,v,repeated);
  if(v[0]!=2 || v[1]!=2 || v[2]!=9) return 2;
  rmulti **x=libis_rvec_allocate_prec(3,128), **y=libis_rvec_allocate_prec(3,128);
  libis_rset_d(x[0],2); libis_rset_d(x[1],5); libis_rset_d(x[2],9);
  libis_rvec_index_clone_rvec(3, y, i, x);
  libis_rset_zero(x[0]);
  if(libis_rget_d(y[0])!=5 || libis_rget_d(y[1])!=9 || libis_rget_d(y[2])!=2) return 3;
  libis_rvec_free(3,x); libis_rvec_free(3,y);

  int dims[]={2,1,3};
  array *a=libis_array_allocate('d',1,dims), *b=libis_array_allocate('d',3,dims);
  int *shape=libis_array_get_inclusion_dim(a,b);
  if(shape[2]!=3) return 4;
  libis_ivec_free(shape); libis_array_free(a); libis_array_free(b);
  array *parent=libis_array_allocate_scalar('a');
  ARRAY_AVEC(parent,0)=libis_array_allocate_scalar('d');
  ARRAY_DVEC(ARRAY_AVEC(parent,0),0)=7;
  array *child=libis_array_clone(parent);
  libis_array_free(parent);
  if(!ARRAY_AVEC(child,0) || ARRAY_DVEC(ARRAY_AVEC(child,0),0)!=7) return 5;
  libis_array_free(child);

  double A[]={1,2,3,4,5,6}, h[]={1,0};
  libis_dhouseholder_left(2,3,A,2,0,h,2);
  for(int j=0;j<3;j++){
    if(A[2*j]!=-(2*j+1) || A[2*j+1]!=2*j+2) return 6;
  }
  rmulti **lo=libis_rvec_allocate(1), **hi=libis_rvec_allocate(1);
  rmulti **out0=libis_rvec_allocate(1), **out1=libis_rvec_allocate(1);
  libis_rset_d(lo[0],-2); libis_rset_d(hi[0],3);
  libis_irmat3_max(1,1,1,out0,out1,1,1,lo,hi,1,1);
  if(libis_rget_d(out0[0])!=-2 || libis_rget_d(out1[0])!=3) return 7;
  libis_rvec_free(1,lo); libis_rvec_free(1,hi); libis_rvec_free(1,out0); libis_rvec_free(1,out1);
  return 0;
}

int main(void)
{
  int dims[]={2,3};
  for(const char *type="idz"; *type; ++type){
    array *matrix=libis_array_allocate(*type,2,dims);
    libis_array_set_all_d(matrix,9);
    libis_array_set_eye(matrix);
    for(int i=0;i<6;i++){
      int expected=(i==0 || i==3);
      if(*type=='i' && ARRAY_IVEC(matrix,i)!=expected) return 17;
      if(*type=='d' && ARRAY_DVEC(matrix,i)!=expected) return 18;
      if(*type=='z' && (Z_R(ARRAY_ZVEC(matrix,i))!=expected || Z_I(ARRAY_ZVEC(matrix,i))!=0)) return 19;
    }
    libis_array_free(matrix);
  }
  array *integers=libis_array_allocate('i',2,dims);
  libis_array_set_all_d(integers,NAN);
  if(ARRAY_IVEC(integers,0)!=0) return 20;
  libis_array_set_all_d(integers,-INFINITY);
  if(ARRAY_IVEC(integers,0)!=INT_MIN) return 21;
  libis_array_set_inf(integers);
  if(ARRAY_IVEC(integers,0)!=INT_MAX) return 22;
  libis_array_set_rand(integers,INT_MIN,INT_MAX);
  libis_array_set_rand(integers,-2.75,-2.75);
  if(ARRAY_IVEC(integers,5)!=-2) return 23;
  libis_array_free(integers);
  int result=shapes();
  if(result) return result;
  /* Distinct leading dimensions and sentinels expose transposed argument order. */
  double a[]={2,0,91,0,5,92}, x[8]={0,0,81,82,0,0,83,84}, l[2];
  dcomplex b[]={{2,1},{0,0},{91,0},{0,0},{5,-1},{92,0}};
  dcomplex y[8]={{0,0},{0,0},{81,0},{82,0},{0,0},{0,0},{83,0},{84,0}}, q[2];
  double ax[6]; dcomplex bx[6];
  memcpy(ax,a,sizeof a); memcpy(bx,b,sizeof b);
  if(libis_dhpeig(2,x,4,l,a,3,0)!=2 || libis_zhpeig(2,y,4,q,b,3,0)!=2) return 8;
  for(int j=0;j<2;j++){
    double r[2]; dcomplex s[2];
    libis_deig_residual(2,r,a,3,x+4*j,l[j]);
    libis_zeig_residual(2,s,b,3,y+4*j,q[j]);
    for(int k=0;k<2;k++){
      if(!(fabs(r[k])<1e-12 && hypot(Z_R(s[k]),Z_I(s[k]))<1e-12)) return 9;
      if(x[4*j+k+2]!=81+2*j+k || Z_R(y[4*j+k+2])!=81+2*j+k) return 10;
    }
  }
  double u[]={1,0}, z[]={1,1}, e=-1;
  dcomplex cv[]={{1,0},{0,0}}, cz[]={{1,0},{1,0}};
  int step=-1;
  if(libis_dhpeig_1pair(2,u,l,&e,&step,a,3,z,0)!=DHPEIG_CONVERGENT ||
     e!=0 || step!=1 || l[0]!=2 || z[1]!=1) return 11;
  e=-1; step=-1;
  if(libis_zhpeig_1pair(2,cv,q,&e,&step,b,3,cz,0)!=ZHPEIG_CONVERGENT ||
     e!=0 || step!=1 || Z_R(q[0])!=2 || Z_I(q[0])!=1 || Z_R(cz[1])!=1) return 12;
  if(memcmp(ax,a,sizeof a) || memcmp(bx,b,sizeof b)) return 13;
  double jm[4], coeff=3, right=2, w=3;
  libis_dhpsvd_jacobi_mat(1,1,jm,2,&coeff,1,u,&right,&w,6,1);
  if(jm[3]!=-12) return 14;

  /* A zero first row leaves the correction system singular. */
  a[0]=0; u[1]=1; z[1]=0;
  Z_R(b[0])=Z_I(b[0])=0; Z_R(cv[1])=1; Z_R(cz[1])=0;
  if(libis_dhpeig_1pair(2,u,l,&e,&step,a,3,z,0)!=DHPEIG_SINGULAR ||
     !(e>0) || step!=1) return 15;
  if(libis_zhpeig_1pair(2,cv,q,&e,&step,b,3,cz,0)!=ZHPEIG_SINGULAR ||
     !(e>0) || step!=1) return 16;
  return 0;
}
