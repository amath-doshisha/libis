/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <string.h>
#include <limits.h>
#include <float.h>
#include <math.h>

static int matches(array *a,int i,double v)
{
  switch(ARRAY_TYPE(a)){
  case 'd': return ARRAY_DVEC(a,i)==v;
  case 'z': return Z_R(ARRAY_ZVEC(a,i))==v && Z_I(ARRAY_ZVEC(a,i))==0;
  case 'r': return libis_rget_d(ARRAY_RVEC0(a,i))==v;
  case 'c': return libis_rget_d(C_R(ARRAY_CVEC0(a,i)))==v && libis_rget_d(C_I(ARRAY_CVEC0(a,i)))==0;
  case 'R': return libis_rget_d(ARRAY_RVEC0(a,i))==v && libis_rget_d(ARRAY_RVEC1(a,i))==v;
  case 'C': return libis_rget_d(C_R(ARRAY_CVEC0(a,i)))==v && libis_rget_d(C_I(ARRAY_CVEC0(a,i)))==0 &&
                   libis_rget_d(C_R(ARRAY_CVEC1(a,i)))==v && libis_rget_d(C_I(ARRAY_CVEC1(a,i)))==0;
  default: return 0;
  }
}

int main(void)
{
  for(int i=0;i<2;i++){
    int n=10;
    mpfr_prec_t prec=mpfr_get_default_prec();
    mpfr_set_default_prec(80);
    array *a=libis_array_allocate(i?'C':'R',1,&n);
    libis_array_set_all_d(a,1.125);
    mpfr_set_default_prec(3);
    array *b=libis_array_copy(a);
    array *lower=libis_array_imulti_lower(a), *upper=libis_array_imulti_upper(a);
    if(!matches(lower,0,1.125) || !matches(upper,0,1.125)) return 223;
    libis_array_free(lower);
    libis_array_free(upper);
    mpfr_set_default_prec(prec);
    for(int k=0;k<3;k++){
      if(k==1) libis_array_set_all_d(b,1.125);
      if(k==2) libis_array_set_grid(b);
      rmulti *lo=i?C_R(ARRAY_CVEC0(b,9)):ARRAY_RVEC0(b,9);
      rmulti *hi=i?C_R(ARRAY_CVEC1(b,9)):ARRAY_RVEC1(b,9);
      if(libis_rget_d(lo)!=(k==2?8:1) || libis_rget_d(hi)!=(k==2?10:1.25)) return 220+k;
    }
    libis_array_free(a);
    libis_array_free(b);
  }
  array *(*ops[])(array *,array *)={libis_array_add,libis_array_sub,libis_array_mul,libis_array_div};
  array *(*cmp[])(array *,array *)={libis_array_eq,libis_array_ne,libis_array_lt,
                                   libis_array_le,libis_array_gt,libis_array_ge};
  const int greater[]={0,1,0,0,1,1}, equal[]={1,0,0,1,0,1};
  const double expected[]={10,6,16,4};
  {
    rmulti *x=libis_rallocate_prec(80);
    cmulti **v=libis_cvec_allocate_prec(2,3);
    char **s=libis_svec_allocate(1);
    double l,h;
    libis_rset_d(x,1.125);
    libis_icmat_copy_rmat(1,1,v,1,v+1,1,&x,1);
    if(libis_rget_d(C_R(v[0]))!=1 || libis_rget_d(C_R(v[1]))!=1.25) return 208;
    libis_irmat_get_s(1,1,s,1,&x,1,&x,1,'f',1);
    if(sscanf(s[0],"[%lf, %lf]",&l,&h)!=2 || l!=1.1 || h!=1.2) return 209;
    libis_svec_free(1,s);
    libis_cvec_free(2,v);
    libis_rmfree(x);
  }
  {
    rmulti **x=libis_rvec_allocate_prec(4,80);
    rmulti *lo=libis_rallocate_prec(2),*hi=libis_rallocate_prec(80);
    libis_rset_d(x[0],1.375);
    libis_rset_d(x[1],1.125);
    libis_rset_d(x[2],4);
    libis_rset_d(x[3],5);
    libis_irmax_down_irvec(lo,hi,2,x,x+2);
    if(libis_rget_d(hi)!=4) return 206;
    libis_rset_d(x[0],-3);
    libis_irsum_pow2_abs_irvec(lo,hi,1,x,x+2);
    if(!mpfr_zero_p(lo) || libis_rget_d(hi)!=16) return 207;
    libis_rmfree(lo);
    libis_rmfree(hi);
    libis_rvec_free(4,x);
  }
  {
    double a[]={1,2},b[]={2};
    int t[]={INT_MIN,INT_MAX},m,n,*u;
    char path[]="libis-array-ops-imat.tmp";
    FILE *fp=fopen(path,"wx");
    if(!fp || fclose(fp)) return 202;
    libis_imat_save(1,2,t,1,"%s",path);
    u=libis_imat_load_allocate(&m,&n,"%s",path);
    if(remove(path) || m!=1 || n!=2 || u[0]!=INT_MIN || u[1]!=INT_MAX) return 203;
    libis_imat_free(u);
    libis_dmat_toeplitz(1,1,b,1,2,a,INT_MIN);
    if(b[0]!=0 || libis_cmat3_get_prec_max(0,1,1,NULL,0,1)!=0) return 204;
    if(libis_dfact(5)!=120 || !isnan(libis_dfact(-1)) || !isinf(libis_dfact(1e300))) return 205;
  }
  {
    rmulti **a=libis_rmat_allocate_prec(2,2,100),**b=libis_rmat_allocate_prec(3,2,100);
    cmulti **c=libis_cmat_allocate_prec(1,1,100),**d=libis_cmat_allocate_prec(1,1,100);
    libis_rmat_set_eye(2,2,a,2);
    libis_rset_d(a[2],1);
    libis_rmat_mpow_rmat_iscalar(2,b,3,a,2,INT_MIN);
    if(libis_rget_d(b[3])!=INT_MIN || libis_rget_d(b[4])!=1) return 200;
    libis_cset_d(c[0],-2);
    libis_cmat_mpow_cmat_iscalar(1,d,1,c,1,-5);
    if(libis_rget_d(C_R(d[0]))!=-0.03125 || !mpfr_zero_p(C_I(d[0]))) return 201;
    libis_rmat_free(2,2,a);
    libis_rmat_free(3,2,b);
    libis_cmat_free(1,1,c);
    libis_cmat_free(1,1,d);
  }
  {
    double a[]={2,3,4,5};
    char **s=libis_svec_allocate(4);
    libis_dmat_swap_rows(2,2,a,2,-1,0);
    libis_dmat_swap_columns(2,2,a,2,0,-1);
    libis_dmat_get_s(2,2,s,2,a,2,'?',-1);
    if(strcmp(s[0],"2") || strcmp(s[3],"5")) return 199;
    libis_svec_free(4,s);
  }
  {
    rmulti **x=libis_rvec_allocate_prec(2,192),*a=libis_rallocate_prec(192);
    cmulti **z=libis_cvec_allocate_prec(2,192);
    libis_rvec_set_unit(2,x,0);
    libis_cvec_set_unit(2,z,0);
    libis_rdeg_angle_rvec_rvec(a,2,x,x);
    if(!mpfr_zero_p(a)) return 196;
    {
      rmulti *y[]={x[1],x[0]};
      cmulti *w[]={z[1],z[0]};
      libis_rdeg_angle_rvec_rvec(a,2,x,y);
      mpfr_sub_ui(a,a,90,MPFR_RNDN);
      if(!mpfr_number_p(a) || fabs(libis_rget_d(a))>1e-50) return 197;
      libis_rdeg_angle_cvec_cvec(a,2,z,w);
      mpfr_sub_ui(a,a,90,MPFR_RNDN);
      if(!mpfr_number_p(a) || fabs(libis_rget_d(a))>1e-50) return 198;
    }
    libis_rvec_print_bin(0,NULL,"empty",INT_MAX);
    libis_rvec_free(2,x);
    libis_cvec_free(2,z);
    libis_rmfree(a);
  }
  {
    double x[]={3e200,4e200},t[]={3e-200,4e-200};
    dcomplex z[2];
    int k;
    Z_SET(z[0],0,x[0]);
    Z_SET(z[1],x[1],0);
    if(!(fabs(libis_dnorm2_dvec(2,x)/5e200-1)<1e-15 &&
         fabs(libis_dnorm2_dvec(2,t)/5e-200-1)<1e-15 &&
         fabs(libis_dnorm2_zvec(2,z)/5e200-1)<1e-15)) return 193;
    if(libis_dmax_abs_zvec_index(2,z,&k)!=x[1] || k!=1) return 194;
    if(libis_ddcos_abs_dvec_dvec(2,t,t)!=1 || libis_ddcos_abs_zvec_zvec(2,z,z)!=1) return 195;
  }
  {
    double x[]={NAN,-INFINITY,DBL_MAX,-2.5};
    dcomplex z[4],a;
    int i,y[4],b[4],want[]={0,INT_MIN,INT_MAX,-2};
    for(i=0;i<4;i++){ Z_SET(z[i],x[i],1); }
    libis_ivec_set_dvec(4,y,x);
    libis_ivec_set_zvec(4,b,z);
    for(i=0;i<4;i++) if(y[i]!=want[i] || b[i]!=want[i]) return 189;
    if(libis_dpow_di(-1,INT_MIN)!=1 || libis_dpow_di(2,-3)!=0.125) return 190;
    Z_SET(a,0,1);
    a=libis_zpow_zi(a,INT_MIN);
    if(Z_R(a)!=1 || Z_I(a)!=0) return 191;
    Z_SET(a,0,1e200);
    a=libis_zpow_zi(a,-1);
    if(Z_R(a)!=0 || Z_I(a)!=-1e-200) return 192;
  }
  {
    char path[]="libis-array-ops-log2.tmp";
    double x[]={-8,0.25},v;
    long long row;
    int i;
    FILE *fp=fopen(path,"wx");
    if(!fp || fclose(fp)) return 185;
    libis_dvec_save_log2_abs(2,x,INT_MAX,"%s",path);
    fp=fopen(path,"r");
    if(!fp) return 186;
    for(i=0;i<2;i++){
      if(fscanf(fp,"%lld%lf",&row,&v)!=2 || row!=(long long)INT_MAX+i || v!=(i?-2:3)) return 187;
    }
    if(fclose(fp) || remove(path)) return 188;
  }
  {
    int x[]={4,1,1,9,0,7},p[6],a[]={4,1,1,9,0,7};
    libis_ivec_sort_index(p,6,x);
    if(!libis_ivec_eq(0,NULL,NULL) || !libis_ivec_eq(6,x,a)) return 182;
    for(int i=1;i<6;i++) if(x[p[i]]<x[p[i-1]]) return 183;
    int *equal=libis_ivec_allocate(4096);
    libis_ivec_set_ones(4096,equal);
    libis_ivec_sort(4096,equal,NULL);
    if(!libis_ivec_all_ge(4096,equal,1)) return 184;
    libis_ivec_free(equal);
  }
  {
    cmulti *c=libis_callocate_prec(8);
    rmulti *r=libis_rallocate_prec(64);
    double d=1.0009765625;
    dcomplex z;
    Z_SET(z,d,0);
    libis_cset_one(c);libis_rset_d(r,d);
    if(!libis_lt_icr(c,c,r,r) || !libis_gt_irc(r,r,c,c) ||
       !libis_lt_icd(c,c,d,d) || !libis_gt_idc(d,d,c,c) ||
       !libis_lt_icz(c,c,z,z) || !libis_gt_izc(z,z,c,c)) return 181;
    libis_cmfree(c);libis_rmfree(r);
  }
  {
    cmulti *a=libis_callocate_prec(64),*b=libis_callocate_prec(64);
    libis_icset_dddd(a,b,0,1,0,1);
    libis_icpow_ci(a,b,a,b,INT_MIN);
    if(!libis_icis_finite(a,b) || mpfr_cmp_ui(C_R(a),1) || mpfr_cmp_ui(C_R(b),1) ||
       !mpfr_zero_p(C_I(a)) || !mpfr_zero_p(C_I(b))) return 180;
    libis_cmfree(a);libis_cmfree(b);
  }
  {
    cmulti *a=libis_callocate_prec(64),*b=libis_callocate_prec(64);
    rmulti *lo=libis_rallocate_prec(64),*hi=libis_rallocate_prec(64);
    libis_icset_dddd(a,b,-2,1,2,1);
    libis_irabs2_c(lo,hi,a,b);
    if(mpfr_cmp_ui(lo,1) || mpfr_cmp_ui(hi,5)) return 178;
    libis_icinv_c(a,b,a,b);
    if(!libis_icis_finite(a,b) || mpfr_cmp_si(C_I(a),-1)>0 ||
       mpfr_cmp_d(C_I(b),-0.2)<0) return 179;
    libis_cmfree(a);libis_cmfree(b);libis_rmfree(lo);libis_rmfree(hi);
  }
  {
    cmulti *a=libis_callocate_prec(64),*b=libis_callocate_prec(64);
    rmulti *r=libis_rallocate_prec(64);
    dcomplex u,v;
    libis_rset_d(r,5); Z_SET(u,1,-2); Z_SET(v,3,4);
    libis_icsub_rz(a,b,r,r,u,v);
    if(mpfr_cmp_si(C_R(a),2) || mpfr_cmp_si(C_R(b),4) ||
       mpfr_cmp_si(C_I(a),-4) || mpfr_cmp_si(C_I(b),2)) return 177;
    libis_cmfree(a);libis_cmfree(b);libis_rmfree(r);
  }
  {
    rmulti *a=libis_rallocate_prec(64), *b=libis_rallocate_prec(64), *mid=libis_rallocate_prec(8);
    libis_irset_d(a,b,-1024,1025);
    libis_irmid_r(mid,a,b);
    if(mpfr_cmp_d(mid,0.5)) return 175;
    libis_rset_one(mid);
    if(libis_cmp_ird(mid,mid,1.0009765625,1.0009765625)>=0 ||
       libis_cmp_idr(1.0009765625,1.0009765625,mid,mid)<=0) return 176;
    libis_rmfree(a);libis_rmfree(b);libis_rmfree(mid);
  }
  {
    rmulti *lo=libis_rallocate_prec(64),*hi=libis_rallocate_prec(64);
    rmulti *mid=libis_rallocate_prec(4),*rad=libis_rallocate_prec(64);
    libis_irset_d(lo,hi,-2,0);
    libis_irinv_r(lo,hi,lo,hi);
    if(!mpfr_inf_p(lo) || !mpfr_signbit(lo) || mpfr_cmp_d(hi,-0.5)) return 172;
    libis_irset_d(lo,hi,-0.0,4);
    libis_irinv_r(lo,hi,lo,hi);
    if(mpfr_cmp_d(lo,0.25) || !mpfr_inf_p(hi) || mpfr_signbit(hi)) return 173;
    libis_irset_d(lo,hi,1,1.03125);
    libis_irmr(mid,rad,lo,hi);
    double m=libis_rget_d(mid), r=libis_rget_d(rad);
    if(m-r>1 || m+r<1.03125) return 174;
    libis_rmfree(lo);libis_rmfree(hi);libis_rmfree(mid);libis_rmfree(rad);
  }
  {
    cmulti *x=libis_callocate_prec(128), *y=libis_callocate_prec(128);
    libis_cset_zero(x); libis_cset_d(y,0.5);
    libis_cpow_cc(y,x,y);
    if(!libis_cis_zero(y)) return 169;
    libis_cpow_cc(y,x,y);
    if(mpfr_cmp_si(C_R(y),1) || !mpfr_zero_p(C_I(y))) return 170;
    libis_cset_dd(x,0,1);libis_cset_d(y,2);
    libis_cpow_cc(y,x,y);
    if(mpfr_cmp_si(C_R(y),-1) || !mpfr_zero_p(C_I(y))) return 171;
    libis_cmfree(x);libis_cmfree(y);
  }
  {
    cmulti *z=libis_callocate_prec(128);
    rmulti *a=libis_rallocate_prec(128);
    libis_cinv_d(z,3);
    mpfr_set_ui(a,1,MPFR_RNDN);
    mpfr_div_ui(a,a,3,MPFR_RNDN);
    if(!mpfr_equal_p(a,C_R(z)) || !mpfr_zero_p(C_I(z))) return 168;
    libis_cmfree(z); libis_rmfree(a);
  }
  {
    cmulti *x=libis_callocate_prec(128),*y=libis_callocate_prec(128);
    void (*inverse[])(cmulti *,cmulti *)={libis_casin_c,libis_cacos_c,libis_casinh_c,libis_cacosh_c,libis_catanh_c};
    void (*forward[])(cmulti *,cmulti *)={libis_csin_c,libis_ccos_c,libis_csinh_c,libis_ccosh_c,libis_ctanh_c};
    for(int i=0;i<5;i++) for(int j=0;j<4;j++){
      double a=j&1 ? 2 : -2,b=j&2 ? 0.5 : -0.5;
      libis_cset_dd(x,a,b);inverse[i](y,x);
      if(i==3 && mpfr_sgn(C_R(y))<0) return 160;
      if(i==1 && mpfr_sgn(C_R(y))<0) return 161;
      forward[i](y,y);
      if(!libis_cis_finite(y) || fabs(libis_rget_d(C_R(y))-a)>1e-14 ||
         fabs(libis_rget_d(C_I(y))-b)>1e-14) return 162+i;
    }
    libis_cset_dd(x,-2,0);
    libis_cacosh_c(x,x);
    if(fabs(libis_rget_d(C_R(x))-acosh(2))>1e-15 ||
       fabs(libis_rget_d(C_I(x))-acos(-1))>1e-15) return 167;
    libis_cmfree(x);libis_cmfree(y);
  }
  {
    cmulti *x=libis_callocate_prec(128);
    libis_cset_zero(x);
    libis_csqrt_c(x,x);
    if(!libis_cis_zero(x)) return 156;
    libis_cset_dd(x,-4,-0.0);
    libis_csqrt_c(x,x);
    if(!mpfr_zero_p(C_R(x)) || mpfr_cmp_si(C_I(x),-2)) return 157;
    libis_cset_dd(x,3,-4);
    libis_csqrt_c(x,x);
    if(mpfr_cmp_si(C_R(x),2) || mpfr_cmp_si(C_I(x),-1)) return 158;
    libis_cset_dd(x,-INFINITY,NAN);
    libis_csqrt_c(x,x);
    if(!mpfr_nan_p(C_R(x)) || !mpfr_inf_p(C_I(x))) return 159;
    libis_cmfree(x);
  }
  {
    cmulti *x=libis_callocate_prec(128);
    libis_cset_dd(x,0,0.5);
    libis_catan_c(x,x);
    if(!mpfr_zero_p(C_R(x)) || fabs(libis_rget_d(C_I(x))-0.5*log(3.0))>1e-15) return 154;
    libis_cset_dd(x,1,1);
    libis_catan_c(x,x);
    if(fabs(libis_rget_d(C_R(x))-0.5*atan2(2.0,-1.0))>1e-15 ||
       fabs(libis_rget_d(C_I(x))-0.25*log(5.0))>1e-15) return 155;
    libis_cmfree(x);
  }
  {
    cmulti *x=libis_callocate_prec(80);
    libis_cset_dd(x,0,1);
    libis_cpow_ci(x,x,INT_MIN);
    if(mpfr_cmp_ui(C_R(x),1) || !mpfr_zero_p(C_I(x))) return 152;
    libis_cset_dd(x,1,1);
    libis_cpow_ci(x,x,-3);
    if(mpfr_cmp_d(C_R(x),-0.25) || mpfr_cmp_d(C_I(x),-0.25)) return 153;
    libis_cmfree(x);
  }
  {
    cmulti *a=libis_callocate_prec(8), *b=libis_callocate_prec(128);
    rmulti *x=C_R(a), *y=C_R(b);
    double d=1.0009765625;
    dcomplex z;
    Z_SET(z,d,0);
    libis_cset_d(a,1); libis_cset_d(b,d);
    libis_ccmp_set_real_imag();
    if(!libis_lt_cr(a,y) || !libis_gt_rc(y,a) || !libis_lt_cd(a,d) ||
       !libis_gt_dc(d,a) || !libis_lt_cz(a,z) || !libis_gt_zc(z,a) ||
       !libis_lt_rz(x,z) || !libis_gt_zr(z,x)) return 150;
    libis_cset_dd(a,1,1); libis_cset_dd(b,1,1);
    libis_ccmp_set_abs_arg();
    if(!libis_eq_cc(a,b)) return 151;
    libis_ccmp_set_real_imag();
    libis_cmfree(a);libis_cmfree(b);
  }
  {
    int x[]={INT_MAX,INT_MAX,INT_MIN}, y[]={1,-1,0};
    if(libis_ivec_sum(2,x)!=INT_MAX || libis_ivec_sum(3,x)!=INT_MAX-1 ||
       libis_daverage_ivec(2,x)!=INT_MAX || !isnan(libis_daverage_ivec(0,NULL))) return 143;
    libis_ivec_add(3,x,y);
    if(x[0]!=INT_MAX || x[1]!=INT_MAX-1) return 144;
    libis_ivec_scale(3,x,-1);
    if(x[2]!=INT_MAX) return 145;
    libis_imat_scale(1,2,x,2,3);
    if(x[0]!=INT_MIN || x[1]!=1-INT_MAX || x[2]!=INT_MAX) return 146;
    libis_imat_set_rand(1,2,x,2,INT_MAX,INT_MAX);
    if(x[0]!=INT_MAX || x[2]!=INT_MAX) return 147;
  }
  {
    double a[9]={0};
    libis_dmat_set_diag_d(2,3,a,3,5,INT_MAX);
    libis_dmat_set_diag_d(2,3,a,3,5,INT_MIN);
    libis_dmat_set_diag_d(2,3,a,3,2,1);
    libis_dmat_set_diag_d(2,3,a,3,-3,-1);
    for(int i=0;i<9;i++) if(a[i]!=(i==1 ? -3 : (i==3 || i==7) ? 2 : 0)) return 142;
  }
  {
    rmulti *x=libis_rallocate_prec(128),*y=libis_rallocate_prec(128),*z=libis_rallocate_prec(8);
    mpfr_set_ui_2exp(x,1,10000,MPFR_RNDN);
    libis_rset_zero(y);
    if(libis_radd_rr_exact(z,x,y) || !mpfr_equal_p(z,x) || libis_rget_prec(z)>128) return 138;
    libis_rset_one(y);
    if(libis_rsub_rr_exact(z,x,y) || libis_rget_significand_bits(z)!=10000) return 139;
    if(libis_radd_rr_exact(z,z,y) || !mpfr_equal_p(z,x)) return 140;
    libis_rset_d(x,1.25); libis_rset_d(y,0.75);
    if(libis_rmul_rr_exact(z,x,y) || mpfr_cmp_d(z,0.9375)) return 141;
    libis_rmfree(x);libis_rmfree(y);libis_rmfree(z);
  }
  {
    rmulti *x=libis_rallocate_prec(64);
    libis_rset_d(x,3);
    libis_rprint(x,"integer=","?",-1);
    if(!libis_ris_integer(x) || !libis_eq_dist_rdd(x,1,2) ||
       libis_eq_dist_rdd(x,NAN,1) || libis_le_dist_rdd(x,1,NAN) ||
       libis_ge_dist_rdd(x,1,NAN) || libis_gt_dist_rdd(x,INFINITY,0) ||
       libis_lt_dist_rdd(x,1,INFINITY)) return 136;
    libis_rset_inf(x,1);
    if(libis_ris_integer(x)) return 137;
    libis_rmfree(x);
  }
  {
    rmulti *x=libis_rallocate_prec(64), *y=libis_rallocate_prec(8);
    libis_rlog_d(y,1.0009765625);
    if(mpfr_cmp_d(y,0.0009765625)) return 131;
    libis_rset_d(x,1024);
    libis_rpow_dr(y,1.0009765625,x);
    if(mpfr_cmp_d(y,2.71875)) return 132;
    libis_rset_d(x,-2);
    libis_rpow_rd(y,x,1.0009765625);
    if(!mpfr_nan_p(y)) return 133;
    libis_rset_zero(x);
    libis_rmul_2exp(y,x,INT_MIN);
    if(!mpfr_zero_p(y)) return 134;
    libis_rdiv_2exp(y,x,INT_MIN);
    if(!mpfr_zero_p(y)) return 135;
    libis_rmfree(x);libis_rmfree(y);
  }
  {
    int dim[]={2,2,2},zero[]={0,0};
    array *empty=libis_array_allocate('c',2,zero), *cube=libis_array_allocate('r',3,dim);
    if(libis_array_inv(empty) || libis_array_rsolve(NULL,cube) ||
       libis_array_lsolve(cube,NULL) || libis_array_lsolve(cube,cube) ||
       libis_array_rsolve(cube,cube) || libis_array_lsolve(empty,empty) ||
       libis_cmat_get_prec_max(0,2,NULL,0)) return 122;
    libis_array_free(empty); libis_array_free(cube);
    for(int k=0;k<4;k++){
      array *a=libis_array_allocate("rcRC"[k],2,dim);
      libis_array_set_zeros(a);
      array *b=libis_array_inv(a), *mask=libis_array_isnan(b);
      for(int i=0;i<4;i++) if(!ARRAY_IVEC(mask,i)) return 123+k;
      libis_array_free(mask); libis_array_free(b);
      libis_array_set_eye(a);
      b=libis_array_inv(a);
      for(int i=0;i<4;i++) if(!matches(b,i,i==0 || i==3)) return 127+k;
      libis_array_free(b); libis_array_free(a);
    }
  }
  {
    int shape[]={1,1,2};
    array *s=libis_array_allocate('s',3,shape);
    libis_array_put(s);
    libis_array_print(s,"s",'g',6);
    libis_array_free(s);
  }
  {
    char *s=NULL;
    double d=1.25;
    libis_dvec_get_svec(1,&s,&d,'?',-1);
    if(!s || strcmp(s,"1.25")) return 120;
    libis_char_del(s);
    libis_icvec_get_svec(0,NULL,NULL,NULL,'e',2);
    libis_irvec_get_svec(0,NULL,NULL,NULL,'e',2);
    if(libis_rvec_get_prec_max(0,NULL) || libis_cvec_get_prec_max(0,NULL) ||
       libis_rvec_get_exp_max(0,NULL) || libis_cvec_get_exp_max(0,NULL)) return 121;
  }
  {
    int n=2;
    array *a=libis_array_allocate('i',1,&n), *finite,*nan,*inf;
    ARRAY_IVEC(a,0)=INT_MIN; ARRAY_IVEC(a,1)=INT_MAX;
    finite=libis_array_isfinite(a); nan=libis_array_isnan(a); inf=libis_array_isinf(a);
    for(int k=0;k<n;k++){
      if(!ARRAY_IVEC(finite,k) || ARRAY_IVEC(nan,k) || ARRAY_IVEC(inf,k)) return 119;
    }
    libis_array_free(a); libis_array_free(finite); libis_array_free(nan); libis_array_free(inf);
  }
  {
    cmulti *x=libis_callocate_prec(64),*y=libis_callocate_prec(64);
    libis_cset_dd(x,0.125,0);
    if(libis_cget_exp(x)!=-2 || libis_rget_exp(C_I(x))) return 114;
    libis_cset_dd(x,0,-0.125);
    if(libis_cget_exp(x)!=-2) return 115;
    libis_cset_dd(x,INFINITY,2);
    if(libis_cget_exp(x) || libis_rget_exp(C_R(x))) return 116;
    libis_cset_dd(x,2,1); libis_cset_dd(y,1,3);
    libis_ccmp_set_real_imag();
    if(!libis_cvec_gt(1,&x,&y) || libis_cvec_gtc(1,&x,&y)) return 117;
    libis_ccmp_set_abs_arg();
    if(libis_cvec_gt(1,&x,&y) || libis_cvec_gtc(1,&x,&y)) return 118;
    libis_ccmp_set_real_imag();
    libis_cmfree(x); libis_cmfree(y);
  }
  {
    rmulti *lo=libis_rallocate_prec(64),*hi=libis_rallocate_prec(64);
    rmulti *a=libis_rallocate_prec(64),*b=libis_rallocate_prec(64);
    double digits=NAN;
    libis_rset_d(lo,-1.75); libis_rset_d(hi,1.75);
    libis_irtrunc2_r(a,b,lo,hi,2);
    if(mpfr_cmp_d(a,-1.5) || mpfr_cmp_d(b,1.5)) return 110;
    libis_irtrunc10_r(a,b,lo,hi,1);
    if(mpfr_cmp_d(a,-1) || mpfr_cmp_d(b,1)) return 111;
    libis_rvec_trunc2_rvec_dvec(1,&a,&lo,&digits);
    if(!mpfr_zero_p(a) || !mpfr_signbit(a)) return 112;
    libis_rmat3_trunc2(1,1,1,&a,1,1,&hi,1,1,NAN);
    if(!mpfr_zero_p(a)) return 148;
    libis_rmat3_trunc10(1,1,1,&a,1,1,&hi,1,1,-INFINITY);
    if(!mpfr_zero_p(a)) return 149;
    libis_rtrunc10_r(a,hi,INT_MIN);
    if(!mpfr_zero_p(a)) return 113;
    libis_rmfree(lo); libis_rmfree(hi); libis_rmfree(a); libis_rmfree(b);
  }
  {
    cmulti *z=libis_callocate_prec(128);
    rmulti *r=C_R(z);
    double a[3];
    dcomplex b[3];
    mpfr_set_d(r,DBL_MAX,MPFR_RNDN);
    mpfr_set_d(C_I(z),-DBL_MAX,MPFR_RNDN);
    libis_dvec_set_irvec(1,a,&r,&r);
    libis_irvec_get_dvec(1,a+1,&r,&r);
    libis_dvec_set_icvec(1,a+2,&z,&z);
    libis_zvec_set_irvec(1,b,&r,&r);
    libis_zvec_set_icvec(1,b+1,&z,&z);
    libis_icvec_get_zvec(1,b+2,&z,&z);
    for(int k=0;k<3;k++){
      if(a[k]!=DBL_MAX || Z_R(b[k])!=DBL_MAX || Z_I(b[k])!=(k ? -DBL_MAX : 0)) return 109;
    }
    libis_cmfree(z);
  }
  {
    rmulti *x[]={libis_rallocate_prec(32),libis_rallocate_prec(32)};
    libis_rset_d(x[0],1); libis_rset_d(x[1],2);
    if(libis_rvec_eq_d2(2,x,1) || !libis_rvec_eq_d2(1,x,1) ||
       !libis_rvec_ge_d2(2,x,1) || libis_rvec_gt_d2(2,x,1) ||
       !libis_rvec_le_d2(2,x,2) || libis_rvec_lt_d2(2,x,2) ||
       !libis_rvec_eq_d2(0,x,2)) return 108;
    libis_rmfree(x[0]); libis_rmfree(x[1]);
  }
  {
    int y[5];
    double a[]={-INFINITY,INFINITY,NAN,-1.75,0.125};
    char *s[]={"-999999999999999999999999","999999999999999999999999",NULL,"-3.5"};
    cmulti *x=libis_callocate_prec(128);
    rmulti *r=C_R(x);
    dcomplex z;
    libis_dvec_get_ivec(5,y,a);
    if(y[0]!=INT_MIN || y[1]!=INT_MAX || y[2] || y[3]!=-1 || y[4]) return 101;
    libis_dvec_get_exp(5,y,a);
    if(y[0] || y[1] || y[2] || y[3]!=1 || y[4]!=-2) return 102;
    libis_ivec_set_svec(4,y,s);
    if(y[0]!=INT_MIN || y[1]!=INT_MAX || y[2] || y[3]!=-3) return 103;
    Z_R(z)=-INFINITY; Z_I(z)=1;
    libis_zvec_get_ivec(1,y,&z);
    if(y[0]!=INT_MIN) return 104;
    mpfr_set_ui(r,2,MPFR_RNDN); mpfr_nextbelow(r);
    libis_rvec_get_ivec(1,y,&r);
    libis_cvec_get_ivec(1,y+1,&x);
    libis_irvec_get_ivec(1,y+2,&r,&r);
    libis_icvec_get_ivec(1,y+3,&x,&x);
    if(y[0]!=1 || y[1]!=1 || y[2]!=1 || y[3]!=1) return 105;
    mpfr_set_inf(r,1);
    if(libis_cget_i(x)!=INT_MAX) return 106;
    mpfr_set_nan(r);
    if(libis_rget_i(r)!=0) return 107;
    libis_cmfree(x);
  }
  {
    int n=2;
    array *s=libis_array_allocate('s',1,&n),*z,*c,*ic,*sign,*d,*i;
    ARRAY_SVEC(s,0)=libis_char_new("-1",NULL);
    ARRAY_SVEC(s,1)=libis_char_new("2+3i",NULL);
    z=libis_array_get_double(s); c=libis_array_get_multi(s); ic=libis_array_get_imulti(s);
    if(ARRAY_TYPE(z)!='z' || Z_I(ARRAY_ZVEC(z,1))!=3 ||
       ARRAY_TYPE(c)!='c' || libis_rget_d(C_I(ARRAY_CVEC0(c,1)))!=3 ||
       ARRAY_TYPE(ic)!='C' || libis_rget_d(C_I(ARRAY_CVEC1(ic,1)))!=3) return 91;
    sign=libis_array_get_sign(z);
    if(ARRAY_IVEC(sign,0)!=-1 || ARRAY_IVEC(sign,1)!=1) return 92;
    i=libis_array_get_sign(sign);
    if(ARRAY_IVEC(i,0)!=-1 || ARRAY_IVEC(i,1)!=1) return 93;
    d=libis_array_get_double(i);
    libis_array_free(sign);
    sign=libis_array_get_sign(d);
    if(ARRAY_IVEC(sign,0)!=-1 || ARRAY_IVEC(sign,1)!=1) return 94;
    libis_array_free(sign); libis_array_free(d); libis_array_free(i);
    libis_array_free(z); libis_array_free(c); libis_array_free(ic); libis_array_free(s);
  }
  {
    char **v=libis_svec_allocate(2);
    char *input[]={"ab",NULL};
    libis_svec_set_all(2,v,"old");
    libis_svec_copy(2,v,input);
    if(v[0]==input[0] || strcmp(v[0],"ab") || v[1]) return 81;
    libis_svec_print(2,v,NULL);
    libis_smat_print(2,1,v,2,NULL);
    libis_svec_set_all(2,v,v[0]);
    if(strcmp(v[0],"ab") || strcmp(v[1],"ab") || v[0]==v[1]) return 82;
    libis_svec_free(2,v);
  }
  {
    cmulti *lo=libis_callocate_prec(8),*hi=libis_callocate_prec(8);
    mpq_t q;
    mpq_init(q);
    mpq_set_ui(q,1,10);
    libis_irset_s(C_R(lo),C_R(hi),"0.1");
    if(mpfr_cmp_q(C_R(lo),q)>=0 || mpfr_cmp_q(C_R(hi),q)<=0) return 71;
    libis_icset_s(lo,hi,"0.1+0.2i");
    if(mpfr_cmp_q(C_R(lo),q)>=0 || mpfr_cmp_q(C_R(hi),q)<=0) return 72;
    mpq_set_ui(q,1,5);
    if(mpfr_cmp_q(C_I(lo),q)>=0 || mpfr_cmp_q(C_I(hi),q)<=0) return 73;
    libis_cset_s(lo,"0.1+0.2i");
    mpfr_set_q(C_I(hi),q,libis_get_round_mode());
    if(!mpfr_equal_p(C_I(lo),C_I(hi))) return 74;
    libis_rset_s(C_R(lo),"[1,2]");
    if(mpfr_cmp_d(C_R(lo),1.5)) return 75;
    libis_cset_s(lo,"[1+2i,3+6i]");
    if(mpfr_cmp_ui(C_R(lo),2) || mpfr_cmp_ui(C_I(lo),4)) return 76;
    mpq_clear(q);
    libis_cmfree(lo); libis_cmfree(hi);
  }
  const char *types="dzrcRC";
  const char *promoted[]={"dzrcRC","zzccCC","rcrcRC","ccccCC","RCRCRC","CCCCCC"};
  for(int i=0;i<6;i++) for(int j=0;j<6;j++) for(int m=1;m<=2;m++) for(int n=1;n<=2;n++){
    array *x=libis_array_allocate(types[i],1,&m), *y=libis_array_allocate(types[j],1,&n);
    libis_array_set_all_d(x,8); libis_array_set_all_d(y,2);
    for(int op=0;op<4;op++){
      array *z=ops[op](x,y);
      if(!z || ARRAY_TYPE(z)!=promoted[i][j] || ARRAY_SIZE(z)!=(m>n?m:n)) return 1;
      for(int k=0;k<ARRAY_SIZE(z);k++){
        if(!matches(z,k,expected[op])){
          fprintf(stderr,"op=%d %c[%d] %c[%d] index=%d\n",op,types[i],m,types[j],n,k);
          return 2;
        }
      }
      libis_array_free(z);
    }
    array *low=libis_array_min2(x,y), *high=libis_array_max2(x,y);
    if(i==j && i>=2){
      if(!low || !high) return 4;
      for(int k=0;k<(m>n?m:n);k++) if(!matches(low,k,2) || !matches(high,k,8)) return 5;
    }else if(low || high) return 6;
    libis_array_free(low); libis_array_free(high);
    for(int same=0;same<=1;same++){
      libis_array_set_all_d(y,same?8:2);
      for(int op=0;op<6;op++){
        array *mask=cmp[op](x,y);
        if(!mask || ARRAY_TYPE(mask)!='i' || ARRAY_SIZE(mask)!=(m>n?m:n)) return 7;
        for(int k=0;k<ARRAY_SIZE(mask);k++)
          if(ARRAY_IVEC(mask,k)!=(same?equal:greater)[op]) return 8;
        libis_array_free(mask);
      }
    }
    libis_array_free(x); libis_array_free(y);
  }
  for(int i=0;i<6;i++){
    int n=0;
    array *empty=libis_array_allocate(types[i],1,&n);
    if(libis_array_max(empty) || libis_array_min(empty)) return 10;
    array *total=libis_array_sum(empty);
    if(!total || !matches(total,0,0)) return 11;
    libis_array_free(total); libis_array_free(empty);
    n=3;
    array *x=libis_array_allocate(types[i],1,&n);
    libis_array_set_grid(x);
    array *lo=libis_array_min(x), *hi=libis_array_max(x);
    total=libis_array_sum(x);
    if(!matches(lo,0,0) || !matches(hi,0,2) || !matches(total,0,3)) return 12;
    libis_array_free(lo); libis_array_free(hi); libis_array_free(total); libis_array_free(x);
  }
  array *bad=libis_array_allocate_scalar('s'), *real=libis_array_allocate_scalar('d');
  for(int op=0;op<4;op++) if(ops[op](bad,real) || ops[op](real,bad)) return 3;
  for(int op=0;op<6;op++) if(cmp[op](bad,real) || cmp[op](real,bad)) return 9;
  libis_array_free(bad); libis_array_free(real);
  return 0;
}
