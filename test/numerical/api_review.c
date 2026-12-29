/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
#include <stdlib.h>

#define CHECK(expr) do { if(!(expr)){ fprintf(stderr,"%s:%d: %s\n",__func__,__LINE__,#expr); exit(1); } } while(0)
#define D libis_rget_d
#define R libis_rset_d
#define C libis_cset_dd

static void digits(void)
{
  rmulti **x=libis_rvec_allocate(4), **y=libis_rvec_allocate(4);
  R(x[0],-137); R(x[1],0); R(x[2],19); R(x[3],-31);
  libis_rmat3_trunc10(2,1,2,y,2,1,x,2,1,2.5);
  CHECK(D(y[0])==-130 && D(y[2])==19 && D(y[3])==-31);
  CHECK(D(y[1])==0);
  libis_rmat3_trunc2(2,1,2,y,2,1,x,2,1,3);
  CHECK(D(y[0])==-128 && D(y[1])==0 && D(y[2])==16 && D(y[3])==-28);
  /* Rounding the logarithm of a value just below a power of two can
     select the next binade and incorrectly truncate the result to zero. */
  libis_rround(y[0],3);
  R(x[0],1.999);
  libis_rtrunc2_r(y[0],x[0],1);
  CHECK(D(y[0])==1 && libis_rget_prec(y[0])==3);
  R(x[0],-1.999);
  libis_rtrunc2_r(y[0],x[0],2);
  CHECK(D(y[0])==-1.5);
  libis_rtrunc2_r(x[0],x[0],3);
  CHECK(D(x[0])==-1.75);
  libis_rround(y[0],4);
  R(x[0],9.999);
  libis_rtrunc10_r(y[0],x[0],1);
  CHECK(D(y[0])==9);
  R(x[0],-99.99);
  libis_rtrunc10_r(x[0],x[0],2);
  CHECK(D(x[0])==-99);
  libis_rvec_free(4,x); libis_rvec_free(4,y);
  array *a=libis_array_allocate_scalar('r'), *b=libis_array_allocate_scalar('d');
  ARRAY_DVEC(b,0)=3;
  CHECK(!libis_array_trunc2(NULL,b) && !libis_array_trunc2(a,NULL));
  R(ARRAY_RVEC(a,0),-31);
  array *v=libis_array_trunc2(a,b);
  CHECK(v && D(ARRAY_RVEC(v,0))==-28);
  libis_array_free(v); libis_array_free(a); libis_array_free(b);
}

static void arrays(void)
{
  int dims[]={2,1,3}, bad[]={2,1,4};
  array *a=libis_array_allocate('d',1,dims), *b=libis_array_allocate('d',3,dims);
  array *c=libis_array_allocate('d',3,bad);
  CHECK(libis_array_compatible_dim_check(a,b) && !libis_array_compatible_dim_check(c,b));
  int *shape=libis_array_get_inclusion_dim(a,b);
  CHECK(shape[0]==2 && shape[1]==1 && shape[2]==3);
  libis_ivec_free(shape); libis_array_free(a); libis_array_free(b); libis_array_free(c);
  a=libis_array_allocate_scalar('a');
  ARRAY_AVEC(a,0)=libis_array_allocate_scalar('d');
  ARRAY_DVEC(ARRAY_AVEC(a,0),0)=17;
  b=libis_array_copy(a); c=libis_array_clone(a);
  libis_array_free(a);
  ARRAY_DVEC(ARRAY_AVEC(b,0),0)=23;
  CHECK(ARRAY_DVEC(ARRAY_AVEC(c,0),0)==17);
  for(int i=0;i<8;i++) libis_array_print(b,"nested",'g',4);
  CHECK(ARRAY_DVEC(ARRAY_AVEC(b,0),0)==23);
  libis_array_free(b); libis_array_free(c);
  a=libis_array_allocate_scalar('r'); b=libis_array_allocate_scalar('r');
  R(ARRAY_RVEC(a,0),2); R(ARRAY_RVEC(b,0),5);
  for(int i=0;i<8;i++){
    c=libis_array_pow(a,b);
    CHECK(c && ARRAY_SIZE(c)==1 && ARRAY_NDIM(c)==ARRAY_NDIM(a) && D(ARRAY_RVEC(c,0))==32);
    libis_array_free(c);
  }
  libis_array_free(a); libis_array_free(b);
}

static void symbolic(void)
{
  libis_func_init();
  func_t *parent=libis_func_scope_table(0);
  libis_func_eval(libis_func_script("begin(x,y)"));
  CHECK(libis_func_scope_table(0)!=parent);
  func_t *v=libis_func_cvec(3), *g=libis_func_complex();
  for(int i=0;i<=2;i+=2){
    C(libis_func_complex_p(g),3+i,-4-i);
    libis_func_cvec_set(v,i,g);
  }
  libis_func_del(g);
  CHECK(D(C_R(libis_func_cvec_at(v,0)))==3 && D(C_I(libis_func_cvec_at(v,0)))==-4);
  CHECK(D(C_R(libis_func_cvec_at(v,2)))==5 && D(C_I(libis_func_cvec_at(v,2)))==-6);
  libis_func_del(v);
  func_t *list=libis_func_eval(libis_func_script("{x+1,y^2+2}"));
  func_t *last=list->a[1];
  func_t *found=libis_func_list_find_last_var1n(list);
  CHECK(found && found==last);
  libis_func_del(found);
  func_t *end=libis_func_end();
  CHECK(libis_func_asize(end)==0 && !libis_func_end_eval(end));
  CHECK(libis_func_scope_table(0)==parent);
  libis_func_clear();
  CHECK(libis_func_new_del_check_sum()==0);
}

static void intervals(void)
{
  double lo[]={1,7,2}, hi[]={11,9,3};
  rmulti **a=libis_rvec_allocate(12), **b=libis_rvec_allocate(12);
  cmulti **z=libis_cvec_allocate(12), **w=libis_cvec_allocate(12);
  rmulti **l=libis_rvec_allocate(4), **h=libis_rvec_allocate(4);
  cmulti **p=libis_cvec_allocate(4), **q=libis_cvec_allocate(4);
  for(int j=0;j<4;j++) for(int i=0;i<3;i++){
    int k=3*j+i;
    R(a[k],lo[i]+j); R(b[k],hi[i]+j);
    C(z[k],lo[i]+j,1); C(w[k],hi[i]+j,2);
  }
  /* Midpoints 6, 8, 2.5 select rows 1 and 2. Upper endpoints select row 0. */
  for(int op=0;op<3;op++){
    int t=(op+1)%3;
    if(op==0){
      libis_irmat3_max(3,2,2,l,h,2,1,a,b,3,2);
      libis_icmat3_max(3,2,2,p,q,2,1,z,w,3,2);
    }else if(op==1){
      libis_irmat3_min(3,2,2,l,h,2,1,a,b,3,2);
      libis_icmat3_min(3,2,2,p,q,2,1,z,w,3,2);
    }else{
      libis_irmat3_umax(3,2,2,l,h,2,1,a,b,3,2);
      libis_icmat3_umax(3,2,2,p,q,2,1,z,w,3,2);
    }
    for(int j=0;j<4;j++){
      CHECK(D(l[j])==lo[t]+j && D(h[j])==hi[t]+j);
      CHECK(D(C_R(p[j]))==lo[t]+j && D(C_R(q[j]))==hi[t]+j);
      CHECK(D(C_I(p[j]))==1 && D(C_I(q[j]))==2);
    }
  }
  libis_rvec_free(12,a); libis_rvec_free(12,b); libis_cvec_free(12,z); libis_cvec_free(12,w);
  libis_rvec_free(4,l); libis_rvec_free(4,h); libis_cvec_free(4,p); libis_cvec_free(4,q);
}

static void toda(void)
{
  /* L=[1 0 0;4 1 0;0 5 1].
     R has diagonal 2,3,6 and unit superdiagonal. */
  double expected[]={2,8,0,1,7,15,0,1,11};
  rmulti **a=libis_rvec_allocate(15), **q=libis_rvec_allocate(3), **e=libis_rvec_allocate(2);
  for(int i=0;i<15;i++) R(a[i],99);
  R(q[0],2); R(q[1],3); R(q[2],6); R(e[0],4); R(e[1],5);
  libis_riep_ext_dh_toda_qe_to_a(3,1,1,a,5,q,3,e,2,0);
  for(int j=0;j<3;j++) for(int i=0;i<5;i++)
    CHECK(D(a[i+5*j])==(i<3?expected[i+3*j]:99));
  libis_rvec_free(15,a); libis_rvec_free(3,q); libis_rvec_free(2,e);
}

static void reflectors(void)
{
  for(int m=2;m<=3;m++){
    int n=5-m;
    double a[6], h[]={1,1,0};
    dcomplex z[6], g[]={{1,0},{0,1},{0,0}};
    rmulti **r=libis_rvec_allocate(6), **s=libis_rvec_allocate(6), **u=libis_rvec_allocate(3);
    cmulti **b=libis_cvec_allocate(6), **c=libis_cvec_allocate(6), **v=libis_cvec_allocate(3);
    for(int i=0;i<6;i++){
      a[i]=i+1; R(r[i],i+1); C(b[i],i+1,0); Z_SET(z[i],i+1,0);
    }
    for(int i=0;i<3;i++){ R(u[i],h[i]); C(v[i],Z_R(g[i]),Z_I(g[i])); }
    libis_dhouseholder_left(m,n,a,m,0,h,1);
    libis_zhouseholder_left(m,n,z,m,0,g,1);
    libis_rhouseholder_left(m,n,s,m,r,m,0,u,u[0]);
    libis_chouseholder_left(m,n,c,m,b,m,0,v,u[0]);
    /* I-hh* swaps and negates the first two rows, with phases i and -i for g. */
    for(int j=0;j<n;j++) for(int i=0;i<m;i++){
      int k=i+m*j;
      double real=i==2?k+1:0, imag=i==0?k+2:i==1?-k:0;
      double ref=i==2?k+1:i==0?-(k+2):-k;
      CHECK(a[k]==ref && D(s[k])==ref);
      CHECK(Z_R(z[k])==real && Z_I(z[k])==imag);
      CHECK(D(C_R(c[k]))==real && D(C_I(c[k]))==imag);
    }
    R(u[0],2); R(u[1],1); C(v[1],1,0);
    libis_rhouseholder_left(m,n,s,m,r,m,1,u,u[0]);
    libis_chouseholder_left(m,n,c,m,b,m,1,v,u[0]);
    for(int i=0;i<6;i++){
      int want=(i%m==1?-1:1)*(i+1);
      CHECK(D(s[i])==want && D(C_R(c[i]))==want);
    }
    libis_rhouseholder_right(m,n,s,m,r,m,1,u,u[0]);
    libis_chouseholder_right(m,n,c,m,b,m,1,v,u[0]);
    for(int i=0;i<6;i++){
      int want=(i/m==1?-1:1)*(i+1);
      CHECK(D(s[i])==want && D(C_R(c[i]))==want);
    }
    libis_rvec_free(6,r); libis_rvec_free(6,s); libis_rvec_free(3,u);
    libis_cvec_free(6,b); libis_cvec_free(6,c); libis_cvec_free(3,v);
  }
  for(int j=0;j<2;j++){
    dcomplex x[]={{j?-3:0,j?0:3},{4,0}}, h[2];
    double alpha;
    libis_zhouseholder_vec(2,0,h,&alpha,x);
    /* Apply h directly, independently of the matrix routines. */
    double re=0,im=0;
    for(int i=0;i<2;i++){
      re+=Z_R(h[i])*Z_R(x[i])+Z_I(h[i])*Z_I(x[i]);
      im+=Z_R(h[i])*Z_I(x[i])-Z_I(h[i])*Z_R(x[i]);
    }
    for(int i=0;i<2;i++){
      double r=Z_R(x[i])-alpha*(re*Z_R(h[i])-im*Z_I(h[i]));
      double t=Z_I(x[i])-alpha*(im*Z_R(h[i])+re*Z_I(h[i]));
      CHECK(fabs(r-(i==0 && j?-5:0))<1e-13 && fabs(t-(i==0 && !j?5:0))<1e-13);
    }
  }
}

static void svd(void)
{
  /* A=[1 2 3;4 5 6], w=A^T[1;0]. Hold the supplied denominator fixed. */
  double a[]={1,4,2,5,3,6}, w[]={1,2,3}, x[]={2,-1,3,1,-2}, jac[25];
  libis_dhpsvd_jacobi_mat(2,3,jac,5,a,2,x,x+2,w,-0.5,2);
  for(int j=0;j<5;j++){
    double f[2][5], delta=1.0/1024;
    for(int k=0;k<2;k++){
      double y[5];
      for(int i=0;i<5;i++) y[i]=x[i]+(i==j?(k?delta:-delta):0);
      double sigma=(y[2]+2*y[3]+3*y[4])/2;
      f[k][0]=2*sigma-sigma*y[0];
      f[k][1]=4*y[2]+5*y[3]+6*y[4]-sigma*y[1];
      for(int i=0;i<3;i++) f[k][2+i]=(i+1)*y[0]+(i+4)*y[1]-sigma*y[2+i];
    }
    for(int i=0;i<5;i++) CHECK(jac[i+5*j]==(f[1][i]-f[0][i])/(2*delta));
  }
}

static void eigen(void)
{
  rmulti **a=libis_rvec_allocate(16), **x=libis_rvec_allocate(8), **ref=libis_rvec_allocate(8);
  rmulti **l=libis_rvec_allocate(2), **d=libis_rvec_allocate(2);
  cmulti **b=libis_cvec_allocate(16), **y=libis_cvec_allocate(8), **goal=libis_cvec_allocate(8);
  cmulti **q=libis_cvec_allocate(2), **p=libis_cvec_allocate(2);
  for(int i=0;i<16;i++){
    double t=i%5==0?2+i/5:0;
    R(a[i],t); C(b[i],t,0);
  }
  for(int i=0;i<8;i++){
    R(x[i],i==1 || i==4); C(y[i],i==1 || i==4,0);
    R(ref[i],i==0 || i==5); C(goal[i],i==0 || i==5,0);
  }
  for(int j=0;j<2;j++){
    R(l[j],3-j); C(q[j],3-j,0); R(d[j],2+j); C(p[j],2+j,0);
  }
  libis_reig_sort_value_guide(4,2,l,x,4,d);
  libis_ceig_sort_value_guide(4,2,q,y,4,p);
  for(int i=0;i<8;i++){
    CHECK(D(x[i])==(i==0 || i==5) && D(C_R(y[i]))==(i==0 || i==5));
    R(ref[i],i==1 || i==4); C(goal[i],i==1 || i==4,0);
  }
  for(int j=0;j<2;j++) CHECK(D(l[j])==2+j && D(C_R(q[j]))==2+j);
  libis_reig_sort_vector_guide(4,2,l,x,4,ref,4);
  libis_ceig_sort_vector_guide(4,2,q,y,4,goal,4);
  for(int i=0;i<8;i++) CHECK(D(x[i])==(i==1 || i==4) && D(C_R(y[i]))==(i==1 || i==4));
  for(int j=0;j<2;j++) CHECK(D(l[j])==3-j && D(C_R(q[j]))==3-j);
  CHECK(!libis_ireig_krawczyk(4,2,ref,4,d,a,4,x,4,l,0));
  CHECK(!libis_iceig_krawczyk(4,2,goal,4,p,b,4,y,4,q,0));
  for(int i=0;i<8;i++) CHECK(D(ref[i])==0 && D(C_R(goal[i]))==0 && D(C_I(goal[i]))==0);
  for(int j=0;j<2;j++) CHECK(D(d[j])==0 && D(C_R(p[j]))==0 && D(C_I(p[j]))==0);
  /* A shifted estimate needs a nonzero enclosure covering the known eigenvalue. */
  R(l[0],3.125); C(q[0],3.125,0);
  CHECK(!libis_ireig_krawczyk(4,2,ref,4,d,a,4,x,4,l,0));
  CHECK(!libis_iceig_krawczyk(4,2,goal,4,p,b,4,y,4,q,0));
  CHECK(D(d[0])==0.5 && D(C_R(p[0]))==0.25);
  R(l[0],3); C(q[0],3,0);
  /* A repeated eigenvalue makes the bordered system singular. */
  C(b[0],3,0);
  CHECK(libis_iceig_1pair_krawczyk(4,goal,b,4,y,q[0],0)!=0);
  for(int i=0;i<5;i++) CHECK(isnan(D(C_R(goal[i]))));
  R(a[0],3); R(l[1],3);
  CHECK(libis_ireig_krawczyk(4,2,ref,4,d,a,4,x,4,l,0)!=0);
  CHECK(isnan(D(d[0])) && isnan(D(d[1])));
  R(a[0],2);
  R(ref[0],91);
  libis_reig_hqr_mt(3,2,ref,4,p,a,4,0);
  CHECK(D(ref[0])==91 && isnan(D(C_R(p[0]))) && isnan(D(C_R(p[1]))));
  libis_reig_hqr_mt(2,2,ref,4,p,a,4,0);
  CHECK(D(C_R(p[0]))==3 && D(C_R(p[1]))==2);
  /* Symmetric tridiagonal matrix with exact lowest eigenvalue 3-sqrt(2).
     The input is rounded to double. Check against a 256-bit reference. */
  for(int i=0;i<9;i++){
    int offset=abs(i%3-i/3);
    R(a[i],offset==0?3:offset==1);
    C(b[i],D(a[i]),0);
  }
  R(x[0],-0.5); R(x[1],sqrt(0.5)); R(x[2],-0.5);
  for(int i=0;i<3;i++) C(y[i],D(x[i]),0);
  R(l[0],3-sqrt(2.0)); C(q[0],D(l[0]),0);
  for(int i=0;i<3;i++){
    mpfr_set_prec(ref[i],128);
    mpfr_set_prec(C_R(goal[i]),128); mpfr_set_prec(C_I(goal[i]),128);
  }
  mpfr_set_prec(d[0],128);
  mpfr_set_prec(C_R(p[0]),128); mpfr_set_prec(C_I(p[0]),128);
  CHECK(libis_ireig_krawczyk(3,0,ref,3,d,a,3,x,3,l,0)==0);
  CHECK(libis_iceig_krawczyk(3,0,goal,3,p,b,3,y,3,q,0)==0);
  CHECK(!libis_ireig_krawczyk(3,1,ref,3,d,a,3,x,3,l,0));
  CHECK(!libis_iceig_krawczyk(3,1,goal,3,p,b,3,y,3,q,0));
  mpfr_t err;
  mpfr_init2(err,256);
  mpfr_sqrt_ui(err,2,MPFR_RNDN);
  mpfr_ui_sub(err,3,err,MPFR_RNDN);
  mpfr_sub(err,err,l[0],MPFR_RNDN);
  CHECK(mpfr_cmpabs(err,d[0])<=0 && mpfr_cmpabs(err,C_R(p[0]))<=0);
  CHECK(D(d[0])<1e-13 && D(C_R(p[0]))<1e-13);
  mpfr_clear(err);
  libis_rvec_free(16,a); libis_rvec_free(8,x); libis_rvec_free(8,ref);
  libis_rvec_free(2,l); libis_rvec_free(2,d);
  libis_cvec_free(16,b); libis_cvec_free(8,y); libis_cvec_free(8,goal);
  libis_cvec_free(2,q); libis_cvec_free(2,p);
}

static void equations(void)
{
  libis_func_eval(libis_func_script("begin(x)"));
  {
    func_t *(*basis[])(func_t *,int)={libis_func_poly_list_buchberger,
      libis_func_poly_list_buchberger_simple,libis_func_poly_list_buchberger_selected,
      libis_func_poly_list_reduced_groebner};
    for(int i=0;i<4;i++){
      func_t *a=libis_func_list(2);
      libis_func_aset(a,0,libis_func_var1(0,1));
      libis_func_aset(a,1,libis_func_add(libis_func_var1(0,1),libis_func_one()));
      a=basis[i](a,0);
      CHECK(libis_func_asize(a)==1 && libis_func_is_one(libis_func_aget(a,0)));
      libis_func_del(a);
      a=libis_func_list(2);
      libis_func_aset(a,0,libis_func_zero());
      libis_func_aset(a,1,libis_func_bigint_int(5,1));
      a=basis[i](a,0);
      CHECK(libis_func_asize(a)==1 && libis_func_is_one(libis_func_aget(a,0)));
      libis_func_del(a);
    }
  }
  CHECK(libis_func_mat_solve(libis_func_rmat(2,2),libis_func_cvec(1))==NULL);
  CHECK(libis_func_mat_solve(libis_func_cmat(1,2),libis_func_rvec(2))==NULL);
  CHECK(libis_func_poly_solve_linear(libis_func_var1(0,2))==NULL);
  CHECK(libis_func_poly_solve_degree_n(libis_func_one())==NULL);
  {
    func_t *a=libis_func_add_new(3);
    libis_func_aset(a,0,libis_func_var1(0,3));
    libis_func_aset(a,1,libis_func_var1(1,2));
    libis_func_aset(a,2,libis_func_var1(0,1));
    CHECK(libis_func_poly_n_var(a)==2 && libis_func_poly_var1n(a)==-1);
    libis_func_del(a);
    a=libis_func_add_new(0);
    CHECK(libis_func_poly_degree_max(a)==0 && libis_func_poly_var1n(a)==-1);
    libis_func_del(a);
    a=libis_func_add_new(2);
    libis_func_aset(a,0,libis_func_one());
    libis_func_aset(a,1,libis_func_one());
    libis_func_set_power(a,3);
    a=libis_func_expand_add_pow_n(a);
    CHECK(libis_func_is_bigint(a) && D(libis_func_bigint_p(a)->num)==8);
    libis_func_del(a);
  }
  {
    cmulti **v=libis_cvec_allocate_prec(4,80);
    func_t *a=libis_func_arg2_new("pow",libis_func_var1(0,1),libis_func_bigint_int(2,1));
    C(v[0],2,0); C(v[1],3,0);
    libis_icvec_func(v[2],v[3],a,1,v,v+1);
    CHECK(D(C_R(v[2]))==4 && D(C_R(v[3]))==9);
    libis_icvec_func_list(1,v+2,v+3,a,1,v,v+1);
    CHECK(libis_cis_nan(v[2]) && libis_cis_nan(v[3]));
    libis_func_del(a);
    libis_cvec_free(4,v);
  }
  {
    func_t *a=libis_func_list(1),*g;
    libis_func_aset(a,0,libis_func_var1(0,1));
    g=libis_func_grad(a,NULL);
    CHECK(libis_func_is_one(libis_func_aget(libis_func_aget(g,0),0)));
    libis_func_del(g);
    a=libis_func_pow_n(libis_func_inf(),-2);
    CHECK(libis_func_is_zero(a));
    libis_func_del(a);
  }
  {
    func_t *r0=libis_func_real_str("0.375");
    func_t *q=libis_func_number_pull(libis_func_real_get_bigint(r0));
    CHECK(libis_func_is_bigint(q));
    CHECK(D(libis_func_bigint_p(q)->num)==3 && D(libis_func_bigint_p(q)->den)==8);
    libis_func_del(q);
    libis_func_del(r0);
  }
  {
    func_t *a=libis_func_list(0),*v=libis_func_ivec(3);
    CHECK(libis_func_size(v)==3);
    libis_func_ivec_p_resize(v,0);
    CHECK(libis_func_size(v)==0);
    libis_func_a_insert(a,0,v);
    libis_func_a_insert(a,1,libis_func_list(2));
    libis_func_a_insert(a,1,libis_func_list(1));
    CHECK(libis_func_asize(a)==3 && libis_func_aget(a,0)==v &&
          libis_func_size(libis_func_aget(a,2))==2);
    libis_func_del(a);
  }
  func_t *f=libis_func_eval(libis_func_script("{x^2-2}"));
  rmulti **x=libis_rvec_allocate(1), **e=libis_rvec_allocate(1);
  cmulti **z=libis_cvec_allocate(1), **r=libis_cvec_allocate(1);
  for(int limit=0;limit<=1;limit++){
    R(x[0],1); C(z[0],1,0);
    CHECK(libis_rsolve_newton(1,x,f,limit,0)==RSOLVE_NEWTON_FAILED_STEPMAX);
    CHECK(libis_csolve_newton(1,z,f,limit,0)==1);
    /* Limit exit leaves residual -1 or 1/4. */
    double root=limit?1.5:1, residual=limit?0.25:-1;
    CHECK(D(x[0])==root && D(x[0])*D(x[0])-2==residual);
    CHECK(D(C_R(z[0]))==root && D(C_I(z[0]))==0);
  }
  R(x[0],0); C(z[0],0,0); C(r[0],1,1);
  CHECK(libis_rsolve_krawczyk(1,e,x,f,0)!=0 && isnan(D(e[0])));
  CHECK(libis_csolve_krawczyk(1,r,z,f,0)!=0 && isnan(D(C_R(r[0]))));
  libis_func_del(f);
  f=libis_func_eval(libis_func_script("{x-2}"));
  R(x[0],1); C(z[0],1,0);
  CHECK(!libis_rsolve_newton(1,x,f,4,0) && D(x[0])==2);
  CHECK(!libis_csolve_newton(1,z,f,4,0) && D(C_R(z[0]))==2 && D(C_I(z[0]))==0);
  R(e[0],0);
  CHECK(libis_csolve_newton_adjust(1,z,f,NULL,e[0],0,2,2,4,0)==0);
  CHECK(libis_csolve_newton_adjust(1,z,f,NULL,e[0],1,2,2,4,0)>0);
  CHECK(!libis_rsolve_krawczyk(1,e,x,f,0) && D(e[0])==0);
  CHECK(!libis_csolve_krawczyk(1,r,z,f,0) && D(C_R(r[0]))==0);
  libis_rvec_free(1,x); libis_rvec_free(1,e); libis_cvec_free(1,z); libis_cvec_free(1,r);
  libis_func_del(f); libis_func_end_eval(libis_func_end()); libis_func_clear();
  CHECK(libis_func_new_del_check_sum()==0);
}

static void magnitude(void)
{
  cmulti *x=libis_callocate_prec(80);
  rmulti *r=libis_rallocate_prec(53), *w=libis_rallocate_prec(53);
  mpfr_set_ui_2exp(C_R(x),1,mpfr_get_emax()-1,MPFR_RNDN);
  mpfr_set_zero(C_I(x),-1);
  libis_rabs_c(r,x);
  CHECK(mpfr_equal_p(r,C_R(x)));
  mpfr_set_ui_2exp(C_R(x),1,mpfr_get_emin(),MPFR_RNDN);
  libis_rabs_c_ws(r,x,1,&w);
  CHECK(mpfr_equal_p(r,C_R(x)));
  libis_catan_c(x,x);
  CHECK(mpfr_zero_p(C_I(x)) && mpfr_signbit(C_I(x)));
  libis_cmfree(x); libis_rmfree(r); libis_rmfree(w);
}

int main(void)
{
  magnitude();
  digits();
  equations();
  eigen();
  reflectors(); svd();
  intervals(); toda();
  arrays(); symbolic();
  return 0;
}
