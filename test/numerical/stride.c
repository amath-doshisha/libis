/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
/** I X = B with two right hand sides and different column strides. */
static int run(int bits)
{
  libis_set_default_prec(bits);
  rmulti **a=libis_rvec_allocate(6),**b=libis_rvec_allocate(8);
  rmulti **lo=libis_rvec_allocate(10),**hi=libis_rvec_allocate(10);
  cmulti **ca=libis_cvec_allocate(6),**cb=libis_cvec_allocate(8);
  cmulti **cl=libis_cvec_allocate(10),**ch=libis_cvec_allocate(10);
  int bad=0;
  for(int i=0;i<6;i++){
    double v=(i==0 || i==4);
    libis_rset_d(a[i],v); libis_cset_dd(ca[i],v,0);
  }
  for(int i=0;i<8;i++){ libis_rset_d(b[i],i+1); libis_cset_dd(cb[i],i+1,-i); }
  for(int mode=0;mode<4;mode++){
    for(int i=0;i<10;i++){
      libis_rset_d(lo[i],99); libis_rset_d(hi[i],99);
      libis_cset_dd(cl[i],99,0); libis_cset_dd(ch[i],99,0);
    }
    if(mode==0) bad|=libis_irmat_lsolve_irmat_irmat(2,2,lo,hi,5,a,a,3,b,b,4);
    if(mode==1) bad|=libis_icmat_lsolve_icmat_icmat(2,2,cl,ch,5,ca,ca,3,cb,cb,4);
    if(mode==2) bad|=libis_icmat_lsolve_icmat_irmat(2,2,cl,ch,5,ca,ca,3,b,b,4);
    if(mode==3) bad|=libis_icmat_lsolve_irmat_icmat(2,2,cl,ch,5,a,a,3,cb,cb,4);
    for(int i=0;i<10;i++){
      int j=i%5+4*(i/5);
      double re=i%5>=2?99:j+1,im=i%5>=2 || mode==2?0:-j;
      rmulti *l=mode?C_R(cl[i]):lo[i],*h=mode?C_R(ch[i]):hi[i];
      if(!mpfr_number_p(l) || !mpfr_number_p(h) || mpfr_cmp_d(l,re) || mpfr_cmp_d(h,re) ||
         (mode && (!mpfr_number_p(C_I(cl[i])) || !mpfr_number_p(C_I(ch[i])) ||
                   mpfr_cmp_d(C_I(cl[i]),im) || mpfr_cmp_d(C_I(ch[i]),im)))){
        fprintf(stderr,"stride bits=%d mode=%d index=%d\n",bits,mode,i);
        bad=1;
      }
    }
  }
  libis_rvec_free(6,a); libis_rvec_free(8,b); libis_rvec_free(10,lo); libis_rvec_free(10,hi);
  libis_cvec_free(6,ca); libis_cvec_free(8,cb); libis_cvec_free(10,cl); libis_cvec_free(10,ch);
  return bad!=0;
}
int main(void)
{
  int bad=0,bits[]={53,128,256,512};
  for(int i=0;i<4;i++) bad|=run(bits[i]);
  return bad;
}
