/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <isys.h>
/** I X = B with two right hand sides and different column strides. */
static int run(int bits)
{
  set_default_prec(bits);
  rmulti **a=rvec_allocate(6),**b=rvec_allocate(8);
  rmulti **lo=rvec_allocate(10),**hi=rvec_allocate(10);
  cmulti **ca=cvec_allocate(6),**cb=cvec_allocate(8);
  cmulti **cl=cvec_allocate(10),**ch=cvec_allocate(10);
  int bad=0;
  for(int i=0;i<6;i++){
    double v=(i==0 || i==4);
    rset_d(a[i],v); cset_dd(ca[i],v,0);
  }
  for(int i=0;i<8;i++){ rset_d(b[i],i+1); cset_dd(cb[i],i+1,-i); }
  for(int mode=0;mode<4;mode++){
    for(int i=0;i<10;i++){
      rset_d(lo[i],99); rset_d(hi[i],99);
      cset_dd(cl[i],99,0); cset_dd(ch[i],99,0);
    }
    if(mode==0) bad|=irmat_lsolve_irmat_irmat(2,2,lo,hi,5,a,a,3,b,b,4);
    if(mode==1) bad|=icmat_lsolve_icmat_icmat(2,2,cl,ch,5,ca,ca,3,cb,cb,4);
    if(mode==2) bad|=icmat_lsolve_icmat_irmat(2,2,cl,ch,5,ca,ca,3,b,b,4);
    if(mode==3) bad|=icmat_lsolve_irmat_icmat(2,2,cl,ch,5,a,a,3,cb,cb,4);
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
  rvec_free(6,a); rvec_free(8,b); rvec_free(10,lo); rvec_free(10,hi);
  cvec_free(6,ca); cvec_free(8,cb); cvec_free(10,cl); cvec_free(10,ch);
  return bad!=0;
}
int main(void)
{
  int bad=0,bits[]={53,128,256,512};
  for(int i=0;i<4;i++) bad|=run(bits[i]);
  return bad;
}
