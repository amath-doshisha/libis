/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */

/** Enclose the magnitude of an axis interval. Both inputs are borrowed. */
static void axis_distance(mpfr_ptr lo,mpfr_ptr hi,mpfr_srcptr a,mpfr_srcptr b)
{
  int a_is_farther=mpfr_cmpabs(a,b)>0;
  if(mpfr_sgn(a)<=0 && mpfr_sgn(b)>=0) mpfr_set_zero(lo,1);
  else mpfr_abs(lo,a_is_farther ? b : a,MPFR_RNDD);
  mpfr_abs(hi,a_is_farther ? a : b,MPFR_RNDU);
}

/* Locate possible residues of 2*x/pi mod 4. The enclosing quotient must
 * never be rounded inward. Wide or unresolved ranges include every residue. */
static unsigned quarter_turns(mpfr_srcptr a,mpfr_srcptr b)
{
  mpfr_prec_t p=mpfr_get_prec(a)>mpfr_get_prec(b)?mpfr_get_prec(a):mpfr_get_prec(b);
  if(p>INT_MAX-32) return 15;
  mpfr_t l,h,pi0,pi1;
  mpfr_inits2(p+32,l,h,pi0,pi1,(mpfr_ptr)0);
  mpfr_const_pi(pi0,MPFR_RNDD);
  mpfr_const_pi(pi1,MPFR_RNDU);
  mpfr_div_2ui(pi0,pi0,1,MPFR_RNDD);
  mpfr_div_2ui(pi1,pi1,1,MPFR_RNDU);
  mpfr_div(l,a,mpfr_sgn(a)<0?pi0:pi1,MPFR_RNDD);
  mpfr_div(h,b,mpfr_sgn(b)<0?pi1:pi0,MPFR_RNDU);
  unsigned mask=15;
  if(mpfr_fits_slong_p(l,MPFR_RNDD) && mpfr_fits_slong_p(h,MPFR_RNDU)){
    long i=mpfr_get_si(l,MPFR_RNDU), j=mpfr_get_si(h,MPFR_RNDD);
    mask=0;
    while(i<=j){
      mask|=1u<<((unsigned long)i%4);
      if(i==j || mask==15) break;
      ++i;
    }
  }
  mpfr_clears(l,h,pi0,pi1,(mpfr_ptr)0);
  return mask;
}

static int periodic_image(const char *op,mpfr_ptr lo,mpfr_ptr hi,mpfr_srcptr a,mpfr_srcptr b)
{
  unsigned mask=quarter_turns(a,b);
  if(STR_EQ(op,"tan")){
    if(mask&10) return 0;
    mpfr_tan(lo,a,MPFR_RNDD);
    mpfr_tan(hi,b,MPFR_RNDU);
    return 1;
  }
  int sine=STR_EQ(op,"sin");
  int (*f)(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t)=sine?mpfr_sin:mpfr_cos;
  mpfr_t tmp;
  mpfr_init2(tmp,mpfr_get_prec(lo));
  f(lo,a,MPFR_RNDD);
  f(tmp,b,MPFR_RNDD);
  mpfr_min(lo,lo,tmp,MPFR_RNDD);
  f(hi,a,MPFR_RNDU);
  f(tmp,b,MPFR_RNDU);
  mpfr_max(hi,hi,tmp,MPFR_RNDU);
  if(mask&(sine?8:4)) mpfr_set_si(lo,-1,MPFR_RNDD);
  if(mask&(sine?2:1)) mpfr_set_ui(hi,1,MPFR_RNDU);
  mpfr_clear(tmp);
  return 1;
}

/* Away from the origin and cut the extrema of arg occur at corners.
 * Use +pi on the negative axis, including stored negative imaginary zero. */
static int phase_image(mpfr_ptr lo,mpfr_ptr hi,mpfr_srcptr a,mpfr_srcptr b,
                       mpfr_srcptr c,mpfr_srcptr d)
{
  if(!mpfr_number_p(c) || !mpfr_number_p(d) || mpfr_greater_p(c,d)) return 0;
  if(mpfr_sgn(c)<=0 && mpfr_sgn(d)>=0){
    if(mpfr_sgn(a)<=0 && mpfr_sgn(b)>=0) return 0;
    if(mpfr_sgn(b)<0 && mpfr_sgn(c)<0){
      mpfr_const_pi(hi,MPFR_RNDU);
      mpfr_neg(lo,hi,MPFR_RNDD);
      return 1;
    }
  }
  mpfr_t tmp,zero;
  mpfr_inits2(mpfr_get_prec(lo),tmp,zero,(mpfr_ptr)0);
  mpfr_set_zero(zero,1);
  mpfr_set_inf(lo,1);
  mpfr_set_inf(hi,-1);
  for(int k=0;k<4;k++){
    mpfr_srcptr x=k&1?a:b, y=k&2?c:d;
    if(mpfr_zero_p(y)) y=zero;
    mpfr_atan2(tmp,y,x,MPFR_RNDD);
    mpfr_min(lo,lo,tmp,MPFR_RNDD);
    mpfr_atan2(tmp,y,x,MPFR_RNDU);
    mpfr_max(hi,hi,tmp,MPFR_RNDU);
  }
  mpfr_clears(tmp,zero,(mpfr_ptr)0);
  return 1;
}

/** Real monotone branches only. Reject inputs outside the specified domain. */
static int real_image(const char *op,mpfr_ptr lo,mpfr_ptr hi,mpfr_srcptr a,mpfr_srcptr b,unsigned long n)
{
  int (*fn)(mpfr_ptr,mpfr_srcptr,mpfr_rnd_t)=NULL;
  if(STR_EQ(op,"abs")){ axis_distance(lo,hi,a,b); return 1; }
  if(STR_EQ(op,"root") || STR_EQ(op,"pow")){
    if(!n || mpfr_sgn(a)<0) return 0;
    if(STR_EQ(op,"root")){
      mpfr_rootn_ui(lo,a,n,MPFR_RNDD);
      mpfr_rootn_ui(hi,b,n,MPFR_RNDU);
    }else{
      mpfr_pow_ui(lo,a,n,MPFR_RNDD);
      mpfr_pow_ui(hi,b,n,MPFR_RNDU);
    }
    return 1;
  }
  if(STR_EQ(op,"sin") || STR_EQ(op,"cos") || STR_EQ(op,"tan")) return periodic_image(op,lo,hi,a,b);
  if(STR_EQ(op,"exp")) fn=mpfr_exp;
  if(STR_EQ(op,"sqrt") && mpfr_sgn(a)>=0) fn=mpfr_sqrt;
  if(mpfr_sgn(a)>0){
    if(STR_EQ(op,"log")) fn=mpfr_log;
    if(STR_EQ(op,"log2")) fn=mpfr_log2;
    if(STR_EQ(op,"log10")) fn=mpfr_log10;
  }
  if(STR_EQ(op,"sinh")) fn=mpfr_sinh;
  if(STR_EQ(op,"tanh")) fn=mpfr_tanh;
  if(STR_EQ(op,"atan")) fn=mpfr_atan;
  if(STR_EQ(op,"asinh")) fn=mpfr_asinh;
  if(STR_EQ(op,"acosh") && mpfr_cmp_ui(a,1)>=0) fn=mpfr_acosh;
  if(mpfr_cmp_si(a,-1)>=0 && mpfr_cmp_ui(b,1)<=0){
    if(STR_EQ(op,"asin")) fn=mpfr_asin;
    if(STR_EQ(op,"acos")){
      mpfr_acos(lo,b,MPFR_RNDD);
      mpfr_acos(hi,a,MPFR_RNDU);
      return 1;
    }
    if(STR_EQ(op,"atanh") && mpfr_cmp_si(a,-1)>0 && mpfr_cmp_ui(b,1)<0) fn=mpfr_atanh;
  }
  if(STR_EQ(op,"cosh")){
    axis_distance(lo,hi,a,b);
    mpfr_cosh(lo,lo,MPFR_RNDD);
    mpfr_cosh(hi,hi,MPFR_RNDU);
    return 1;
  }
  if(!fn) return 0;
  fn(lo,a,MPFR_RNDD);
  fn(hi,b,MPFR_RNDU);
  return 1;
}

/**
 * @brief 区間像の上下端を外向きに求める。
 * @param nlhs 出力数（1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details enclose の演算引数は interval,operation,degree の順。
 * 演算名は文字行ベクトル。空配列でも root と pow は正の次数が必要。
 */
static void multi_enclose(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  char op[16];
  if(!IS_STRT(nrhs,prhs,N0) || !IS_CHAR(nrhs,prhs,N0+1) || mxGetM(prhs[N0+1])!=1 ||
     mxGetString(prhs[N0+1],op,sizeof op) || strlen(op)!=mxGetNumberOfElements(prhs[N0+1]) ||
     !IS_NUMR(nrhs,prhs,N0+2)) MATLAB_ERROR("Expected interval, operation and degree.");
  double n=mxGetScalar(prhs[N0+2]);
  if(!isfinite(n) || n<0 || n>INT_MAX || floor(n)!=n) MATLAB_ERROR("Invalid degree.");
  /* Empty intervals skip real_image. Check the operation independently. */
  if(mxIsEmpty(prhs[N0])){
    static const char *const names[]={
      "angle","abs","root","pow","sin","cos","tan","exp","sqrt","log","log2",
      "log10","sinh","cosh","tanh","atan","asinh","acosh","asin","acos","atanh"
    };
    int known=0;
    for(size_t i=0;i<sizeof names/sizeof names[0];i++)
      if(STR_EQ(op,names[i])){ known=1; break; }
    if(!known || (!n && (STR_EQ(op,"root") || STR_EQ(op,"pow"))))
      multi_error("libis:multi:domain","Outside real interval domain.");
  }
  array *x=mxArray_to_array(prhs[N0],0);
  int rect=ARRAY_TYPE(x)=='C';
  if(ARRAY_TYPE(x)!='R' && !(rect && (STR_EQ(op,"abs") || STR_EQ(op,"angle")))){
    MATLAB_ERROR("Unsupported interval operation.");
  }
  array *y=own_array(2,libis_array_allocate('R',ARRAY_NDIM(x),ARRAY_DIM_P(x)));
  mpfr_t u,v;
  mpfr_inits2(libis_get_default_prec(),u,v,(mpfr_ptr)0);
  int valid=1,finite=1;
  for(int i=0;i<ARRAY_SIZE(x) && valid && finite;i++){
    rmulti *lo=ARRAY_RVEC0(y,i),*hi=ARRAY_RVEC1(y,i);
    rmulti *a=rect ? C_R(ARRAY_CVEC0(x,i)) : ARRAY_RVEC0(x,i);
    rmulti *b=rect ? C_R(ARRAY_CVEC1(x,i)) : ARRAY_RVEC1(x,i);
    valid=mpfr_number_p(a) && mpfr_number_p(b) && mpfr_lessequal_p(a,b);
    if(valid && STR_EQ(op,"angle")){
      mpfr_set_zero(u,1);
      valid=phase_image(lo,hi,a,b,rect ? C_I(ARRAY_CVEC0(x,i)) : u,
                                   rect ? C_I(ARRAY_CVEC1(x,i)) : u);
    }else if(valid){
      valid=real_image(op,lo,hi,a,b,(unsigned long)n);
    }
    if(valid && rect && STR_EQ(op,"abs")){
      a=C_I(ARRAY_CVEC0(x,i)); b=C_I(ARRAY_CVEC1(x,i));
      valid=mpfr_number_p(a) && mpfr_number_p(b) && mpfr_lessequal_p(a,b);
      if(!valid) break;
      axis_distance(u,v,a,b);
      mpfr_hypot(lo,lo,u,MPFR_RNDD);
      mpfr_hypot(hi,hi,v,MPFR_RNDU);
    }
    if(valid) finite=mpfr_number_p(lo) && mpfr_number_p(hi) && mpfr_lessequal_p(lo,hi);
  }
  mpfr_clears(u,v,(mpfr_ptr)0);
  if(valid && finite) plhs[0]=array_to_mxArray(y);
  if(!valid) multi_error("libis:multi:domain","Outside real interval domain.");
  if(!finite) multi_error("libis:multi:range","Nonfinite enclosure.");
}
