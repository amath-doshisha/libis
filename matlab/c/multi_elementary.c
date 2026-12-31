/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
/* Scalar entry points operate on points only. Intervals need separate
 * enclosure algorithms and must never be silently reduced to midpoints. */
typedef struct {
  const char *name;
  void (*real_fn)(rmulti *,rmulti *);
  void (*complex_fn)(cmulti *,cmulti *);
} elementary_op;

/** Handle pure imaginary inputs separately. Use the right half-plane to avoid cancellation in log(z+sqrt(1+z^2)).
 * asin(z) = -i asinh(i z), atan(z) = -i atanh(i z). */
static void principal_asinh(cmulti *out,cmulti *z)
{
  if(mpfr_zero_p(C_R(z))){
    rmulti *v=C_I(z);
    if(mpfr_cmpabs_ui(v,1)<=0){
      libis_rset_zero(C_R(out));
      libis_rasin_r(C_I(out),v);
    }else{
      mpfr_rnd_t rnd=libis_get_round_mode();
      mpfr_abs(C_R(out),v,rnd);
      libis_racosh_r(C_R(out),C_R(out));
      mpfr_const_pi(C_I(out),rnd);
      libis_rdiv_rd(C_I(out),C_I(out),2);
      if(mpfr_sgn(v)<0) libis_cneg_c(out,out);
    }
  }else if(mpfr_sgn(C_R(z))<0){
    cmulti *t=libis_callocate_prec(libis_cget_prec(z));
    libis_cneg_c(t,z);
    libis_casinh_c(out,t);
    libis_cneg_c(out,out);
    libis_cmfree(t);
  }else libis_casinh_c(out,z);
}

/** Rotate by i, apply atanh for nonzero tangent or principal asinh otherwise, then rotate back. */
static void rotated_inverse(cmulti *out,cmulti *z,int tangent)
{
  cmulti *t=libis_callocate_prec(libis_cget_prec(z));
  libis_rneg_r(C_R(t),C_I(z));
  libis_rset_r(C_I(t),C_R(z));
  if(tangent) libis_catanh_c(out,t);
  else principal_asinh(out,t);
  mpfr_swap(C_R(out),C_I(out));
  libis_rneg_r(C_I(out),C_I(out));
  libis_cmfree(t);
}

/** Compute -i asinh(i z) on the selected branch. */
static void principal_asin(cmulti *out,cmulti *z){ rotated_inverse(out,z,0); }
/** Handle the imaginary axis directly, using atanh(1/v) for z=i v with |v|>1. */
static void principal_atan(cmulti *out,cmulti *z)
{
  if(!mpfr_zero_p(C_R(z))){ rotated_inverse(out,z,1); return; }
  rmulti *v=C_I(z);
  if(mpfr_cmpabs_ui(v,1)<=0){
    libis_rset_zero(C_R(out));
    libis_ratanh_r(C_I(out),v);
  }else{
    mpfr_rnd_t rnd=libis_get_round_mode();
    mpfr_const_pi(C_R(out),rnd);
    mpfr_div_si(C_R(out),C_R(out),mpfr_sgn(v)<0 ? 2 : -2,rnd);
    mpfr_ui_div(C_I(out),1,v,rnd);
    libis_ratanh_r(C_I(out),C_I(out));
  }
}

/** Subtract principal asin(z) from pi/2. */
static void principal_acos(cmulti *out,cmulti *z)
{
  principal_asin(out,z);
  rmulti *half_pi=libis_rallocate_prec(libis_cget_prec(out));
  mpfr_const_pi(half_pi,libis_get_round_mode());
  libis_rdiv_rd(half_pi,half_pi,2);
  libis_rsub_rr(C_R(out),half_pi,C_R(out));
  libis_rneg_r(C_I(out),C_I(out));
  libis_rmfree(half_pi);
}

/** Multiply acos(z) by -i below the real axis and by i otherwise. */
static void principal_acosh(cmulti *out,cmulti *z)
{
  principal_acos(out,z);
  mpfr_swap(C_R(out),C_I(out));
  if(mpfr_sgn(C_I(z))<0) libis_rneg_r(C_I(out),C_I(out));
  else libis_rneg_r(C_R(out),C_R(out));
}

static const elementary_op elementary_ops[]={
  {"sin",libis_rsin_r,libis_csin_c}, {"cos",libis_rcos_r,libis_ccos_c}, {"tan",libis_rtan_r,libis_ctan_c},
  {"sinh",libis_rsinh_r,libis_csinh_c}, {"cosh",libis_rcosh_r,libis_ccosh_c}, {"tanh",libis_rtanh_r,libis_ctanh_c},
  {"asin",libis_rasin_r,principal_asin}, {"acos",libis_racos_r,principal_acos},
  {"atan",libis_ratan_r,principal_atan}, {"asinh",libis_rasinh_r,principal_asinh},
  {"acosh",libis_racosh_r,principal_acosh}, {"atanh",libis_ratanh_r,libis_catanh_c}
};

/** Test acosh below 1 and asin, acos, atanh outside [-1,1]. NaN alone does not promote. */
static int needs_complex(const elementary_op *op,rmulti *v)
{
  if(mpfr_nan_p(v)) return 0;
  if(op->real_fn==libis_racosh_r) return mpfr_cmp_ui(v,1)<0;
  return (op->real_fn==libis_rasin_r || op->real_fn==libis_racos_r || op->real_fn==libis_ratanh_r)
         && mpfr_cmpabs_ui(v,1)>0;
}

/**
 * @brief 関数名と格納型に応じて初等関数を評価する。
 * @param nlhs 出力数（0..1）。
 * @param plhs MATLAB に渡す出力配列。
 * @param nrhs 共通引数を含む入力数。
 * @param prhs 借用する入力。先頭はコマンド名、精度、丸め方向。
 * @details elementary の演算引数は x,name の順。
 * @note r,c 入力専用。実数の定義域外の要素があれば配列全体を c に昇格する。区間の定義域と対応可否は MATLAB メソッドで判定する。
 */
void multi_elementary(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[])
{
  char name[8];
  const elementary_op *op=NULL;
  const mxArray *key=prhs[N0+1];
  if(!mxIsStruct(prhs[N0]) || !mxIsChar(key) || mxGetM(key)!=1 ||
     mxGetString(key,name,sizeof name) || strlen(name)!=mxGetNumberOfElements(key))
    MATLAB_ERROR("Expected a multi point array and function name.");
  for(size_t i=0;i<sizeof elementary_ops/sizeof elementary_ops[0];++i)
    if(STR_EQ(name,elementary_ops[i].name)) op=&elementary_ops[i];
  if(!op) MATLAB_ERROR("Unknown elementary function.");
  array *x=mxArray_to_array(prhs[N0],0);
  int type=ARRAY_TYPE(x);
  if(type!='r' && type!='c'){
    MATLAB_ERROR("Elementary functions require real or complex points.");
  }
  if(type=='r')
    for(int i=0;i<ARRAY_SIZE(x);++i)
      if(needs_complex(op,ARRAY_RVEC(x,i))){ type='c'; break; }
  array *y=own_array(2,libis_array_allocate(type,ARRAY_NDIM(x),ARRAY_DIM_P(x)));
  for(int i=0;i<ARRAY_SIZE(x);++i){
    if(type=='r') op->real_fn(ARRAY_RVEC(y,i),ARRAY_RVEC(x,i));
    else {
      cmulti *out=ARRAY_CVEC(y,i);
      cmulti *z=ARRAY_TYPE(x)=='c' ? ARRAY_CVEC(x,i) : NULL;
      rmulti *v=z ? C_R(z) : ARRAY_RVEC(x,i);
      if(z && !libis_cis_real(z)) op->complex_fn(out,z);
      else if(!needs_complex(op,v)){
        op->real_fn(C_R(out),v);
        libis_rset_zero(C_I(out));
      }else{
        /* MATLAB's branch values for real arguments outside the real domain. */
        mpfr_rnd_t rnd=libis_get_round_mode();
        rmulti *a=C_R(out),*b=C_I(out);
        int neg=mpfr_sgn(v)<0;
        mpfr_const_pi(b,rnd);
        if(op->real_fn==libis_racosh_r){
          if(mpfr_cmp_si(v,-1)<0){ mpfr_neg(a,v,rnd); mpfr_acosh(a,a,rnd); }
          else { libis_rset_zero(a); libis_racos_r(b,v); }
        }else if(op->real_fn==libis_ratanh_r){
          mpfr_ui_div(a,1,v,rnd); libis_ratanh_r(a,a);
          mpfr_div_si(b,b,neg ? -2 : 2,rnd);
        }else{
          mpfr_abs(a,v,rnd); mpfr_acosh(a,a,rnd);
          mpfr_swap(a,b);
          if(op->real_fn==libis_rasin_r){
            mpfr_div_si(a,a,neg ? -2 : 2,rnd);
            if(!neg) libis_rneg_r(b,b);
          }else{
            if(!neg) libis_rset_zero(a);
            if(neg) libis_rneg_r(b,b);
          }
        }
      }
    }
  }
  plhs[0]=array_to_mxArray(y);
}
