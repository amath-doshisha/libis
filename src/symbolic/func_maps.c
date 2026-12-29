/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_strings.h"
#include"is_print.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_rvec.h"
#include"is_cvec.h"
#include"is_irmulti.h"
#include"is_icmulti.h"

#define FR(F) func_retain(F)
#define FR(F) func_retain(F)
#define RAp(X,Y)   ((X)=rallocate_prec(rget_prec(Y)))
#define RAP(X,Y,N) ((X)=rallocate_prec(rvec_get_prec_max(N,Y)))
#define RF(X)      ((X)=rmfree(X))
#define RVAp(X,Y,N){ X=rvec_allocate_prec(N,rvec_get_prec_max(N,Y)); }
#define RVF(X,N)   { X=rvec_free(N,X); }
#define RA(X,Y)      ((X)=rallocate_prec(rget_prec(Y)))
#define RA2(X,Y0,Y1) ((X)=rallocate_prec(MAX2(rget_prec(Y0),rget_prec(Y1))))
#define RF(X)        ((X)=rmfree(X))
#define RVA(X,Y,N)   { X=rvec_allocate_prec(N,rvec_get_prec_max(N,Y)); }
#define RVF(X,N)     { X=rvec_free(N,X); }
#define RF(X)      ((X)=rmfree(X))
#define CA(X,P)    ((X)=callocate_prec(P))
#define CF(X)      ((X)=cmfree(X))
#define CVA(X,N,P) { X=cvec_allocate_prec(N,P); }
#define CVF(X,N)   { X=cvec_free(N,X); }
#define RVA(X,Y,N) { X=rvec_allocate_prec(N,rvec_get_prec_max(N,Y)); }
#define RVF(X,N)   { X=rvec_free(N,X); }

///////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: maps var.
 @param[in] f Transfer one owned reference.
 @param[in] n0 Argument `int n0`.
 @param[in] x Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_maps_var(f, n0, x);
 @endcode
 @see func_is_var(), func_clone(), func_is_list(), func_one(), func_asize()
 @else
 @brief 数式処理の写像・変数。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] n0 引数 n0（宣言の型を使用）。
 @param[in] x 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_maps_var(f, n0, x);
 @endcode
 @see func_is_var(), func_clone(), func_is_list(), func_one(), func_asize()
 @endif
 */
func_t *func_maps_var(func_t *f, int n0, func_t *x)
{
  int i,k,p;
  func_t *g=NULL,*h=NULL;
  if(!func_is_var(f)){ FUNC_ERROR_ARG1("func_maps_var",f); }
  g=func_clone(FR(f));
  if(func_is_list(x)){
    h=func_one();
    for(i=0; i<func_asize(x); i++){
      k=func_var_get_index(g,n0+i);
      if(k>=0){
	p=g->p.var->pow[k];
	g->p.var->pow[k]=0;
	h=func_mul(h,func_pow_n(FR(x->a[i]),p));
      }
    }
    g=func_var_check_mul(g);
    g=func_mul(g,FR(h));
    h=func_del(h);
  }else if(func_is(x,"rvec")){
    h=func_one();
    for(i=0; i<func_rvec_size(x); i++){
      k=func_var_get_index(g,n0+i);
      if(k>=0){
	p=g->p.var->pow[k];
	g->p.var->pow[k]=0;
	h=func_mul(h,func_pow_n(func_rvec_get(x,i),p));
      }
    }
    g=func_var_check_mul(g);
    g=func_mul(g,FR(h));
    h=func_del(h);
  }else if(func_is(x,"cvec")){
    h=func_one();
    for(i=0; i<func_cvec_size(x); i++){
      k=func_var_get_index(g,n0+i);
      if(k>=0){
	p=g->p.var->pow[k];
	g->p.var->pow[k]=0;
	h=func_mul(h,func_pow_n(func_cvec_get(x,i),p));
      }
    }
    g=func_var_check_mul(g);
    g=func_mul(g,FR(h));
    h=func_del(h);
  }else{
    k=func_var_get_index(g,n0);
    if(k>=0){
      p=g->p.var->pow[k];
      g->p.var->pow[k]=0;
      g=func_var_check_mul(g);
      g=func_mul(g,func_pow_n(FR(x),p));
    }
  }
  f=func_del(f);
  x=func_del(x);
  return g;
}

// y=f(x)
/**
 @if en
 @brief Symbolic expressions: maps.
 @param[in] f Transfer one owned reference.
 @param[in] n0 Argument `int n0`.
 @param[in] x Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_maps(f, n0, x);
 @endcode
 @see func_is_var(), func_maps_var(), func_clone(), func_asize(), func_aset()
 @else
 @brief 数式処理の写像。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] n0 引数 n0（宣言の型を使用）。
 @param[in] x 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_maps(f, n0, x);
 @endcode
 @see func_is_var(), func_maps_var(), func_clone(), func_asize(), func_aset()
 @endif
 */
func_t *func_maps(func_t *f, int n0, func_t *x)
{
  int i;
  func_t *g=NULL;
  func_arg1_t *eval=NULL;
  if(f==NULL)            { FUNC_ERROR_ARG1("func_maps",f); }
  else if(func_is_var(f)){ g=func_maps_var(FR(f),n0,FR(x)); }
  else{
    g=func_clone(FR(f));
    for(i=0; i<func_asize(f); i++){
      func_aset(g,i,func_maps(FR(func_aget(f,i)),n0,FR(x)));
    }
    eval=func_find_eval(g);
    if(eval!=NULL){ g=eval(g); }
  }
  f=func_del(f);
  x=func_del(x);
  return g;
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////

/** @name rmulti型の写像に関する関数 */
/** @{ */

/**
 @if en
 @brief Evaluate an expression at the supplied coordinates.
 @param[out] y Initialized result storage.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x Input x.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 rvec_func(y, f, n, x);
 @endcode
 @see func_is(), rset_nan(), rset_inf(), func_is_zero(), rset_i()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x 入力 x。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 rvec_func(y, f, n, x);
 @endcode
 @see func_is(), rset_nan(), rset_inf(), func_is_zero(), rset_i()
 @endif
 */
void rvec_func(rmulti *y, func_t *f, int n, rmulti **x)
{
  int i;
  rmulti *a=NULL,*b=NULL,*z=NULL;
  RAp(a,y); RAp(b,y); RAp(z,y);
  if(f==NULL)                { FUNC_ERROR_ARG1("rvec_func",f); }
  else if(func_is(f,"nan"))  { rset_nan(z); }
  else if(func_is(f,"inf"))  { rset_inf(z,1); }
  else if(func_is_zero(f))   { rset_i(z,0); }
  else if(func_is_one(f))    { rset_i(z,1); }
  else if(func_is_bigint(f)) { bigint_get_rmulti(z,func_bigint_p(f)); }
  else if(func_is_real(f))   { rset_r(z,func_real_p(f)); }
  else if(func_is_complex(f)){ rset_i(a,0); rset_i(b,0); rdiv_rr(z,a,b); }
  else if(func_is_var(f))    {
    rset_d(z,1);
    for(i=0; i<func_var_size(f); i++){
      if(func_var_pow(f,i)!=0){
        if(0<=func_var_num(f,i) && func_var_num(f,i)<n){
          rpow_ri(a,x[func_var_num(f,i)],func_var_pow(f,i));
        }else{ rset_nan(a); }
        rmul_rr(z,z,a);
      }
    }
  }
  else if(func_is_add(f))    { rset_d(z,0); for(i=0; i<func_asize(f); i++){ rvec_func(a,func_aget(f,i),n,x); radd_rr(z,z,a); } }
  else if(func_is_mul(f))    { rset_d(z,1); for(i=0; i<func_asize(f); i++){ rvec_func(a,func_aget(f,i),n,x); rmul_rr(z,z,a); } }
  else if(func_is(f,"sqrt")) { rvec_func(a,func_aget(f,0),n,x); rsqrt_r(z,a); }
  else if(func_is(f,"exp"))  { rvec_func(a,func_aget(f,0),n,x); rexp_r(z,a); }
  else if(func_is(f,"log"))  { rvec_func(a,func_aget(f,0),n,x); rlog_r(z,a); }
  else if(func_is(f,"sin"))  { rvec_func(a,func_aget(f,0),n,x); rsin_r(z,a); }
  else if(func_is(f,"cos"))  { rvec_func(a,func_aget(f,0),n,x); rcos_r(z,a); }
  else if(func_is(f,"tan"))  { rvec_func(a,func_aget(f,0),n,x); rtan_r(z,a); }
  else if(func_is(f,"asin")) { rvec_func(a,func_aget(f,0),n,x); rasin_r(z,a); }
  else if(func_is(f,"acos")) { rvec_func(a,func_aget(f,0),n,x); racos_r(z,a); }
  else if(func_is(f,"atan")) { rvec_func(a,func_aget(f,0),n,x); ratan_r(z,a); }
  else if(func_is(f,"sinh")) { rvec_func(a,func_aget(f,0),n,x); rsinh_r(z,a); }
  else if(func_is(f,"cosh")) { rvec_func(a,func_aget(f,0),n,x); rcosh_r(z,a); }
  else if(func_is(f,"tanh")) { rvec_func(a,func_aget(f,0),n,x); rtanh_r(z,a); }
  else if(func_is(f,"asinh")){ rvec_func(a,func_aget(f,0),n,x); rasinh_r(z,a); }
  else if(func_is(f,"acosh")){ rvec_func(a,func_aget(f,0),n,x); racosh_r(z,a); }
  else if(func_is(f,"atanh")){ rvec_func(a,func_aget(f,0),n,x); ratanh_r(z,a); }
  else if(func_is(f,"pow"))  { rvec_func(a,func_aget(f,0),n,x); rvec_func(b,func_aget(f,1),n,x); rpow_rr(z,a,b); }
  else if(func_is_list(f))   { rset_nan(a); }
  else if(func_is_rvec(f))   { rset_nan(a); }
  else if(func_is_cvec(f))   { rset_nan(a); }
  else if(func_is_rmat(f))   { rset_nan(a); }
  else if(func_is_cmat(f))   { rset_nan(a); }
  else                       { rset_nan(a); }
  if(func_has_power(f))      { rpow_ri(z,z,func_power(f)); }
  rset_r(y,z);
  RF(a); RF(b); RF(z);
}

/**
 @if en
 @brief Evaluate an expression list at the supplied coordinates.
 @param[in] m Number of results.
 @param[out] y Initialized result storage.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x Input x.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 rvec_func_list(m, y, f, n, x);
 @endcode
 @see func_is_list(), func_asize(), rvec_func(), func_aget(), rset_nan()
 @else
 @brief 与えた座標で式のリストを評価。
 @param[in] m 結果の個数。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x 入力 x。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 rvec_func_list(m, y, f, n, x);
 @endcode
 @see func_is_list(), func_asize(), rvec_func(), func_aget(), rset_nan()
 @endif
 */
void rvec_func_list(int m, rmulti **y, func_t *f, int n, rmulti **x)
{
  int i;
  for(i=0; i<m; i++){
    if(func_is_list(f) && i<func_asize(f)){
      rvec_func(y[i],func_aget(f,i),n,x);
    }else{
      rset_nan(y[i]);
    }
  }
}

/**
 @if en
 @brief Evaluate an expression at the supplied coordinates.
 @param[out] y Initialized result storage.
 @param[in] f Expression tree.
 @param[in] x0 Input x0.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 r1_func(y, f, x0);
 @endcode
 @see rvec_allocate_prec(), rget_prec(), rclone_r(), rvec_func(), rvec_free()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] x0 入力 x0。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 r1_func(y, f, x0);
 @endcode
 @see rvec_allocate_prec(), rget_prec(), rclone_r(), rvec_func(), rvec_free()
 @endif
 */
void r1_func(rmulti *y, func_t *f, rmulti *x0)
{
  int n=1;
  rmulti **x=NULL;
  x=rvec_allocate_prec(n,rget_prec(y));
  rclone_r(x[0],x0);
  rvec_func(y,f,n,x);
  x=rvec_free(n,x);
}

/**
 @if en
 @brief Evaluate an expression at the supplied coordinates.
 @param[out] y Initialized result storage.
 @param[in] f Expression tree.
 @param[in] x0 Input x0.
 @param[in] x1 Input x1.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 r2_func(y, f, x0, x1);
 @endcode
 @see rvec_allocate_prec(), rget_prec(), rclone_r(), rvec_func(), rvec_free()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] x0 入力 x0。
 @param[in] x1 入力 x1。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 r2_func(y, f, x0, x1);
 @endcode
 @see rvec_allocate_prec(), rget_prec(), rclone_r(), rvec_func(), rvec_free()
 @endif
 */
void r2_func(rmulti *y, func_t *f, rmulti *x0, rmulti *x1)
{
  int n=2;
  rmulti **x=NULL;
  x=rvec_allocate_prec(n,rget_prec(y));
  rclone_r(x[0],x0);
  rclone_r(x[1],x1);
  rvec_func(y,f,n,x);
  x=rvec_free(n,x);
}

/**
 @if en
 @brief Evaluate an expression at the supplied coordinates.
 @param[out] y Initialized result storage.
 @param[in] f Expression tree.
 @param[in] x0 Input x0.
 @param[in] x1 Input x1.
 @param[in] x2 Input x2.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 r3_func(y, f, x0, x1, x2);
 @endcode
 @see rvec_allocate_prec(), rget_prec(), rclone_r(), rvec_func(), rvec_free()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] x0 入力 x0。
 @param[in] x1 入力 x1。
 @param[in] x2 入力 x2。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 r3_func(y, f, x0, x1, x2);
 @endcode
 @see rvec_allocate_prec(), rget_prec(), rclone_r(), rvec_func(), rvec_free()
 @endif
 */
void r3_func(rmulti *y, func_t *f, rmulti *x0, rmulti *x1, rmulti *x2)
{
  int n=3;
  rmulti **x=NULL;
  x=rvec_allocate_prec(n,rget_prec(y));
  rclone_r(x[0],x0);
  rclone_r(x[1],x1);
  rclone_r(x[2],x2);
  rvec_func(y,f,n,x);
  x=rvec_free(n,x);
}

/** @} */

///////////////////////////////////////////////////////////////////////////////////////////////////////////

/** @name rmulti型の写像に関する関数 */
/** @{ */

/**
 @if en
 @brief Evaluate an expression at the supplied coordinates.
 @param[out] y Initialized result storage.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x Input x.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 cvec_func(y, f, n, x);
 @endcode
 @see callocate_prec(), cget_prec(), func_is(), cset_nan(), cset_inf()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x 入力 x。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 cvec_func(y, f, n, x);
 @endcode
 @see callocate_prec(), cget_prec(), func_is(), cset_nan(), cset_inf()
 @endif
 */
void cvec_func(cmulti *y, func_t *f, int n, cmulti **x)
{
  int i;
  cmulti *a=NULL,*b=NULL,*z=NULL;
  a=callocate_prec(cget_prec(y));
  b=callocate_prec(cget_prec(y));
  z=callocate_prec(cget_prec(y));
  if(f==NULL)                { FUNC_ERROR_ARG1("cvec_fun",f); }
  else if(func_is(f,"nan"))  { cset_nan(z); }
  else if(func_is(f,"inf"))  { cset_inf(z,1,1); }
  else if(func_is_zero(f))   { cset_i(z,0); }
  else if(func_is_one(f))    { cset_i(z,1); }
  else if(func_is_bigint(f)) { bigint_get_cmulti(z,func_bigint_p(f)); }
  else if(func_is_real(f))   { cset_r(z,func_real_p(f)); }
  else if(func_is_complex(f)){ cset_c(z,func_complex_p(f)); }
  else if(func_is_var(f))    {
    cset_d(z,1);
    for(i=0; i<func_var_size(f); i++){
      if(func_var_pow(f,i)!=0){
        if(0<=func_var_num(f,i) && func_var_num(f,i)<n){
          cpow_ci(a,x[func_var_num(f,i)],func_var_pow(f,i));
        }else{ cset_nan(a); }
        cmul_cc(z,z,a);
      }
    }
  }
  else if(func_is_add(f))    { cset_d(z,0); for(i=0; i<func_asize(f); i++){ cvec_func(a,func_aget(f,i),n,x); cadd_cc(z,z,a); } }
  else if(func_is_mul(f))    { cset_d(z,1); for(i=0; i<func_asize(f); i++){ cvec_func(a,func_aget(f,i),n,x); cmul_cc(z,z,a); } }
  else if(func_is(f,"sqrt")) { cvec_func(a,func_aget(f,0),n,x); csqrt_c(z,a); }
  else if(func_is(f,"exp"))  { cvec_func(a,func_aget(f,0),n,x); cexp_c(z,a); }
  else if(func_is(f,"log"))  { cvec_func(a,func_aget(f,0),n,x); clog_c(z,a); }
  else if(func_is(f,"sin"))  { cvec_func(a,func_aget(f,0),n,x); csin_c(z,a); }
  else if(func_is(f,"cos"))  { cvec_func(a,func_aget(f,0),n,x); ccos_c(z,a); }
  else if(func_is(f,"tan"))  { cvec_func(a,func_aget(f,0),n,x); ctan_c(z,a); }
  else if(func_is(f,"asin")) { cvec_func(a,func_aget(f,0),n,x); casin_c(z,a); }
  else if(func_is(f,"acos")) { cvec_func(a,func_aget(f,0),n,x); cacos_c(z,a); }
  else if(func_is(f,"atan")) { cvec_func(a,func_aget(f,0),n,x); catan_c(z,a); }
  else if(func_is(f,"sinh")) { cvec_func(a,func_aget(f,0),n,x); csinh_c(z,a); }
  else if(func_is(f,"cosh")) { cvec_func(a,func_aget(f,0),n,x); ccosh_c(z,a); }
  else if(func_is(f,"tanh")) { cvec_func(a,func_aget(f,0),n,x); ctanh_c(z,a); }
  else if(func_is(f,"asinh")){ cvec_func(a,func_aget(f,0),n,x); casinh_c(z,a); }
  else if(func_is(f,"acosh")){ cvec_func(a,func_aget(f,0),n,x); cacosh_c(z,a); }
  else if(func_is(f,"atanh")){ cvec_func(a,func_aget(f,0),n,x); catanh_c(z,a); }
  else if(func_is(f,"pow"))  { cvec_func(a,func_aget(f,0),n,x); cvec_func(b,func_aget(f,1),n,x); cpow_cc(z,a,b); }
  else if(func_is_list(f))   { cset_nan(a); }
  else if(func_is_rvec(f))   { cset_nan(a); }
  else if(func_is_cvec(f))   { cset_nan(a); }
  else if(func_is_rmat(f))   { cset_nan(a); }
  else if(func_is_cmat(f))   { cset_nan(a); }
  else                       { cset_nan(a); }
  if(func_has_power(f))      { cpow_ci(z,z,func_power(f)); }
  cset_c(y,z);
  a=cmfree(a);
  b=cmfree(b);
  z=cmfree(z);
}

/**
 @if en
 @brief Evaluate an expression list at the supplied coordinates.
 @param[in] m Number of results.
 @param[out] y Initialized result storage.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x Input x.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 cvec_func_list(m, y, f, n, x);
 @endcode
 @see func_is_list(), func_asize(), cvec_func(), func_aget()
 @else
 @brief 与えた座標で式のリストを評価。
 @param[in] m 結果の個数。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x 入力 x。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 cvec_func_list(m, y, f, n, x);
 @endcode
 @see func_is_list(), func_asize(), cvec_func(), func_aget()
 @endif
 */
void cvec_func_list(int m, cmulti **y, func_t *f, int n, cmulti **x)
{
  int i;
  if(func_is_list(f)){
    for(i=0; i<m && i<func_asize(f); i++){
      cvec_func(y[i],func_aget(f,i),n,x);
    }
  }
}

/**
 @if en
 @brief Evaluate an expression at the supplied coordinates.
 @param[out] y Initialized result storage.
 @param[in] f Expression tree.
 @param[in] x0 Input x0.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 c1_func(y, f, x0);
 @endcode
 @see cvec_allocate_prec(), cget_prec(), cset_c(), cvec_func(), cvec_free()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] x0 入力 x0。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 c1_func(y, f, x0);
 @endcode
 @see cvec_allocate_prec(), cget_prec(), cset_c(), cvec_func(), cvec_free()
 @endif
 */
void c1_func(cmulti *y, func_t *f, cmulti *x0)
{
  int n=1;
  cmulti **x=NULL;
  x=cvec_allocate_prec(n,cget_prec(y));
  cset_c(x[0],x0);
  cvec_func(y,f,n,x);
  x=cvec_free(n,x);
}

/**
 @if en
 @brief Evaluate an expression at the supplied coordinates.
 @param[out] y Initialized result storage.
 @param[in] f Expression tree.
 @param[in] x0 Input x0.
 @param[in] x1 Input x1.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 c2_func(y, f, x0, x1);
 @endcode
 @see cvec_allocate_prec(), cget_prec(), cset_c(), cvec_func(), cvec_free()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] x0 入力 x0。
 @param[in] x1 入力 x1。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 c2_func(y, f, x0, x1);
 @endcode
 @see cvec_allocate_prec(), cget_prec(), cset_c(), cvec_func(), cvec_free()
 @endif
 */
void c2_func(cmulti *y, func_t *f, cmulti *x0, cmulti *x1)
{
  int n=2;
  cmulti **x=NULL;
  x=cvec_allocate_prec(n,cget_prec(y));
  cset_c(x[0],x0);
  cset_c(x[1],x1);
  cvec_func(y,f,n,x);
  x=cvec_free(n,x);
}

/**
 @if en
 @brief Evaluate an expression at the supplied coordinates.
 @param[out] y Initialized result storage.
 @param[in] f Expression tree.
 @param[in] x0 Input x0.
 @param[in] x1 Input x1.
 @param[in] x2 Input x2.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 c3_func(y, f, x0, x1, x2);
 @endcode
 @see cvec_allocate_prec(), cget_prec(), cset_c(), cvec_func(), cvec_free()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] x0 入力 x0。
 @param[in] x1 入力 x1。
 @param[in] x2 入力 x2。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 c3_func(y, f, x0, x1, x2);
 @endcode
 @see cvec_allocate_prec(), cget_prec(), cset_c(), cvec_func(), cvec_free()
 @endif
 */
void c3_func(cmulti *y, func_t *f, cmulti *x0, cmulti *x1, cmulti *x2)
{
  int n=3;
  cmulti **x=NULL;
  x=cvec_allocate_prec(n,cget_prec(y));
  cset_c(x[0],x0);
  cset_c(x[1],x1);
  cset_c(x[2],x2);
  cvec_func(y,f,n,x);
  x=cvec_free(n,x);
}


/**
 @if en
 @brief Evaluate an expression at the supplied coordinates.
 @param[out] y0 Initialized result storage.
 @param[out] y1 Initialized result storage.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x0 Input x0.
 @param[in] x1 Input x1.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 irvec_func(y0, y1, f, n, x0, x1);
 @endcode
 @see rset_nan(), func_is(), rset_inf(), func_is_zero(), irset_d()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y0 初期化済みの結果格納先。
 @param[out] y1 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x0 入力 x0。
 @param[in] x1 入力 x1。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 irvec_func(y0, y1, f, n, x0, x1);
 @endcode
 @see rset_nan(), func_is(), rset_inf(), func_is_zero(), irset_d()
 @endif
 */
void irvec_func(rmulti *y0, rmulti *y1, func_t *f, int n, rmulti **x0, rmulti **x1)
{
  int i;
  rmulti *a0=NULL,*a1=NULL,*b0=NULL,*b1=NULL,*z0=NULL,*z1=NULL;
  RA2(a0,y0,y1); RA2(a1,y0,y1); RA2(b0,y0,y1); RA2(b1,y0,y1); RA2(z0,y0,y1); RA2(z1,y0,y1);
  rset_nan(z0); rset_nan(z1);
  if(f==NULL)                { FUNC_ERROR_ARG1("irvec_func",f); }
  else if(func_is(f,"inf"))  { rset_inf(z0,1); rset_inf(z1,1); }
  else if(func_is_zero(f))   { irset_d(z0,z1,0,0); }
  else if(func_is_one(f))    { irset_d(z0,z1,1,1); }
  else if(func_is_bigint(f)) { irset_bigint(z0,z1,func_bigint_p(f)); }
  else if(func_is_real(f))   { irset_r(z0,z1,func_real_p(f),func_real_p(f)); }
  else if(func_is_var(f))    {
    irset_d(z0,z1,1,1);
    for(i=0; i<func_var_size(f); i++){
      if(func_var_pow(f,i)!=0){
        if(0<=func_var_num(f,i) && func_var_num(f,i)<n){
          irpow_r(a0,a1,x0[func_var_num(f,i)],x1[func_var_num(f,i)],func_var_pow(f,i));
        }else{ rset_nan(a0); rset_nan(a1); }
        irmul_rr(z0,z1,z0,z1,a0,a1);
      }
    }
  }
  else if(func_is_add(f))    {
    irset_d(z0,z1,0,0);
    for(i=0; i<func_asize(f); i++){
      irvec_func(a0,a1,func_aget(f,i),n,x0,x1);
      iradd_rr(z0,z1,z0,z1,a0,a1);
    }
  }
  else if(func_is_mul(f))    {
    irset_d(z0,z1,1,1);
    for(i=0; i<func_asize(f); i++){
      irvec_func(a0,a1,func_aget(f,i),n,x0,x1);
      irmul_rr(z0,z1,z0,z1,a0,a1);
    }
  }
  else if(func_is(f,"sqrt")) { irvec_func(a0,a1,func_aget(f,0),n,x0,x1); irsqrt_r(z0,z1,a0,a1); }
  else if(func_is(f,"pow"))  {
    irvec_func(a0,a1,func_aget(f,0),n,x0,x1);
    irvec_func(b0,b1,func_aget(f,1),n,x0,x1);
    /* Only singleton integer exponents have an interval implementation. */
    if(mpfr_equal_p(b0,b1) && mpfr_integer_p(b0) && mpfr_fits_sint_p(b0,MPFR_RNDN)){
      irpow_r(z0,z1,a0,a1,(int)mpfr_get_si(b0,MPFR_RNDN));
    }
  }
  if(func_has_power(f))      { irpow_r(z0,z1,z0,z1,func_power(f)); }
  irset_r(y0,y1,z0,z1);
  RF(a0); RF(a1); RF(b0); RF(b1); RF(z0); RF(z1);
}

/**
 @if en
 @brief Evaluate an expression list at the supplied coordinates.
 @param[in] m Number of results.
 @param[out] y0 Initialized result storage.
 @param[out] y1 Initialized result storage.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x0 Input x0.
 @param[in] x1 Input x1.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 irvec_func_list(m, y0, y1, f, n, x0, x1);
 @endcode
 @see func_is_list(), func_asize(), irvec_func(), func_aget(), rset_nan()
 @else
 @brief 与えた座標で式のリストを評価。
 @param[in] m 結果の個数。
 @param[out] y0 初期化済みの結果格納先。
 @param[out] y1 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x0 入力 x0。
 @param[in] x1 入力 x1。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 irvec_func_list(m, y0, y1, f, n, x0, x1);
 @endcode
 @see func_is_list(), func_asize(), irvec_func(), func_aget(), rset_nan()
 @endif
 */
void irvec_func_list(int m, rmulti **y0, rmulti **y1, func_t *f, int n, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<m; i++){
    if(func_is_list(f) && func_is_list(f) && i<func_asize(f)){
      irvec_func(y0[i],y1[i],func_aget(f,i),n,x0,x1);
    }else{
      rset_nan(y0[i]); rset_nan(y1[i]);
    }
  }
}

/** @} */


/**
 @if en
 @brief Evaluate an expression at the supplied coordinates.
 @param[out] y0 Initialized result storage.
 @param[out] y1 Initialized result storage.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x0 Input x0.
 @param[in] x1 Input x1.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 icvec_func(y0, y1, f, n, x0, x1);
 @endcode
 @see cget_prec(), cset_nan(), func_is(), cset_inf(), func_is_zero()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y0 初期化済みの結果格納先。
 @param[out] y1 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x0 入力 x0。
 @param[in] x1 入力 x1。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 icvec_func(y0, y1, f, n, x0, x1);
 @endcode
 @see cget_prec(), cset_nan(), func_is(), cset_inf(), func_is_zero()
 @endif
 */
void icvec_func(cmulti *y0, cmulti *y1, func_t *f, int n, cmulti **x0, cmulti **x1)
{
  int prec,i;
  cmulti *a0=NULL,*a1=NULL,*b0=NULL,*b1=NULL,*z0=NULL,*z1=NULL;
  prec=MAX2(cget_prec(y0),cget_prec(y1));
  CA(a0,prec); CA(a1,prec); CA(b0,prec); CA(b1,prec); CA(z0,prec); CA(z1,prec);
  cset_nan(z0); cset_nan(z1);
  if(f==NULL)                { FUNC_ERROR_ARG1("icvec_func",f); }
  else if(func_is(f,"nan"))  { cset_nan(z0); cset_nan(z1); }
  else if(func_is(f,"inf"))  { cset_inf(z0,1,1); cset_inf(z1,1,1); }
  else if(func_is_zero(f))   { icset_d(z0,z1,0,0); }
  else if(func_is_one(f))    { icset_d(z0,z1,1,1); }
  else if(func_is_bigint(f)) { icset_bigint(z0,z1,func_bigint_p(f)); }
  else if(func_is_real(f))   { cset_r(z0,func_real_p(f)); cset_r(z1,func_real_p(f)); }
  else if(func_is_complex(f)){ cset_c(z0,func_complex_p(f)); cset_c(z1,func_complex_p(f)); }
  else if(func_is_var(f))    {
    icset_d(z0,z1,1,1);
    for(i=0; i<func_var_size(f); i++){
      if(func_var_pow(f,i)!=0){
        if(0<=func_var_num(f,i) && func_var_num(f,i)<n){
          icpow_c(a0,a1,x0[func_var_num(f,i)],x1[func_var_num(f,i)],func_var_pow(f,i));
        }else{ cset_nan(a0); cset_nan(a1); }
        icmul_cc(z0,z1,z0,z1,a0,a1);
      }
    }
  }
  else if(func_is_add(f))  {
    icset_d(z0,z1,0,0);
    for(i=0; i<func_asize(f); i++){
      icvec_func(a0,a1,func_aget(f,i),n,x0,x1);
      icadd_cc(z0,z1,z0,z1,a0,a1);
    }
  }
  else if(func_is_mul(f))  {
    icset_d(z0,z1,1,1);
    for(i=0; i<func_asize(f); i++){
      icvec_func(a0,a1,func_aget(f,i),n,x0,x1);
      icmul_cc(z0,z1,z0,z1,a0,a1);
    }
  }
  else if(func_is(f,"pow"))  {
    icvec_func(a0,a1,func_aget(f,0),n,x0,x1);
    icvec_func(b0,b1,func_aget(f,1),n,x0,x1);
    cpow_cc(z0,a0,b0); ERROR_AT;
  }
  if(func_has_power(f))      { icpow_c(z0,z1,z0,z1,func_power(f)); }
  icset_c(y0,y1,z0,z1);
  CF(a0); CF(a1); CF(b0); CF(b1); CF(z0); CF(z1);
}

/**
 @if en
 @brief Evaluate an expression list at the supplied coordinates.
 @param[in] m Number of results.
 @param[out] y0 Initialized result storage.
 @param[out] y1 Initialized result storage.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x0 Input x0.
 @param[in] x1 Input x1.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 icvec_func_list(m, y0, y1, f, n, x0, x1);
 @endcode
 @see func_is_list(), func_asize(), icvec_func(), func_aget()
 @else
 @brief 与えた座標で式のリストを評価。
 @param[in] m 結果の個数。
 @param[out] y0 初期化済みの結果格納先。
 @param[out] y1 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x0 入力 x0。
 @param[in] x1 入力 x1。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 icvec_func_list(m, y0, y1, f, n, x0, x1);
 @endcode
 @see func_is_list(), func_asize(), icvec_func(), func_aget()
 @endif
 */
void icvec_func_list(int m, cmulti **y0, cmulti **y1, func_t *f, int n, cmulti **x0, cmulti **x1)
{
  int i;
  if(func_is_list(f)){
    for(i=0; i<m && i<func_asize(f); i++){
      icvec_func(y0[i],y1[i],func_aget(f,i),n,x0,x1);
    }
  }
}




//EOF
