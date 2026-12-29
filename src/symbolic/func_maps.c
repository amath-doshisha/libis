/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <limits.h>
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

#define FR(F) libis_func_retain(F)
#define FR(F) libis_func_retain(F)
#define RAp(X,Y)   ((X)=libis_rallocate_prec(libis_rget_prec(Y)))
#define RAP(X,Y,N) ((X)=libis_rallocate_prec(libis_rvec_get_prec_max(N,Y)))
#define RF(X)      ((X)=libis_rmfree(X))
#define RVAp(X,Y,N){ X=libis_rvec_allocate_prec(N,libis_rvec_get_prec_max(N,Y)); }
#define RVF(X,N)   { X=libis_rvec_free(N,X); }
#define RA(X,Y)      ((X)=libis_rallocate_prec(libis_rget_prec(Y)))
#define RA2(X,Y0,Y1) ((X)=libis_rallocate_prec(MAX2(libis_rget_prec(Y0),libis_rget_prec(Y1))))
#define RF(X)        ((X)=libis_rmfree(X))
#define RVA(X,Y,N)   { X=libis_rvec_allocate_prec(N,libis_rvec_get_prec_max(N,Y)); }
#define RVF(X,N)     { X=libis_rvec_free(N,X); }
#define RF(X)      ((X)=libis_rmfree(X))
#define CA(X,P)    ((X)=libis_callocate_prec(P))
#define CF(X)      ((X)=libis_cmfree(X))
#define CVA(X,N,P) { X=libis_cvec_allocate_prec(N,P); }
#define CVF(X,N)   { X=libis_cvec_free(N,X); }
#define RVA(X,Y,N) { X=libis_rvec_allocate_prec(N,libis_rvec_get_prec_max(N,Y)); }
#define RVF(X,N)   { X=libis_rvec_free(N,X); }

///////////////////////////////////////////////////////////////

/**
 @if en
 @brief Substitute x in a variable product starting at variable number n0.
 @param[in] f Transfer one owned reference.
 @param[in] n0 First variable index for substitution.
 @param[in] x Transfer a scalar for n0 or a list, rvec or cvec for consecutive variables.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_maps_var(f, n0, x);
 @endcode
 @see libis_func_is_var(), libis_func_clone(), libis_func_is_list(), libis_func_one(), libis_func_asize()
 @else
 @brief 変数積の番号 n0 から順に x を代入する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] n0 代入を開始する変数番号。
 @param[in] x 変数番号 n0 に代入するスカラー、または連続した変数に代入するリスト、rvec、cvec の参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_maps_var(f, n0, x);
 @endcode
 @see libis_func_is_var(), libis_func_clone(), libis_func_is_list(), libis_func_one(), libis_func_asize()
 @endif
 */
func_t *libis_func_maps_var(func_t *f, int n0, func_t *x)
{
  int i,k,p;
  func_t *g=NULL,*h=NULL;
  if(!libis_func_is_var(f)){ FUNC_ERROR_ARG1("libis_func_maps_var",f); }
  g=libis_func_clone(FR(f));
  if(libis_func_is_list(x)){
    h=libis_func_one();
    for(i=0; i<libis_func_asize(x); i++){
      if(n0>INT_MAX-i) break;
      k=libis_func_var_get_index(g,n0+i);
      if(k>=0){
	p=g->p.var->pow[k];
	g->p.var->pow[k]=0;
	h=libis_func_mul(h,libis_func_pow_n(FR(x->a[i]),p));
      }
    }
    g=libis_func_var_check_mul(g);
    g=libis_func_mul(g,FR(h));
    h=libis_func_del(h);
  }else if(libis_func_is(x,"rvec")){
    h=libis_func_one();
    for(i=0; i<libis_func_rvec_size(x); i++){
      if(n0>INT_MAX-i) break;
      k=libis_func_var_get_index(g,n0+i);
      if(k>=0){
	p=g->p.var->pow[k];
	g->p.var->pow[k]=0;
	h=libis_func_mul(h,libis_func_pow_n(libis_func_rvec_get(x,i),p));
      }
    }
    g=libis_func_var_check_mul(g);
    g=libis_func_mul(g,FR(h));
    h=libis_func_del(h);
  }else if(libis_func_is(x,"cvec")){
    h=libis_func_one();
    for(i=0; i<libis_func_cvec_size(x); i++){
      if(n0>INT_MAX-i) break;
      k=libis_func_var_get_index(g,n0+i);
      if(k>=0){
	p=g->p.var->pow[k];
	g->p.var->pow[k]=0;
	h=libis_func_mul(h,libis_func_pow_n(libis_func_cvec_get(x,i),p));
      }
    }
    g=libis_func_var_check_mul(g);
    g=libis_func_mul(g,FR(h));
    h=libis_func_del(h);
  }else{
    k=libis_func_var_get_index(g,n0);
    if(k>=0){
      p=g->p.var->pow[k];
      g->p.var->pow[k]=0;
      g=libis_func_var_check_mul(g);
      g=libis_func_mul(g,libis_func_pow_n(FR(x),p));
    }
  }
  f=libis_func_del(f);
  x=libis_func_del(x);
  return g;
}

// y=f(x)
/**
 @if en
 @brief Substitute x recursively starting at variable number n0.
 @param[in] f Transfer one owned reference.
 @param[in] n0 First variable index for substitution.
 @param[in] x Transfer a scalar for n0 or a list, rvec or cvec for consecutive variables.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_maps(f, n0, x);
 @endcode
 @see libis_func_is_var(), libis_func_maps_var(), libis_func_clone(), libis_func_asize(), libis_func_aset()
 @else
 @brief 式中の変数番号 n0 から順に x を再帰的に代入する。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] n0 代入を開始する変数番号。
 @param[in] x 変数番号 n0 に代入するスカラー、または連続した変数に代入するリスト、rvec、cvec の参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_maps(f, n0, x);
 @endcode
 @see libis_func_is_var(), libis_func_maps_var(), libis_func_clone(), libis_func_asize(), libis_func_aset()
 @endif
 */
func_t *libis_func_maps(func_t *f, int n0, func_t *x)
{
  int i;
  func_t *g=NULL;
  func_arg1_t *eval=NULL;
  if(f==NULL)            { FUNC_ERROR_ARG1("libis_func_maps",f); }
  else if(libis_func_is_var(f)){ g=libis_func_maps_var(FR(f),n0,FR(x)); }
  else{
    g=libis_func_clone(FR(f));
    for(i=0; i<libis_func_asize(f); i++){
      libis_func_aset(g,i,libis_func_maps(FR(libis_func_aget(f,i)),n0,FR(x)));
    }
    eval=libis_func_find_eval(g);
    if(eval!=NULL){ g=eval(g); }
  }
  f=libis_func_del(f);
  x=libis_func_del(x);
  return g;
}

///////////////////////////////////////////////////////////////////////////////////////////////////////////

/** @name rmulti型の写像に関する関数 */
/** @{ */

/**
 @if en
 @brief Evaluate an expression at the supplied coordinates.
 @param[out] y Initialized scalar output. Unsupported nodes yield NaN.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x Array of n coordinates indexed by variable number.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 libis_rvec_func(y, f, n, x);
 @endcode
 @see libis_func_is(), libis_rset_nan(), libis_rset_inf(), libis_func_is_zero(), libis_rset_i()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みのスカラー出力。未対応ノードでは NaN。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x 変数番号を添字とする長さ n の座標配列。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_rvec_func(y, f, n, x);
 @endcode
 @see libis_func_is(), libis_rset_nan(), libis_rset_inf(), libis_func_is_zero(), libis_rset_i()
 @endif
 */
void libis_rvec_func(rmulti *y, func_t *f, int n, rmulti **x)
{
  int i;
  rmulti *a=NULL,*b=NULL,*z=NULL;
  RAp(a,y); RAp(b,y); RAp(z,y);
  if(f==NULL)                { FUNC_ERROR_ARG1("libis_rvec_func",f); }
  else if(libis_func_is(f,"nan"))  { libis_rset_nan(z); }
  else if(libis_func_is(f,"inf"))  { libis_rset_inf(z,1); }
  else if(libis_func_is_zero(f))   { libis_rset_i(z,0); }
  else if(libis_func_is_one(f))    { libis_rset_i(z,1); }
  else if(libis_func_is_bigint(f)) { libis_bigint_get_rmulti(z,libis_func_bigint_p(f)); }
  else if(libis_func_is_real(f))   { libis_rset_r(z,libis_func_real_p(f)); }
  else if(libis_func_is_complex(f)){ libis_rset_i(a,0); libis_rset_i(b,0); libis_rdiv_rr(z,a,b); }
  else if(libis_func_is_var(f))    {
    libis_rset_d(z,1);
    for(i=0; i<libis_func_var_size(f); i++){
      if(libis_func_var_pow(f,i)!=0){
        if(0<=libis_func_var_num(f,i) && libis_func_var_num(f,i)<n){
          libis_rpow_ri(a,x[libis_func_var_num(f,i)],libis_func_var_pow(f,i));
        }else{ libis_rset_nan(a); }
        libis_rmul_rr(z,z,a);
      }
    }
  }
  else if(libis_func_is_add(f))    { libis_rset_d(z,0); for(i=0; i<libis_func_asize(f); i++){ libis_rvec_func(a,libis_func_aget(f,i),n,x); libis_radd_rr(z,z,a); } }
  else if(libis_func_is_mul(f))    { libis_rset_d(z,1); for(i=0; i<libis_func_asize(f); i++){ libis_rvec_func(a,libis_func_aget(f,i),n,x); libis_rmul_rr(z,z,a); } }
  else if(libis_func_is(f,"sqrt")) { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_rsqrt_r(z,a); }
  else if(libis_func_is(f,"exp"))  { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_rexp_r(z,a); }
  else if(libis_func_is(f,"log"))  { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_rlog_r(z,a); }
  else if(libis_func_is(f,"sin"))  { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_rsin_r(z,a); }
  else if(libis_func_is(f,"cos"))  { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_rcos_r(z,a); }
  else if(libis_func_is(f,"tan"))  { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_rtan_r(z,a); }
  else if(libis_func_is(f,"asin")) { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_rasin_r(z,a); }
  else if(libis_func_is(f,"acos")) { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_racos_r(z,a); }
  else if(libis_func_is(f,"atan")) { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_ratan_r(z,a); }
  else if(libis_func_is(f,"sinh")) { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_rsinh_r(z,a); }
  else if(libis_func_is(f,"cosh")) { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_rcosh_r(z,a); }
  else if(libis_func_is(f,"tanh")) { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_rtanh_r(z,a); }
  else if(libis_func_is(f,"asinh")){ libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_rasinh_r(z,a); }
  else if(libis_func_is(f,"acosh")){ libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_racosh_r(z,a); }
  else if(libis_func_is(f,"atanh")){ libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_ratanh_r(z,a); }
  else if(libis_func_is(f,"pow"))  { libis_rvec_func(a,libis_func_aget(f,0),n,x); libis_rvec_func(b,libis_func_aget(f,1),n,x); libis_rpow_rr(z,a,b); }
  else { libis_rset_nan(z); }
  if(libis_func_has_power(f))      { libis_rpow_ri(z,z,libis_func_power(f)); }
  libis_rset_r(y,z);
  RF(a); RF(b); RF(z);
}

/**
 @if en
 @brief Evaluate up to m list entries. Set remaining outputs to NaN. A non-list sets all outputs to NaN.
 @param[in] m Number of results.
 @param[out] y Initialized result storage.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x Input x.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 libis_rvec_func_list(m, y, f, n, x);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_rvec_func(), libis_func_aget(), libis_rset_nan()
 @else
 @brief リストの先頭から最大 m 件を評価する。残りの出力は NaN とする。リストでない場合は全要素を NaN とする。
 @param[in] m 結果の個数。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x 入力 x。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_rvec_func_list(m, y, f, n, x);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_rvec_func(), libis_func_aget(), libis_rset_nan()
 @endif
 */
void libis_rvec_func_list(int m, rmulti **y, func_t *f, int n, rmulti **x)
{
  int i;
  for(i=0; i<m; i++){
    if(libis_func_is_list(f) && i<libis_func_asize(f)){
      libis_rvec_func(y[i],libis_func_aget(f,i),n,x);
    }else{
      libis_rset_nan(y[i]);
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
 libis_r1_func(y, f, x0);
 @endcode
 @see libis_rvec_allocate_prec(), libis_rget_prec(), libis_rclone_r(), libis_rvec_func(), libis_rvec_free()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] x0 入力 x0。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_r1_func(y, f, x0);
 @endcode
 @see libis_rvec_allocate_prec(), libis_rget_prec(), libis_rclone_r(), libis_rvec_func(), libis_rvec_free()
 @endif
 */
void libis_r1_func(rmulti *y, func_t *f, rmulti *x0)
{
  int n=1;
  rmulti **x=NULL;
  x=libis_rvec_allocate_prec(n,libis_rget_prec(y));
  libis_rclone_r(x[0],x0);
  libis_rvec_func(y,f,n,x);
  x=libis_rvec_free(n,x);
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
 libis_r2_func(y, f, x0, x1);
 @endcode
 @see libis_rvec_allocate_prec(), libis_rget_prec(), libis_rclone_r(), libis_rvec_func(), libis_rvec_free()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] x0 入力 x0。
 @param[in] x1 入力 x1。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_r2_func(y, f, x0, x1);
 @endcode
 @see libis_rvec_allocate_prec(), libis_rget_prec(), libis_rclone_r(), libis_rvec_func(), libis_rvec_free()
 @endif
 */
void libis_r2_func(rmulti *y, func_t *f, rmulti *x0, rmulti *x1)
{
  int n=2;
  rmulti **x=NULL;
  x=libis_rvec_allocate_prec(n,libis_rget_prec(y));
  libis_rclone_r(x[0],x0);
  libis_rclone_r(x[1],x1);
  libis_rvec_func(y,f,n,x);
  x=libis_rvec_free(n,x);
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
 libis_r3_func(y, f, x0, x1, x2);
 @endcode
 @see libis_rvec_allocate_prec(), libis_rget_prec(), libis_rclone_r(), libis_rvec_func(), libis_rvec_free()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] x0 入力 x0。
 @param[in] x1 入力 x1。
 @param[in] x2 入力 x2。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_r3_func(y, f, x0, x1, x2);
 @endcode
 @see libis_rvec_allocate_prec(), libis_rget_prec(), libis_rclone_r(), libis_rvec_func(), libis_rvec_free()
 @endif
 */
void libis_r3_func(rmulti *y, func_t *f, rmulti *x0, rmulti *x1, rmulti *x2)
{
  int n=3;
  rmulti **x=NULL;
  x=libis_rvec_allocate_prec(n,libis_rget_prec(y));
  libis_rclone_r(x[0],x0);
  libis_rclone_r(x[1],x1);
  libis_rclone_r(x[2],x2);
  libis_rvec_func(y,f,n,x);
  x=libis_rvec_free(n,x);
}

/** @} */

///////////////////////////////////////////////////////////////////////////////////////////////////////////

/** @name rmulti型の写像に関する関数 */
/** @{ */

/**
 @if en
 @brief Evaluate an expression at the supplied coordinates.
 @param[out] y Initialized scalar output. Unsupported nodes yield NaN.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x Array of n coordinates indexed by variable number.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 libis_cvec_func(y, f, n, x);
 @endcode
 @see libis_callocate_prec(), libis_cget_prec(), libis_func_is(), libis_cset_nan(), libis_cset_inf()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みのスカラー出力。未対応ノードでは NaN。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x 変数番号を添字とする長さ n の座標配列。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_cvec_func(y, f, n, x);
 @endcode
 @see libis_callocate_prec(), libis_cget_prec(), libis_func_is(), libis_cset_nan(), libis_cset_inf()
 @endif
 */
void libis_cvec_func(cmulti *y, func_t *f, int n, cmulti **x)
{
  int i;
  cmulti *a=NULL,*b=NULL,*z=NULL;
  a=libis_callocate_prec(libis_cget_prec(y));
  b=libis_callocate_prec(libis_cget_prec(y));
  z=libis_callocate_prec(libis_cget_prec(y));
  if(f==NULL)                { FUNC_ERROR_ARG1("libis_cvec_func",f); }
  else if(libis_func_is(f,"nan"))  { libis_cset_nan(z); }
  else if(libis_func_is(f,"inf"))  { libis_cset_inf(z,1,1); }
  else if(libis_func_is_zero(f))   { libis_cset_i(z,0); }
  else if(libis_func_is_one(f))    { libis_cset_i(z,1); }
  else if(libis_func_is_bigint(f)) { libis_bigint_get_cmulti(z,libis_func_bigint_p(f)); }
  else if(libis_func_is_real(f))   { libis_cset_r(z,libis_func_real_p(f)); }
  else if(libis_func_is_complex(f)){ libis_cset_c(z,libis_func_complex_p(f)); }
  else if(libis_func_is_var(f))    {
    libis_cset_d(z,1);
    for(i=0; i<libis_func_var_size(f); i++){
      if(libis_func_var_pow(f,i)!=0){
        if(0<=libis_func_var_num(f,i) && libis_func_var_num(f,i)<n){
          libis_cpow_ci(a,x[libis_func_var_num(f,i)],libis_func_var_pow(f,i));
        }else{ libis_cset_nan(a); }
        libis_cmul_cc(z,z,a);
      }
    }
  }
  else if(libis_func_is_add(f))    { libis_cset_d(z,0); for(i=0; i<libis_func_asize(f); i++){ libis_cvec_func(a,libis_func_aget(f,i),n,x); libis_cadd_cc(z,z,a); } }
  else if(libis_func_is_mul(f))    { libis_cset_d(z,1); for(i=0; i<libis_func_asize(f); i++){ libis_cvec_func(a,libis_func_aget(f,i),n,x); libis_cmul_cc(z,z,a); } }
  else if(libis_func_is(f,"sqrt")) { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_csqrt_c(z,a); }
  else if(libis_func_is(f,"exp"))  { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_cexp_c(z,a); }
  else if(libis_func_is(f,"log"))  { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_clog_c(z,a); }
  else if(libis_func_is(f,"sin"))  { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_csin_c(z,a); }
  else if(libis_func_is(f,"cos"))  { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_ccos_c(z,a); }
  else if(libis_func_is(f,"tan"))  { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_ctan_c(z,a); }
  else if(libis_func_is(f,"asin")) { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_casin_c(z,a); }
  else if(libis_func_is(f,"acos")) { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_cacos_c(z,a); }
  else if(libis_func_is(f,"atan")) { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_catan_c(z,a); }
  else if(libis_func_is(f,"sinh")) { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_csinh_c(z,a); }
  else if(libis_func_is(f,"cosh")) { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_ccosh_c(z,a); }
  else if(libis_func_is(f,"tanh")) { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_ctanh_c(z,a); }
  else if(libis_func_is(f,"asinh")){ libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_casinh_c(z,a); }
  else if(libis_func_is(f,"acosh")){ libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_cacosh_c(z,a); }
  else if(libis_func_is(f,"atanh")){ libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_catanh_c(z,a); }
  else if(libis_func_is(f,"pow"))  { libis_cvec_func(a,libis_func_aget(f,0),n,x); libis_cvec_func(b,libis_func_aget(f,1),n,x); libis_cpow_cc(z,a,b); }
  else { libis_cset_nan(z); }
  if(libis_func_has_power(f))      { libis_cpow_ci(z,z,libis_func_power(f)); }
  libis_cset_c(y,z);
  a=libis_cmfree(a);
  b=libis_cmfree(b);
  z=libis_cmfree(z);
}

/**
 @if en
 @brief Evaluate up to m list entries. Fill missing outputs with NaN. A non-list counts as empty.
 @param[in] m Number of results.
 @param[out] y Initialized result storage.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x Input x.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 libis_cvec_func_list(m, y, f, n, x);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_cvec_func(), libis_func_aget()
 @else
 @brief リストを最大 m 件評価し、不足分を NaN とする。リスト以外は空として扱う。
 @param[in] m 結果の個数。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x 入力 x。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_cvec_func_list(m, y, f, n, x);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_cvec_func(), libis_func_aget()
 @endif
 */
void libis_cvec_func_list(int m, cmulti **y, func_t *f, int n, cmulti **x)
{
  for(int i=0;i<m;i++){
    if(libis_func_is_list(f) && i<libis_func_asize(f)){
      libis_cvec_func(y[i],libis_func_aget(f,i),n,x);
    }else{
      libis_cset_nan(y[i]);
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
 libis_c1_func(y, f, x0);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cget_prec(), libis_cset_c(), libis_cvec_func(), libis_cvec_free()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] x0 入力 x0。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_c1_func(y, f, x0);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cget_prec(), libis_cset_c(), libis_cvec_func(), libis_cvec_free()
 @endif
 */
void libis_c1_func(cmulti *y, func_t *f, cmulti *x0)
{
  int n=1;
  cmulti **x=NULL;
  x=libis_cvec_allocate_prec(n,libis_cget_prec(y));
  libis_cset_c(x[0],x0);
  libis_cvec_func(y,f,n,x);
  x=libis_cvec_free(n,x);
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
 libis_c2_func(y, f, x0, x1);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cget_prec(), libis_cset_c(), libis_cvec_func(), libis_cvec_free()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] x0 入力 x0。
 @param[in] x1 入力 x1。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_c2_func(y, f, x0, x1);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cget_prec(), libis_cset_c(), libis_cvec_func(), libis_cvec_free()
 @endif
 */
void libis_c2_func(cmulti *y, func_t *f, cmulti *x0, cmulti *x1)
{
  int n=2;
  cmulti **x=NULL;
  x=libis_cvec_allocate_prec(n,libis_cget_prec(y));
  libis_cset_c(x[0],x0);
  libis_cset_c(x[1],x1);
  libis_cvec_func(y,f,n,x);
  x=libis_cvec_free(n,x);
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
 libis_c3_func(y, f, x0, x1, x2);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cget_prec(), libis_cset_c(), libis_cvec_func(), libis_cvec_free()
 @else
 @brief 与えた座標で式を評価。
 @param[out] y 初期化済みの結果格納先。
 @param[in] f 式木。
 @param[in] x0 入力 x0。
 @param[in] x1 入力 x1。
 @param[in] x2 入力 x2。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_c3_func(y, f, x0, x1, x2);
 @endcode
 @see libis_cvec_allocate_prec(), libis_cget_prec(), libis_cset_c(), libis_cvec_func(), libis_cvec_free()
 @endif
 */
void libis_c3_func(cmulti *y, func_t *f, cmulti *x0, cmulti *x1, cmulti *x2)
{
  int n=3;
  cmulti **x=NULL;
  x=libis_cvec_allocate_prec(n,libis_cget_prec(y));
  libis_cset_c(x[0],x0);
  libis_cset_c(x[1],x1);
  libis_cset_c(x[2],x2);
  libis_cvec_func(y,f,n,x);
  x=libis_cvec_free(n,x);
}


/**
 @if en
 @brief Evaluate real intervals. Powers require a singleton int exponent. Unsupported operations give NaN.
 @param[out] y0 Initialized lower bounds.
 @param[out] y1 Initialized upper bounds.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x0 Lower bounds of the n coordinates.
 @param[in] x1 Upper bounds of the n coordinates.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 libis_irvec_func(y0, y1, f, n, x0, x1);
 @endcode
 @see libis_rset_nan(), libis_func_is(), libis_rset_inf(), libis_func_is_zero(), libis_irset_d()
 @else
 @brief 実区間で評価する。べき乗の指数は int に収まる一点の整数に限る。未対応の演算は NaN とする。
 @param[out] y0 初期化済みの下限格納先。
 @param[out] y1 初期化済みの上限格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x0 n 個の座標の下限配列。
 @param[in] x1 n 個の座標の上限配列。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_irvec_func(y0, y1, f, n, x0, x1);
 @endcode
 @see libis_rset_nan(), libis_func_is(), libis_rset_inf(), libis_func_is_zero(), libis_irset_d()
 @endif
 */
void libis_irvec_func(rmulti *y0, rmulti *y1, func_t *f, int n, rmulti **x0, rmulti **x1)
{
  int i;
  rmulti *a0=NULL,*a1=NULL,*b0=NULL,*b1=NULL,*z0=NULL,*z1=NULL;
  RA2(a0,y0,y1); RA2(a1,y0,y1); RA2(b0,y0,y1); RA2(b1,y0,y1); RA2(z0,y0,y1); RA2(z1,y0,y1);
  libis_rset_nan(z0); libis_rset_nan(z1);
  if(f==NULL)                { FUNC_ERROR_ARG1("libis_irvec_func",f); }
  else if(libis_func_is(f,"inf"))  { libis_rset_inf(z0,1); libis_rset_inf(z1,1); }
  else if(libis_func_is_zero(f))   { libis_irset_d(z0,z1,0,0); }
  else if(libis_func_is_one(f))    { libis_irset_d(z0,z1,1,1); }
  else if(libis_func_is_bigint(f)) { libis_irset_bigint(z0,z1,libis_func_bigint_p(f)); }
  else if(libis_func_is_real(f))   { libis_irset_r(z0,z1,libis_func_real_p(f),libis_func_real_p(f)); }
  else if(libis_func_is_var(f))    {
    libis_irset_d(z0,z1,1,1);
    for(i=0; i<libis_func_var_size(f); i++){
      if(libis_func_var_pow(f,i)!=0){
        if(0<=libis_func_var_num(f,i) && libis_func_var_num(f,i)<n){
          libis_irpow_ri(a0,a1,x0[libis_func_var_num(f,i)],x1[libis_func_var_num(f,i)],libis_func_var_pow(f,i));
        }else{ libis_rset_nan(a0); libis_rset_nan(a1); }
        libis_irmul_rr(z0,z1,z0,z1,a0,a1);
      }
    }
  }
  else if(libis_func_is_add(f))    {
    libis_irset_d(z0,z1,0,0);
    for(i=0; i<libis_func_asize(f); i++){
      libis_irvec_func(a0,a1,libis_func_aget(f,i),n,x0,x1);
      libis_iradd_rr(z0,z1,z0,z1,a0,a1);
    }
  }
  else if(libis_func_is_mul(f))    {
    libis_irset_d(z0,z1,1,1);
    for(i=0; i<libis_func_asize(f); i++){
      libis_irvec_func(a0,a1,libis_func_aget(f,i),n,x0,x1);
      libis_irmul_rr(z0,z1,z0,z1,a0,a1);
    }
  }
  else if(libis_func_is(f,"sqrt")) { libis_irvec_func(a0,a1,libis_func_aget(f,0),n,x0,x1); libis_irsqrt_r(z0,z1,a0,a1); }
  else if(libis_func_is(f,"pow"))  {
    libis_irvec_func(a0,a1,libis_func_aget(f,0),n,x0,x1);
    libis_irvec_func(b0,b1,libis_func_aget(f,1),n,x0,x1);
    /* Only singleton integer exponents have an interval implementation. */
    if(mpfr_equal_p(b0,b1) && mpfr_integer_p(b0) && mpfr_fits_sint_p(b0,MPFR_RNDN)){
      libis_irpow_ri(z0,z1,a0,a1,(int)mpfr_get_si(b0,MPFR_RNDN));
    }
  }
  if(libis_func_has_power(f))      { libis_irpow_ri(z0,z1,z0,z1,libis_func_power(f)); }
  libis_irset_r(y0,y1,z0,z1);
  RF(a0); RF(a1); RF(b0); RF(b1); RF(z0); RF(z1);
}

/**
 @if en
 @brief Evaluate up to m list entries. Set remaining outputs to NaN. A non-list sets all outputs to NaN.
 @param[in] m Number of results.
 @param[out] y0 Initialized lower bounds.
 @param[out] y1 Initialized upper bounds.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x0 Lower bounds of the n coordinates.
 @param[in] x1 Upper bounds of the n coordinates.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 libis_irvec_func_list(m, y0, y1, f, n, x0, x1);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_irvec_func(), libis_func_aget(), libis_rset_nan()
 @else
 @brief リストの先頭から最大 m 件を評価する。残りの出力は NaN とする。リストでない場合は全要素を NaN とする。
 @param[in] m 結果の個数。
 @param[out] y0 初期化済みの下限格納先。
 @param[out] y1 初期化済みの上限格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x0 n 個の座標の下限配列。
 @param[in] x1 n 個の座標の上限配列。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_irvec_func_list(m, y0, y1, f, n, x0, x1);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_irvec_func(), libis_func_aget(), libis_rset_nan()
 @endif
 */
void libis_irvec_func_list(int m, rmulti **y0, rmulti **y1, func_t *f, int n, rmulti **x0, rmulti **x1)
{
  int i;
  for(i=0; i<m; i++){
    if(libis_func_is_list(f) && i<libis_func_asize(f)){
      libis_irvec_func(y0[i],y1[i],libis_func_aget(f,i),n,x0,x1);
    }else{
      libis_rset_nan(y0[i]); libis_rset_nan(y1[i]);
    }
  }
}

/** @} */


/**
 @if en
 @brief Evaluate complex intervals. Powers require a singleton int exponent. Unsupported operations give NaN.
 @param[out] y0 Initialized lower bounds.
 @param[out] y1 Initialized upper bounds.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x0 Lower bounds of the n coordinates.
 @param[in] x1 Upper bounds of the n coordinates.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 libis_icvec_func(y0, y1, f, n, x0, x1);
 @endcode
 @see libis_cget_prec(), libis_cset_nan(), libis_func_is(), libis_cset_inf(), libis_func_is_zero()
 @else
 @brief 複素区間で評価する。べき乗の指数は int に収まる一点の整数に限る。未対応の演算は NaN とする。
 @param[out] y0 初期化済みの下限格納先。
 @param[out] y1 初期化済みの上限格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x0 n 個の座標の下限配列。
 @param[in] x1 n 個の座標の上限配列。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_icvec_func(y0, y1, f, n, x0, x1);
 @endcode
 @see libis_cget_prec(), libis_cset_nan(), libis_func_is(), libis_cset_inf(), libis_func_is_zero()
 @endif
 */
void libis_icvec_func(cmulti *y0, cmulti *y1, func_t *f, int n, cmulti **x0, cmulti **x1)
{
  int prec,i;
  cmulti *a0=NULL,*a1=NULL,*b0=NULL,*b1=NULL,*z0=NULL,*z1=NULL;
  prec=MAX2(libis_cget_prec(y0),libis_cget_prec(y1));
  CA(a0,prec); CA(a1,prec); CA(b0,prec); CA(b1,prec); CA(z0,prec); CA(z1,prec);
  libis_cset_nan(z0); libis_cset_nan(z1);
  if(f==NULL)                { FUNC_ERROR_ARG1("libis_icvec_func",f); }
  else if(libis_func_is(f,"nan"))  { libis_cset_nan(z0); libis_cset_nan(z1); }
  else if(libis_func_is(f,"inf"))  { libis_cset_inf(z0,1,1); libis_cset_inf(z1,1,1); }
  else if(libis_func_is_zero(f))   { libis_icset_d(z0,z1,0,0); }
  else if(libis_func_is_one(f))    { libis_icset_d(z0,z1,1,1); }
  else if(libis_func_is_bigint(f)) { libis_icset_bigint(z0,z1,libis_func_bigint_p(f)); }
  else if(libis_func_is_real(f))   { libis_icset_r(z0,z1,libis_func_real_p(f),libis_func_real_p(f)); }
  else if(libis_func_is_complex(f)){ libis_icset_c(z0,z1,libis_func_complex_p(f),libis_func_complex_p(f)); }
  else if(libis_func_is_var(f))    {
    libis_icset_d(z0,z1,1,1);
    for(i=0; i<libis_func_var_size(f); i++){
      if(libis_func_var_pow(f,i)!=0){
        if(0<=libis_func_var_num(f,i) && libis_func_var_num(f,i)<n){
          libis_icpow_ci(a0,a1,x0[libis_func_var_num(f,i)],x1[libis_func_var_num(f,i)],libis_func_var_pow(f,i));
        }else{ libis_cset_nan(a0); libis_cset_nan(a1); }
        libis_icmul_cc(z0,z1,z0,z1,a0,a1);
      }
    }
  }
  else if(libis_func_is_add(f))  {
    libis_icset_d(z0,z1,0,0);
    for(i=0; i<libis_func_asize(f); i++){
      libis_icvec_func(a0,a1,libis_func_aget(f,i),n,x0,x1);
      libis_icadd_cc(z0,z1,z0,z1,a0,a1);
    }
  }
  else if(libis_func_is_mul(f))  {
    libis_icset_d(z0,z1,1,1);
    for(i=0; i<libis_func_asize(f); i++){
      libis_icvec_func(a0,a1,libis_func_aget(f,i),n,x0,x1);
      libis_icmul_cc(z0,z1,z0,z1,a0,a1);
    }
  }
  else if(libis_func_is(f,"pow"))  {
    libis_icvec_func(a0,a1,libis_func_aget(f,0),n,x0,x1);
    libis_icvec_func(b0,b1,libis_func_aget(f,1),n,x0,x1);
    if(mpfr_zero_p(C_I(b0)) && mpfr_zero_p(C_I(b1)) &&
       mpfr_equal_p(C_R(b0),C_R(b1)) && mpfr_integer_p(C_R(b0)) &&
       mpfr_fits_sint_p(C_R(b0),MPFR_RNDN)){
      libis_icpow_ci(z0,z1,a0,a1,(int)mpfr_get_si(C_R(b0),MPFR_RNDN));
    }
  }
  if(libis_func_has_power(f))      { libis_icpow_ci(z0,z1,z0,z1,libis_func_power(f)); }
  libis_icset_c(y0,y1,z0,z1);
  CF(a0); CF(a1); CF(b0); CF(b1); CF(z0); CF(z1);
}

/**
 @if en
 @brief Evaluate up to m list entries. Fill missing outputs with NaN. A non-list counts as empty.
 @param[in] m Number of results.
 @param[out] y0 Initialized lower bounds.
 @param[out] y1 Initialized upper bounds.
 @param[in] f Expression tree.
 @param[in] n Number of coordinates.
 @param[in] x0 Lower bounds of the n coordinates.
 @param[in] x1 Upper bounds of the n coordinates.
 @details Keep caller-owned output separate from inputs. Rounding follows the scalar operations at the working precision. No return value.
 @code{.c}
 libis_icvec_func_list(m, y0, y1, f, n, x0, x1);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_icvec_func(), libis_func_aget()
 @else
 @brief リストを最大 m 件評価し、不足分を NaN とする。リスト以外は空として扱う。
 @param[in] m 結果の個数。
 @param[out] y0 初期化済みの下限格納先。
 @param[out] y1 初期化済みの上限格納先。
 @param[in] f 式木。
 @param[in] n 座標数。
 @param[in] x0 n 個の座標の下限配列。
 @param[in] x1 n 個の座標の上限配列。
 @details 呼出側所有の出力は入力と分ける。丸めは作業精度でのスカラー演算に従う。 戻り値なし。
 @code{.c}
 libis_icvec_func_list(m, y0, y1, f, n, x0, x1);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_icvec_func(), libis_func_aget()
 @endif
 */
void libis_icvec_func_list(int m, cmulti **y0, cmulti **y1, func_t *f, int n, cmulti **x0, cmulti **x1)
{
  for(int i=0;i<m;i++){
    if(libis_func_is_list(f) && i<libis_func_asize(f)){
      libis_icvec_func(y0[i],y1[i],libis_func_aget(f,i),n,x0,x1);
    }else{
      libis_cset_nan(y0[i]); libis_cset_nan(y1[i]);
    }
  }
}




//EOF
