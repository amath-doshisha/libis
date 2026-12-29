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
#include"is_cvec.h"
#include"is_rsolve.h"
#include"is_csolve.h"

#define FR(F) libis_func_retain(F)

//////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Solve Ax=b for square A. Return NULL for incompatible dimensions or failed factorization.
 @param[in] A Transfer one owned reference.
 @param[in] b Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_mat_solve(A, b);
 @endcode
 @see libis_func_evalf(), libis_func_clone(), libis_func_rows(), libis_func_cols(), libis_func_size()
 @else
 @brief 正方行列 A の方程式 Ax=b を解く。次元不一致または分解失敗時は NULL を返す。
 @param[in] A 所有する参照を一つ渡す。
 @param[in] b 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_mat_solve(A, b);
 @endcode
 @see libis_func_evalf(), libis_func_clone(), libis_func_rows(), libis_func_cols(), libis_func_size()
 @endif
 */
func_t *libis_func_mat_solve(func_t *A, func_t *b)
{
  func_t *x=NULL,*C=NULL;
  int m,n,k,info;
  x=libis_func_evalf(libis_func_clone(FR(b)));
  C=libis_func_evalf(libis_func_clone(FR(A)));
  m=libis_func_rows(C);
  n=libis_func_cols(C);
  k=libis_func_size(x);
  if(m!=n || n!=k){
    x=libis_func_del(x);
  }else if(libis_func_is(C,"rmat") && libis_func_is(x,"rvec")){
    libis_rsolve(n,1,libis_func_rvec_p(x),libis_func_rvec_size(x),libis_func_rmat_p(C),libis_func_rmat_ld(C),&info);
    if(info){ x=libis_func_del(x); }
  }else if(libis_func_is(C,"cmat") && libis_func_is(x,"cvec")){
    libis_csolve(n,1,libis_func_cvec_p(x),libis_func_cvec_size(x),libis_func_cmat_p(C),libis_func_cmat_ld(C),&info);
    if(info){ x=libis_func_del(x); }
  }else if(libis_func_is(C,"cmat") && libis_func_is(x,"rvec")){
    x=libis_func_rvec_get_cvec(x);
    libis_csolve(n,1,libis_func_cvec_p(x),libis_func_cvec_size(x),libis_func_cmat_p(C),libis_func_cmat_ld(C),&info);
    if(info){ x=libis_func_del(x); }
  }else if(libis_func_is(C,"rmat") && libis_func_is(x,"cvec")){
    C=libis_func_rmat_get_cmat(C);
    libis_csolve(n,1,libis_func_cvec_p(x),libis_func_cvec_size(x),libis_func_cmat_p(C),libis_func_cmat_ld(C),&info);
    if(info){ x=libis_func_del(x); }
  }else{ FUNC_ERROR_ARG2("libis_func_mat_solve",A,b); }
  C=libis_func_del(C);
  A=libis_func_del(A);
  b=libis_func_del(b);
  return x;
}


//////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Solve a univariate polynomial equation using the method for its degree.
 @param[in] f Transfer one owned reference.
 @return A scalar for a linear equation or a single higher-degree monomial, a root list otherwise. NULL for unsupported input. Release with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_solve(f);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_n_var(), libis_func_degree(), libis_func_poly_solve_linear(), libis_func_poly_solve_quadratic()
 @else
 @brief 一変数多項式の次数に応じた方法で方程式を解く。
 @param[in] f 所有する参照を一つ渡す。
 @return 一次式または三次以上の単項式ではスカラー、他の対応する式では根のリスト。対象外は NULL。libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_solve(f);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_n_var(), libis_func_degree(), libis_func_poly_solve_linear(), libis_func_poly_solve_quadratic()
 @endif
 */
func_t *libis_func_poly_solve(func_t *f)
{
  func_t *x=NULL;
  if(libis_func_is_poly(f) && libis_func_poly_n_var(f)==1){
    if     (libis_func_degree(f)==1){ x=libis_func_poly_solve_linear(FR(f)); }
    else if(libis_func_degree(f)==2){ x=libis_func_poly_solve_quadratic(FR(f)); }
    else if(libis_func_degree(f)>=3){ x=libis_func_poly_solve_degree_n(FR(f)); }
  }
  f=libis_func_del(f);
  return x;
}

//////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Solve a linear equation in one variable.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_solve_linear(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_zero(), libis_func_is_poly(), libis_func_poly_n_var(), libis_func_degree()
 @else
 @brief 一変数の一次方程式を解く。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_solve_linear(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_zero(), libis_func_is_poly(), libis_func_poly_n_var(), libis_func_degree()
 @endif
 */
func_t *libis_func_poly_solve_linear(func_t *f)                   //ax+b=0 の解
{
  func_t *x=NULL,*a=NULL,*b=NULL;
  if(libis_func_is_mono_not_num(f) && libis_func_degree(f)==1 && libis_func_poly_n_var(f)==1){ x=libis_func_zero(); }       //b=0 のとき
  else if(libis_func_is_poly(f) && libis_func_poly_n_var(f)==1 && libis_func_degree(f)==1){
    a=libis_func_poly_clone_coeff_degree_n(f,1);
    b=libis_func_number_pull(FR(f));
    x=libis_func_poly_calculate_solution(FR(a),FR(b));
  }
  a=libis_func_del(a);
  b=libis_func_del(b);
  f=libis_func_del(f);
  return x;
}

//////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Solve a univariate quadratic by selecting a case from its coefficients.
 @param[in] f Transfer one owned reference.
 @return Owned list with a double root listed once, or NULL for unsupported input.
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_solve_quadratic(f);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_n_var(), libis_func_degree(), libis_func_poly_get_mono_degree_n(), libis_func_poly_solve_quadratic_ac()
 @else
 @brief 一変数の二次方程式を係数に応じて解く。
 @param[in] f 所有する参照を一つ渡す。
 @return 重根を一つにまとめた解のリスト。対象外では NULL。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_solve_quadratic(f);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_n_var(), libis_func_degree(), libis_func_poly_get_mono_degree_n(), libis_func_poly_solve_quadratic_ac()
 @endif
 */
func_t *libis_func_poly_solve_quadratic(func_t *f)
{
  func_t *x=NULL;
  if(libis_func_is_poly(f) && libis_func_poly_n_var(f)==1 && libis_func_degree(f)==2){
    if(libis_func_poly_get_mono_degree_n(f,1)==NULL){ x=libis_func_poly_solve_quadratic_ac(FR(f)); }
    else if(libis_func_poly_get_mono_degree_n(f,0)==NULL){ x=libis_func_poly_solve_quadratic_ab(FR(f)); }
    else{ x=libis_func_poly_solve_quadratic_abc(FR(f)); }
    libis_func_a_rm_null(x);
  }
  f=libis_func_del(f);
  return x;
}

/**
 @if en
 @brief Solve the univariate quadratic ax²+c = 0.
 @param[in] f Transfer one owned reference.
 @return Two slots with the second left NULL for c = 0. Unsupported input gives NULL.
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_solve_quadratic_ac(f);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_n_var(), libis_func_degree(), libis_func_poly_get_mono_degree_n(), libis_func_list()
 @else
 @brief 一変数の二次方程式 ax²+c = 0 を解く。
 @param[in] f 所有する参照を一つ渡す。
 @return 2 要素のリスト。c = 0 のとき第 2 要素は NULL。対象外では NULL。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_solve_quadratic_ac(f);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_n_var(), libis_func_degree(), libis_func_poly_get_mono_degree_n(), libis_func_list()
 @endif
 */
func_t *libis_func_poly_solve_quadratic_ac(func_t *f)          //ax^2+c=0 の解 (c=0を含む) x=+-sqrt(-c/a)
{
  func_t *x=NULL,*a=NULL,*c=NULL;
  if(libis_func_is_poly(f) && libis_func_poly_n_var(f)==1 && libis_func_degree(f)==2 && libis_func_poly_get_mono_degree_n(f,1)==NULL){
    x=libis_func_list(2);
    a=libis_func_poly_clone_coeff_degree_n(f,2);
    c=libis_func_number_pull(FR(f));
    if(libis_func_is_zero(c)){ x->a[0]=libis_func_zero(); }
    else{
      x->a[0]=libis_func_poly_calculate_solution(FR(a),FR(c));
      x->a[0]=libis_func_sqrt(x->a[0]);
      x->a[1]=libis_func_mul(libis_func_bigint_int(-1,1),FR(x->a[0]));
    }
  }
  f=libis_func_del(f);
  a=libis_func_del(a);
  c=libis_func_del(c);
  return x;
}

/**
 @if en
 @brief Solve the univariate quadratic ax²+bx = 0.
 @param[in] f Transfer one owned reference.
 @return A list containing zero and −b/a, or NULL for unsupported input.
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_solve_quadratic_ab(f);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_n_var(), libis_func_degree(), libis_func_poly_get_mono_degree_n(), libis_func_poly_clone_coeff_degree_n()
 @else
 @brief 一変数の二次方程式 ax²+bx = 0 を解く。
 @param[in] f 所有する参照を一つ渡す。
 @return 零と −b/a を格納したリスト。対象外では NULL。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_solve_quadratic_ab(f);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_n_var(), libis_func_degree(), libis_func_poly_get_mono_degree_n(), libis_func_poly_clone_coeff_degree_n()
 @endif
 */
func_t *libis_func_poly_solve_quadratic_ab(func_t *f)        //ax^2+bx=0 の解 x=0,-b/a
{
  func_t *x=NULL,*a=NULL,*b=NULL;
  if(libis_func_is_poly(f) && libis_func_poly_n_var(f)==1 && libis_func_degree(f)==2 && libis_func_poly_get_mono_degree_n(f,0)==NULL){
    a=libis_func_poly_clone_coeff_degree_n(f,2);
    b=libis_func_poly_clone_coeff_degree_n(f,1);
    x=libis_func_list(2);
    x->a[0]=libis_func_zero();
    x->a[1]=libis_func_poly_calculate_solution(FR(a),FR(b));
  }
  f=libis_func_del(f);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return x;
}

/**
 @if en
 @brief Solve the univariate quadratic ax²+bx+c = 0.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_poly_solve_quadratic_abc(f);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_n_var(), libis_func_degree(), libis_func_poly_clone_coeff_degree_n(), libis_func_number_pull()
 @else
 @brief 一変数の二次方程式 ax²+bx+c = 0 を解く。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_poly_solve_quadratic_abc(f);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_n_var(), libis_func_degree(), libis_func_poly_clone_coeff_degree_n(), libis_func_number_pull()
 @endif
 */
func_t *libis_func_poly_solve_quadratic_abc(func_t *f)                //ax^2+bx+c=0 の解 x={-b+-sqrt(b^2-4ac)}/2a
{
  func_t *x=NULL,*a=NULL,*b=NULL,*c=NULL;
  if(libis_func_is_poly(f) && libis_func_poly_n_var(f)==1 && libis_func_degree(f)==2){
    a=libis_func_poly_clone_coeff_degree_n(f,2);
    b=libis_func_poly_clone_coeff_degree_n(f,1);
    c=libis_func_number_pull(FR(f));
    x=libis_func_poly_quadratic_formula(FR(a), FR(b), FR(c));
  }
  a=libis_func_del(a);
  b=libis_func_del(b);
  c=libis_func_del(c);
  f=libis_func_del(f);
  return x;
}

//////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate −b/a for the equation ax+b=0.
 @param[in] a Transfer one owned reference.
 @param[in] b Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_calculate_solution(a, b);
 @endcode
 @see libis_func_div(), libis_func_expand(), libis_func_mul(), libis_func_bigint_int(), libis_func_evalf()
 @else
 @brief 一次方程式 ax+b=0 の解 −b/a を数値評価する。
 @param[in] a 所有する参照を一つ渡す。
 @param[in] b 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_calculate_solution(a, b);
 @endcode
 @see libis_func_div(), libis_func_expand(), libis_func_mul(), libis_func_bigint_int(), libis_func_evalf()
 @endif
 */
func_t *libis_func_poly_calculate_solution(func_t *a,func_t *b)                              //x=-b/aの計算
{
  func_t *x=NULL;
  x=libis_func_div(FR(b),FR(a));
  x=libis_func_expand(libis_func_mul(x,libis_func_bigint_int(-1,1)));
  x=libis_func_evalf(x);
  a=libis_func_del(a);
  b=libis_func_del(b);
  return x;
}

/**
 @if en
 @brief Compute the roots of ax²+bx+c = 0, leaving the second slot empty for a double root.
 @param[in] a Transfer one owned reference.
 @param[in] b Transfer one owned reference.
 @param[in] c Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_quadratic_formula(a, b, c);
 @endcode
 @see libis_func_mul(), libis_func_bigint_int(), libis_func_sub(), libis_func_pow_n(), libis_func_sqrt()
 @else
 @brief 二次方程式 ax²+bx+c = 0 の根を求める。重根のときは 2 番目の位置を空にする。
 @param[in] a 所有する参照を一つ渡す。
 @param[in] b 所有する参照を一つ渡す。
 @param[in] c 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_quadratic_formula(a, b, c);
 @endcode
 @see libis_func_mul(), libis_func_bigint_int(), libis_func_sub(), libis_func_pow_n(), libis_func_sqrt()
 @endif
 */
func_t *libis_func_poly_quadratic_formula(func_t *a,func_t *b,func_t *c)                      //解の公式
{
  func_t *x=NULL,*x1=NULL,*x2=NULL;
  x=libis_func_mul(libis_func_bigint_int(4,1),libis_func_mul(FR(a),FR(c)));              //4ac
  x=libis_func_sub(libis_func_pow_n(FR(b),2),x);                          //b^2-4ac
  x=libis_func_sqrt(x);                                                               //sqrt(b^2-4ac)
  x=libis_func_evalf(x);
  x1=libis_func_sub(FR(x),FR(b));
  x1=libis_func_div(x1,libis_func_mul(libis_func_bigint_int(2,1),FR(a)));
  if(!libis_func_is_zero(x)){                                                    //not重解ならば
    x2=libis_func_mul(libis_func_bigint_int(-1,1),libis_func_add(FR(b),FR(x)));
    x2=libis_func_div(x2,libis_func_mul(libis_func_bigint_int(2,1),FR(a)));
  }
  x=libis_func_del(x);
  x=libis_func_list(2);
  x->a[0]=FR(x1);
  x->a[1]=FR(x2);
  a=libis_func_del(a);
  b=libis_func_del(b);
  c=libis_func_del(c);
  x1=libis_func_del(x1);
  x2=libis_func_del(x2);
  return x;
}

//////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Solve a higher-degree polynomial in one variable using Weierstrass iteration.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Degree at least three. A zero root is included once. The last approximations are returned after at most 21 steps even if convergence was not reached.
 @code{.c}
 func_t * result = libis_func_poly_solve_degree_n(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_zero(), libis_func_asize(), libis_func_is_number(), libis_func_poly_degree_max()
 @else
 @brief 一変数の高次方程式を解く。反復にはワイエルシュトラス法を使う。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 三次以上を対象とし、零根は一つだけ含める。収束しない場合でも最大 21 回の反復で得た近似値を返す。
 @code{.c}
 func_t * result = libis_func_poly_solve_degree_n(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_zero(), libis_func_asize(), libis_func_is_number(), libis_func_poly_degree_max()
 @endif
 */
func_t *libis_func_poly_solve_degree_n(func_t *f)
{
  int n=0,i,j,k=0;
  func_t *x=NULL,*g=NULL;
  cmulti **c1=NULL,**c2=NULL,**c3=NULL;
  if(libis_func_poly_n_var(f)!=1 || libis_func_degree(f)<3) return libis_func_del(f);
  if(libis_func_is_mono_not_num(f)){ x=libis_func_zero(); }       //x^n=0 のとき
  else{
    for(i=0; i<libis_func_asize(f); i++){
      if(libis_func_is_number(f->a[i])){
	g=FR(f);
	n=libis_func_poly_degree_max(g);
	x=libis_func_list(n);
    	break;	
      }else if(i==libis_func_asize(f)-1 && !libis_func_is_number(f->a[i])){
	g=libis_func_poly_div_q(FR(f),FR(libis_func_mono_get_var(f->a[i])));
	n=libis_func_poly_degree_max(g);
	x=libis_func_list(n+1);
	x->a[n]=libis_func_zero();
      }
    }
    if(n<=0){ libis_func_del(g); libis_func_del(f); return libis_func_del(x); }
    c1=libis_cvec_allocate(n);  //係数
    c2=libis_cvec_allocate(n);  //初期値
    c3=libis_cvec_allocate(n);  //出力
    libis_func_poly_get_monic_coeff_cvec(n,c1,g);
    libis_func_init_val(n,c2,c1);
    i=0;
    while(i!=1){
      k=k+1;
      i=libis_func_weierstrass_step(n,c3,c2,c1);
      for(j=0; j<n; j++){
	libis_cset_c(c2[j],c3[j]);
      }
      if(k>20) break;
    }
    for(j=0; j<n; j++){
      x->a[j]=libis_func_complex();
      libis_cset_c(x->a[j]->p.cm,c3[j]);
    }
  }
  f=libis_func_del(f);
  g=libis_func_del(g);
  c1=libis_cvec_free(n,c1);
  c2=libis_cvec_free(n,c2);
  c3=libis_cvec_free(n,c3);
  return x;
}

//////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Solve recursively by substituting the roots of a univariate polynomial into the remaining equations.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Failure path: LIBIS_FAIL.
 @code{.c}
 func_t * result = libis_func_poly_list_solve(f);
 @endcode
 @see libis_func_is_poly_list(), libis_func_clone(), libis_func_asize(), libis_func_poly_n_var(), libis_func_list()
 @else
 @brief 一変数多項式の根を残りの式に代入して再帰的に解く。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_t * result = libis_func_poly_list_solve(f);
 @endcode
 @see libis_func_is_poly_list(), libis_func_clone(), libis_func_asize(), libis_func_poly_n_var(), libis_func_list()
 @endif
 */
func_t *libis_func_poly_list_solve(func_t *f)                          //連立方程式を解く
{
  int i=0,j,k=0,n;
  func_t *a=NULL,*b=NULL,*g=NULL,*h=NULL,*x=NULL;
  if(libis_func_is_poly_list(f)){
    h=libis_func_clone(FR(f));
    for(i=0; i<libis_func_asize(h); i++){
      if(libis_func_poly_n_var(h->a[i])==1){
	a=libis_func_list(0);
	b=libis_func_list(3);
	k=libis_func_poly_var1n(h->a[i]);
	x=libis_func_poly_solve(h->a[i]); h->a[i]=NULL;
	libis_func_a_rm_null(h);
	if(libis_func_is_number(x)){
	  b->a[0]=libis_func_var1(k,1);
	  b->a[1]=FR(x);
	  g=libis_func_maps(FR(h),k,FR(x));
	  for(n=0; n<libis_func_asize(g); n++){
	    if(!libis_func_is_zero(g->a[n]) && libis_func_is_number(g->a[n])){
	      libis_print_red(); printf("ERROR exist num\n"); libis_func_print(g); printf("\n"); libis_print_reset();
	      LIBIS_FAIL();
	    }
	  }
	  b->a[2]=libis_func_poly_list_solve(FR(g));
	  libis_func_a_append(a,FR(b));
	}
	else{
	  for(j=0; j<libis_func_asize(x); j++){
	    b->a[0]=libis_func_var1(k,1);
	    b->a[1]=FR(x->a[j]);
	    g=libis_func_maps(FR(h),k,FR(x->a[j]));
	    for(n=0; n<libis_func_asize(g); n++){
	      if(!libis_func_is_zero(g->a[n]) && libis_func_is_number(g->a[n])){
		libis_print_red(); printf("ERROR exist num\n"); libis_func_print(g); printf("\n"); libis_print_reset();
		LIBIS_FAIL();
	      }
	    }

	    b->a[2]=libis_func_poly_list_solve(FR(g));
	    libis_func_a_append(a,FR(b));
	    g=libis_func_del(g);g=NULL;
	    b=libis_func_del(b);b=libis_func_list(3);
	  }
	}
	break;
      }
    }
  }
  f=libis_func_del(f);
  b=libis_func_del(b);
  g=libis_func_del(g);
  h=libis_func_del(h);
  x=libis_func_del(x);
  return a;
}

/**
 @if en
 @brief Sort variables in each solution and apply the same permutation to their values.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_list_solve_and_arrange(f);
 @endcode
 @see libis_func_is_poly_list(), libis_func_poly_list_solve(), libis_func_list_sol_convert_tree(), libis_func_asize(), libis_func_args_sort_with_index()
 @else
 @brief 各解の変数を整列し、対応する値を同じ順に並べ替える。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_list_solve_and_arrange(f);
 @endcode
 @see libis_func_is_poly_list(), libis_func_poly_list_solve(), libis_func_list_sol_convert_tree(), libis_func_asize(), libis_func_args_sort_with_index()
 @endif
 */
func_t *libis_func_poly_list_solve_and_arrange(func_t *f)
{
  int i,size1,size2,*I;
  func_t *g=NULL;
  if(libis_func_is_poly_list(f)){
    g=libis_func_poly_list_solve(FR(f));
    if(g!=NULL){
      g=libis_func_list_sol_convert_tree(g);
      size1=libis_func_asize(g);
      for(i=0; i<size1; i++){
        size2=libis_func_asize(g->a[i]->a[0]);
        I=libis_ivec_allocate(size2);
	libis_func_args_sort_with_index(g->a[i]->a[0],I);
	libis_func_args_reverse(g->a[i]->a[0]);
	libis_ivec_reverse(size2,I);
	libis_func_args_arrange(g->a[i]->a[1],I);
        I=libis_ivec_free(I);
      }
    }
  }
  f=libis_func_del(f);
  return g;
}

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate f and store its numerical value in the complex scalar x.
 @param[out] x Numerical value of f.
 @param[in] f Expression node f.
 @details No return value. Invalid arguments enter the expression error handler. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_change_cmulti(x, f);
 @endcode
 @see libis_func_evalf(), libis_cset_d(), libis_func_is_complex(), libis_cset_c(), libis_func_is_real()
 @else
 @brief f を評価して複素数 x に数値を格納する。
 @param[out] x 式 f の数値評価を格納する。
 @param[in] f 式ノード f。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_change_cmulti(x, f);
 @endcode
 @see libis_func_evalf(), libis_cset_d(), libis_func_is_complex(), libis_cset_c(), libis_func_is_real()
 @endif
 */
void libis_func_change_cmulti(cmulti *x, func_t *f)            //(cmulti)x=(func)f
{
  func_t *g=NULL;
  g=libis_func_evalf(FR(f));
  if(g==NULL)                 { libis_cset_d(x,0.0); }
  else if(libis_func_is_complex(g)) { libis_cset_c(x,g->p.cm); }
  else if(libis_func_is_real(g))    { libis_cset_r(x,g->p.rm); }
  else{ FUNC_ERROR_ARG1("libis_func_change_cmulti",f); }
  g=libis_func_del(g);
}

/**
 @if en
 @brief Return a list containing the variables followed by their corresponding complex values.
 @param[in] n Number of variables and values.
 @param[in] x Input vector of n complex values.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 func_t * result = libis_func_variable_value_lists_from_cvec(n, x);
 @endcode
 @see libis_func_list(), libis_func_var1(), libis_func_complex(), libis_cset_c(), libis_func_a_append()
 @else
 @brief 変数列と対応する複素数値列をこの順で含むリストを返す。
 @param[in] n 変数と対応する値の個数。
 @param[in] x 複素数を n 個格納した入力ベクトル。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 func_t * result = libis_func_variable_value_lists_from_cvec(n, x);
 @endcode
 @see libis_func_list(), libis_func_var1(), libis_func_complex(), libis_cset_c(), libis_func_a_append()
 @endif
 */
func_t *libis_func_variable_value_lists_from_cvec(int n, cmulti **x)      //(list)x=(cmulti)x
{
  int i;
  func_t *f=NULL,*g=NULL,*h=NULL;
  f=libis_func_list(0);
  g=libis_func_list(n);
  h=libis_func_list(n);
  for(i=0;i<n;i++){
    g->a[i]=libis_func_var1(i,1);
    h->a[i]=libis_func_complex();
    libis_cset_c(h->a[i]->p.cm,x[i]);
  }
  libis_func_a_append(f,FR(g));
  libis_func_a_append(f,FR(h));
  g=libis_func_del(g);
  h=libis_func_del(h);
  return f;
}

/**
 @if en
 @brief Write monic coefficients in descending degree order, omitting the leading one.
 @param[in] n Positive polynomial degree.
 @param[out] z Coefficients from degree n−1 down to zero, divided by the degree-n coefficient.
 @param[in] f Expression node f.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_poly_get_monic_coeff_cvec(n, z, f);
 @endcode
 @see libis_func_is_poly(), libis_callocate(), libis_func_poly_clone_coeff_degree_n(), libis_func_change_cmulti(), libis_func_number_pull()
 @else
 @brief 最高次の係数を 1 に正規化し、最高次を除く係数を降べき順に格納する。
 @param[in] n 多項式の正の次数。
 @param[out] z 各係数を n 次係数で割り、n−1 次から定数項まで順に格納する。
 @param[in] f 式ノード f。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_poly_get_monic_coeff_cvec(n, z, f);
 @endcode
 @see libis_func_is_poly(), libis_callocate(), libis_func_poly_clone_coeff_degree_n(), libis_func_change_cmulti(), libis_func_number_pull()
 @endif
 */
void libis_func_poly_get_monic_coeff_cvec(int n, cmulti **z, func_t *f)                  //係数
{
  int i;
  func_t *fa_0=NULL,*g=NULL;
  cmulti *a_0=NULL;
  if(libis_func_is_poly(f)){
    a_0=libis_callocate();
    fa_0=libis_func_poly_clone_coeff_degree_n(f,n);           //a_0の作成
    libis_func_change_cmulti(a_0,fa_0);
    for(i=1; i<=n; i++){
      if(n-i!=0){
	g=libis_func_poly_clone_coeff_degree_n(f,n-i);
	libis_func_change_cmulti(z[i-1],g);
      }else{
	g=libis_func_number_pull(FR(f));
	libis_func_change_cmulti(z[i-1],g);
      }
      libis_cdiv_cc(z[i-1],z[i-1],a_0);
      g=libis_func_del(g); g=NULL;
    }
  }
  fa_0=libis_func_del(fa_0);
  g=libis_func_del(g);
  a_0=libis_cmfree(a_0);
}

//////////////////////////////////////////////////////////////////
//Weierstrass法
//////////////////////////////////////////////////////////////////
/**
 @if en
 @brief Compute the starting radius and centroid for a monic polynomial of positive degree n.
 @param[out] r Initial radius |a[n−1]|^(1/n).
 @param[out] g Center −a[0]/n.
 @param[in] n Polynomial degree. Nonpositive values set both outputs to NaN.
 @param[in] a Monic polynomial coefficients in descending degree order, omitting the leading one.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_init_radius_and_center(r, g, n, a);
 @endcode
 @see libis_cdiv_cd(), libis_cneg_c(), libis_rabs_c(), libis_rpow_rd()
 @else
 @brief 正の次数 n のモニック多項式について初期半径と重心を計算する。
 @param[out] r 初期半径 |a[n−1]|^(1/n)。
 @param[out] g 中心 −a[0]/n。
 @param[in] n 多項式の次数。0 以下なら両出力を NaN とする。
 @param[in] a 最高次の 1 を除いたモニック多項式の降べき順の係数列。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_init_radius_and_center(r, g, n, a);
 @endcode
 @see libis_cdiv_cd(), libis_cneg_c(), libis_rabs_c(), libis_rpow_rd()
 @endif
 */
void libis_func_init_radius_and_center(rmulti *r, cmulti *g, int n, cmulti **a)  //半径r(小澤の初期値)と重心
{
  double N;
  if(n<=0){ libis_rset_nan(r); libis_cset_nan(g); return; }
  libis_cdiv_cd(g,a[0],(double)(n));       //重心
  libis_cneg_c(g,g);
  N=1.0/(double)(n);
  libis_rabs_c(r,a[n-1]);                   //半径
  libis_rpow_rd(r,r,N);
}

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Place the starting approximations for Weierstrass iteration on a circle.
 @param[in] n Positive polynomial degree.
 @param[out] z The n initial approximations on a circle.
 @param[in] a Monic polynomial coefficients in descending degree order, omitting the leading one.
 @details No return value. Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 libis_func_init_val(n, z, a);
 @endcode
 @see libis_rallocate(), libis_callocate(), libis_func_init_radius_and_center(), libis_rset_d(), libis_cset_polar()
 @else
 @brief ワイエルシュトラス法の初期近似を円周上に配置する。
 @param[in] n 多項式の正の次数。
 @param[out] z 円周上に配置した n 個の初期近似。
 @param[in] a 最高次の 1 を除いたモニック多項式の降べき順の係数列。
 @details 戻り値なし。 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 libis_func_init_val(n, z, a);
 @endcode
 @see libis_rallocate(), libis_callocate(), libis_func_init_radius_and_center(), libis_rset_d(), libis_cset_polar()
 @endif
 */
void libis_func_init_val(int n, cmulti **z, cmulti **a)                         //初期値
{
  int j;
  double theta;
  rmulti *r=NULL,*b=NULL;
  cmulti *g=NULL,*c=NULL;
  r=libis_rallocate();
  b=libis_rallocate();
  g=libis_callocate();
  c=libis_callocate();
  libis_func_init_radius_and_center(r,g,n,a);
  for(j=1; j<=n; j++){
    theta=(2.0*M_PI*(j-1))/n+3.0/(2.0*n);                      // (2π(j-1))/n + 3/2n;
    libis_rset_d(b,theta);
    libis_cset_polar(c,r,b);                                         //rexp(i*theta)
    libis_cadd_cc(z[j-1],g,c);
  }
  r=libis_rmfree(r);
  b=libis_rmfree(b);
  g=libis_cmfree(g);
  c=libis_cmfree(c);
}

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Perform one Weierstrass step. Return 1 if all input residuals are below the tolerance.
 @param[in] n Positive polynomial degree.
 @param[out] z1 One update from z0. The return value tests residuals before the update.
 @param[in] z0 Distinct starting approximations in storage separate from z1.
 @param[in] a Monic polynomial coefficients in descending degree order, omitting the leading one.
 @return 1 if the residual test passes, 0 otherwise.
 @details Numeric steps use the underlying scalar precision and rounding.
 @code{.c}
 int result = libis_func_weierstrass_step(n, z1, z0, a);
 @endcode
 @see libis_rallocate(), libis_rmepsilon(), libis_get_default_prec(), libis_callocate(), libis_cvec_allocate()
 @else
 @brief ワイエルシュトラス法を 1 回実行し、更新前の全残差が許容値未満なら 1 を返す。
 @param[in] n 多項式の正の次数。
 @param[out] z1 旧近似 z0 から1回更新した値。戻り値は更新前の残差判定。
 @param[in] z0 z1 と別領域に格納した互いに異なる近似値。
 @param[in] a 最高次の 1 を除いたモニック多項式の降べき順の係数列。
 @return 残差判定を満たせば 1、それ以外は 0。
 @details 数値処理の精度と丸めは下位のスカラー演算に従う。
 @code{.c}
 int result = libis_func_weierstrass_step(n, z1, z0, a);
 @endcode
 @see libis_rallocate(), libis_rmepsilon(), libis_get_default_prec(), libis_callocate(), libis_cvec_allocate()
 @endif
 */
int libis_func_weierstrass_step(int n, cmulti **z1, cmulti **z0, cmulti **a)
{
  int i,j,k=0;
  double N;
  rmulti *d=NULL,*eps=NULL;
  cmulti *b=NULL,**c=NULL;
  d=libis_rallocate();
  eps=libis_rmepsilon(libis_get_default_prec()/2);
  b=libis_callocate();
  c=libis_cvec_allocate(n);
  libis_cvec_set_ones(n,c);
  N=(double)(n);
  for(i=0; i<n; i++){                   // f(z)
    libis_cpow_cd(z1[i],z0[i],N);               //z^n
    libis_cadd_cc(z1[i],z1[i],a[n-1]);             //z^n+a_n
    for(j=1; j<n; j++){
      libis_cpow_cd(b,z0[i],N-(double)(j));     //a*z^n-1
      libis_cmul_cc(b,b,a[j-1]);
      libis_cadd_cc(z1[i],z1[i],b);
    }
  }
  for(i=0; i<n; i++){                   //終了条件 |f(z)|<eps
    libis_rabs_c(d,z1[i]);
    k=libis_lt_rr(d,eps);                       //d<eps
    if(k==0){ break; }
  }
  for(i=0; i<n-1; i++){                 //(z[i]-z[j])*...
    for(j=i+1; j<n; j++){
      libis_csub_cc(b,z0[i],z0[j]);
      libis_cmul_cc(c[i],c[i],b);
      libis_cneg_c(b,b);
      libis_cmul_cc(c[j],c[j],b);
    }
  }
  libis_cvec_div_cvec_cvec(n,z1,z1,c);
  libis_cvec_mul_cvec_dscalar(n,z1,z1,-1.0);             //-f()/a_0()
  libis_cvec_add_cvec_cvec(n,z1,z1,z0);                 //z-f()/a_0()
  d=libis_rmfree(d);
  eps=libis_rmfree(eps);
  b=libis_cmfree(b);
  c=libis_cvec_free(n,c);
  return k;
}

/////////////////////////////////////////////////////////////////////////////////


//EOF
