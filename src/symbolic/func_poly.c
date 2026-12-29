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

#define FR(F) func_retain(F)

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: degree.
 @param[in] f Expression node f.
 @return Result of type int.
 @details No explicit precision or rounding argument.
 @code{.c}
 int result = func_degree(f);
 @endcode
 @see func_is_var(), func_is_mono_not_num(), func_is_poly(), func_is_poly_list()
 @else
 @brief 数式処理の次数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 明示的な精度・丸め引数なし。
 @code{.c}
 int result = func_degree(f);
 @endcode
 @see func_is_var(), func_is_mono_not_num(), func_is_poly(), func_is_poly_list()
 @endif
 */
int func_degree(func_t *f)
{
  if(f==NULL)                     { return 0; }
  else if(func_is_var(f))         { return func_var_degree(f); }
  else if(func_is_mono_not_num(f)){ return func_mono_degree(f); }
  else if(func_is_poly(f))        { return func_poly_degree_max(f); }
  else if(func_is_poly_list(f))   { return func_list_degree_max(f); }
  else                            { return 0; }
}

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for poly.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `0`, `1`.
 @code{.c}
 int result = func_is_poly(f);
 @endcode
 @see func_is_mono_not_num(), func_is_number(), func_is_add(), func_power(), func_asize()
 @else
 @brief 多項式かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `0`, `1`。
 @code{.c}
 int result = func_is_poly(f);
 @endcode
 @see func_is_mono_not_num(), func_is_number(), func_is_add(), func_power(), func_asize()
 @endif
 */
int func_is_poly(func_t *f)                                     //多項式であるか
{
  int i;
  if(f==NULL) return 0;
  if(func_is_mono_not_num(f)) return 1;
  if(func_is_number(f)) return 1;
  if(func_is_add(f) && func_power(f)==1){
    for(i=0; i<func_asize(f); i++){
      if(!func_is_mono_not_num(f->a[i]) && !func_is_number(f->a[i])) return 0;
    }
    return 1;
  }
  return 0;
}

/**
 @if en
 @brief Test for poly list.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `0`, `1`.
 @code{.c}
 int result = func_is_poly_list(f);
 @endcode
 @see func_is_list(), func_asize(), func_is_poly()
 @else
 @brief 多項式・リストかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `0`, `1`。
 @code{.c}
 int result = func_is_poly_list(f);
 @endcode
 @see func_is_list(), func_asize(), func_is_poly()
 @endif
 */
int func_is_poly_list(func_t *f)                                 //listかつ多項式であるか
{
  int i;
  if(f==NULL) return 0;
  if(!func_is_list(f)) return 0;
  for(i=0;i<func_asize(f);i++){
    if(!func_is_poly(f->a[i])) return 0;
  }
  return 1;
}

/////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: poly get lt.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @details Return expressions include `NULL`, `f->a[0]`, `f`.
 @code{.c}
 func_t * result = func_poly_get_lt(f);
 @endcode
 @see func_is_poly(), func_is_add(), func_power(), func_asize()
 @else
 @brief 数式処理の多項式・取得・先頭項。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 戻り式の例は `NULL`, `f->a[0]`, `f`。
 @code{.c}
 func_t * result = func_poly_get_lt(f);
 @endcode
 @see func_is_poly(), func_is_add(), func_power(), func_asize()
 @endif
 */
func_t *func_poly_get_lt(func_t *f)
{
  if     (!func_is_poly(f))                                   { return NULL; }
  else if(func_is_add(f) && func_power(f)==1 && func_asize(f)>0){ return f->a[0]; }
  return f;
}

/**
 @if en
 @brief Symbolic expressions: poly get lc.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @details Return expressions include `func_mono_get_coeff(func_poly_get_lt(f))`.
 @code{.c}
 func_t * result = func_poly_get_lc(f);
 @endcode
 @see func_poly_get_lt()
 @else
 @brief 数式処理の多項式・取得・先頭係数。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 戻り式の例は `func_mono_get_coeff(func_poly_get_lt(f))`。
 @code{.c}
 func_t * result = func_poly_get_lc(f);
 @endcode
 @see func_poly_get_lt()
 @endif
 */
func_t *func_poly_get_lc(func_t *f)
{
  return func_mono_get_coeff(func_poly_get_lt(f));
}

/**
 @if en
 @brief Symbolic expressions: poly get lm.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @details Return expressions include `func_mono_get_var(func_poly_get_lt(f))`.
 @code{.c}
 func_t * result = func_poly_get_lm(f);
 @endcode
 @see func_poly_get_lt()
 @else
 @brief 数式処理の多項式・取得・先頭単項式。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 戻り式の例は `func_mono_get_var(func_poly_get_lt(f))`。
 @code{.c}
 func_t * result = func_poly_get_lm(f);
 @endcode
 @see func_poly_get_lt()
 @endif
 */
func_t *func_poly_get_lm(func_t *f)
{
  return func_mono_get_var(func_poly_get_lt(f));
}

/////////////////////////////////////////////////////////////////////

//n次の項をget x^n
/**
 @if en
 @brief Symbolic expressions: poly get mono ntarm.
 @param[in] f Expression node f.
 @param[in] n Integer count, index or exponent for this operation.
 @return Borrowed node. Retain it before releasing its owner.
 @details Return expressions include `f`, `NULL`, `f->a[i]`.
 @code{.c}
 func_t * result = func_poly_get_mono_ntarm(f, n);
 @endcode
 @see func_is_mono(), func_mono_degree(), func_is_poly(), func_asize()
 @else
 @brief 数式処理の多項式・取得・単項式・指定項。
 @param[in] f 式ノード f。
 @param[in] n 処理対象の個数、添字または指数。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 戻り式の例は `f`, `NULL`, `f->a[i]`。
 @code{.c}
 func_t * result = func_poly_get_mono_ntarm(f, n);
 @endcode
 @see func_is_mono(), func_mono_degree(), func_is_poly(), func_asize()
 @endif
 */
func_t *func_poly_get_mono_ntarm(func_t *f,int n)
{ 
  int i,j;
  if(func_is_mono(f)){
    j=func_mono_degree(f);
    if(n==j){ return f; }else{ return NULL; }
  }
  else if(func_is_poly(f)){
    for(i=0; i<func_asize(f); i++){
      j=func_mono_degree(f->a[i]);
      if(n==j){ return f->a[i]; }
    }
  }
  return NULL;
}

/**
 @if en
 @brief Symbolic expressions: poly clone coeff ntarm.
 @param[in] f Expression node f.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `NULL`, `func_zero()`, `func_clone(FR(a))`, `func_one()`.
 @code{.c}
 func_t * result = func_poly_clone_coeff_ntarm(f, n);
 @endcode
 @see func_is_poly(), func_poly_get_mono_ntarm(), func_is_number(), func_mono_get_coeff()
 @else
 @brief 数式処理の多項式・複製・係数・指定項。
 @param[in] f 式ノード f。
 @param[in] n 処理対象の個数、添字または指数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `NULL`, `func_zero()`, `func_clone(FR(a))`, `func_one()`。
 @code{.c}
 func_t * result = func_poly_clone_coeff_ntarm(f, n);
 @endcode
 @see func_is_poly(), func_poly_get_mono_ntarm(), func_is_number(), func_mono_get_coeff()
 @endif
 */
func_t *func_poly_clone_coeff_ntarm(func_t *f,int n)
{
  func_t *a;
  if(!func_is_poly(f)){ return NULL; }
  a=func_poly_get_mono_ntarm(f,n);
  if(a==NULL){ return func_zero(); }
  if(func_is_number(a)){ return func_clone(FR(a)); }
  a=func_mono_get_coeff(a);
  if(a==NULL){ return func_one(); }
  return func_clone(FR(a));
}

/////////////////////////////////////////////////////////////////////

//変数の個数を数える
/**
 @if en
 @brief Symbolic expressions: poly n var.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `func_mono_n_var(f)`, `-1`, `count`.
 @code{.c}
 int result = func_poly_n_var(f);
 @endcode
 @see func_is_mono(), func_is_poly(), func_asize(), func_mono_n_var(), func_mono_get_var()
 @else
 @brief 数式処理の多項式・整数指数・変数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `func_mono_n_var(f)`, `-1`, `count`。
 @code{.c}
 int result = func_poly_n_var(f);
 @endcode
 @see func_is_mono(), func_is_poly(), func_asize(), func_mono_n_var(), func_mono_get_var()
 @endif
 */
int func_poly_n_var(func_t *f)
{
  int i,j,k,a,b,count=0;
  func_t *g=NULL,*h=NULL;
  if(func_is_mono(f)) return func_mono_n_var(f);
  if(!func_is_poly(f)) return -1;
  for(i=0;i<func_asize(f);i++){
    a=func_mono_n_var(f->a[i]);
    count=count+a;
  }
  for(i=0;i<func_asize(f)-1;i++){
    g=func_mono_get_var(f->a[i]);
    h=func_mono_get_var(f->a[i+1]);
    if(g!=NULL && h!=NULL){
      for(j=0;j<func_var_size(g); j++){
	a=g->p.var->num[j];
	for(k=0;k<func_var_size(h); k++){
	  b=h->p.var->num[k];
	  if(a==b) count=count-1;
	}
      }
    }
    g=NULL;
    h=NULL;
  }
  g=func_del(g);
  h=func_del(h);    
  return count;
}

//第n関数が存在するか
/**
 @if en
 @brief Symbolic expressions: poly exist varn.
 @param[in] f Expression node f.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result of type int.
 @details Return expressions include `func_mono_exist_varn(f,n)`, `0`, `1`.
 @code{.c}
 int result = func_poly_exist_varn(f, n);
 @endcode
 @see func_is_mono(), func_is_poly(), func_asize(), func_mono_exist_varn()
 @else
 @brief 数式処理の多項式・存在・変数番号。
 @param[in] f 式ノード f。
 @param[in] n 処理対象の個数、添字または指数。
 @return int 型の結果。
 @details 戻り式の例は `func_mono_exist_varn(f,n)`, `0`, `1`。
 @code{.c}
 int result = func_poly_exist_varn(f, n);
 @endcode
 @see func_is_mono(), func_is_poly(), func_asize(), func_mono_exist_varn()
 @endif
 */
int func_poly_exist_varn(func_t *f, int n)
{
  int i;
  if(func_is_mono(f)) return func_mono_exist_varn(f,n);
  if(!func_is_poly(f)) return 0;
  for(i=0; i<func_asize(f); i++){
    if(func_mono_exist_varn(f->a[i],n)){ return 1; }
  }
  return 0;
}

//////////////////////////////////////////////////////////////////////////

//１変数多項式の判定 文字番号出力
/**
 @if en
 @brief Symbolic expressions: poly var1n.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `-1`, `func_mono_var1n(f)`, `a`.
 @code{.c}
 int result = func_poly_var1n(f);
 @endcode
 @see func_is_number(), func_is_mono_not_num(), func_is_poly(), func_is_add(), func_power()
 @else
 @brief 数式処理の多項式・単一変数番号。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `-1`, `func_mono_var1n(f)`, `a`。
 @code{.c}
 int result = func_poly_var1n(f);
 @endcode
 @see func_is_number(), func_is_mono_not_num(), func_is_poly(), func_is_add(), func_power()
 @endif
 */
int func_poly_var1n(func_t *f)
{
  int i,a,b;
  if     (func_is_number(f))             { return -1; }
  else if(func_is_mono_not_num(f))       { return func_mono_var1n(f); }
  else if(!func_is_poly(f))              { return -1; }
  else if(!(func_is_add(f) && func_power(f)==1)){ return -1; }
  a=func_mono_var1n(f->a[0]);
  for(i=1; i<func_asize(f); i++){
    b=func_mono_var1n(f->a[i]);
    if(!func_is_number(f->a[i]) && a!=b) return -1;
  }
  return a;
}

//////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: poly lm lcm.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `lcm`.
 @code{.c}
 func_t * result = func_poly_lm_lcm(f, g);
 @endcode
 @see func_is_poly(), func_poly_get_lm(), func_var_lcm(), func_one(), func_del()
 @else
 @brief 数式処理の多項式・先頭単項式・最小公倍数。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `lcm`。
 @code{.c}
 func_t * result = func_poly_lm_lcm(f, g);
 @endcode
 @see func_is_poly(), func_poly_get_lm(), func_var_lcm(), func_one(), func_del()
 @endif
 */
func_t *func_poly_lm_lcm(func_t *f, func_t *g)
{
  func_t *lcm=NULL,*f_lm=NULL,*g_lm=NULL;
  if(func_is_poly(f) && func_is_poly(g)){
    f_lm=func_poly_get_lm(f);
    g_lm=func_poly_get_lm(g);
    if     (f_lm!=NULL && g_lm!=NULL) { lcm=func_var_lcm(FR(f_lm),FR(g_lm)); }
    else if(f_lm==NULL && g_lm!=NULL) { lcm=FR(g_lm); }
    else if(f_lm!=NULL && g_lm==NULL) { lcm=FR(f_lm); }
    else                              { lcm=func_one(); }
  }
  f_lm=NULL;
  g_lm=NULL;
  f=func_del(f);
  g=func_del(g);
  return lcm;
}

////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: poly can div.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Return expressions include `func_mono_can_div(func_poly_get_lt(f),func_poly_get_lt(g))`.
 @code{.c}
 int result = func_poly_can_div(f, g);
 @endcode
 @see func_poly_get_lt()
 @else
 @brief 数式処理の多項式・可否・商。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 戻り式の例は `func_mono_can_div(func_poly_get_lt(f),func_poly_get_lt(g))`。
 @code{.c}
 int result = func_poly_can_div(f, g);
 @endcode
 @see func_poly_get_lt()
 @endif
 */
int func_poly_can_div(func_t *f, func_t *g)
{
  return func_mono_can_div(func_poly_get_lt(f),func_poly_get_lt(g));
}

////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: poly degree max.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `0`, `func_mono_degree(f)`, `a`.
 @code{.c}
 int result = func_poly_degree_max(f);
 @endcode
 @see func_is_number(), func_is_mono_not_num(), func_is_poly(), func_mono_degree(), func_asize()
 @else
 @brief 数式処理の多項式・次数・最大。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `0`, `func_mono_degree(f)`, `a`。
 @code{.c}
 int result = func_poly_degree_max(f);
 @endcode
 @see func_is_number(), func_is_mono_not_num(), func_is_poly(), func_mono_degree(), func_asize()
 @endif
 */
int func_poly_degree_max(func_t *f)
{
  int a,b,i;
  if(func_is_number(f)) return 0;
  if(func_is_mono_not_num(f)) return func_mono_degree(f);
  if(func_is_poly(f)){
    a=func_mono_degree(f->a[0]);
    for(i=1; i<func_asize(f); i++){
      b=func_mono_degree(f->a[i]);
      if(a<b) a=b;
    }
    return a;
  }
  return 0;
}

////////////////////////////////////////////////////////

//h={q,r}
/**
 @if en
 @brief Return a two-element list with quotient first and remainder second.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `h`.
 @code{.c}
 func_t * result = func_poly_div_r_and_q(f, g);
 @endcode
 @see func_list(), func_poly_div_q(), func_poly_div_r(), func_del()
 @else
 @brief 商、余りの順で2要素のリストを返す。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `h`。
 @code{.c}
 func_t * result = func_poly_div_r_and_q(f, g);
 @endcode
 @see func_list(), func_poly_div_q(), func_poly_div_r(), func_del()
 @endif
 */
func_t *func_poly_div_r_and_q(func_t *f, func_t *g)
{
  func_t *h=NULL;
  h=func_list(2);
  h->a[0]=func_poly_div_q(FR(f),FR(g));
  h->a[1]=func_poly_div_r(FR(f),FR(g));
  f=func_del(f);
  g=func_del(g);
  return h;
}

// q=f/g, where f=g*q+r
/**
 @if en
 @brief Symbolic expressions: poly div q.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `q`.
 @code{.c}
 func_t * result = func_poly_div_q(f, g);
 @endcode
 @see func_is_poly(), func_bigint_int(), func_zero(), func_poly_can_div(), func_div()
 @else
 @brief 数式処理の多項式・商・商。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `q`。
 @code{.c}
 func_t * result = func_poly_div_q(f, g);
 @endcode
 @see func_is_poly(), func_bigint_int(), func_zero(), func_poly_can_div(), func_div()
 @endif
 */
func_t *func_poly_div_q(func_t *f, func_t *g)
{
  func_t *r=NULL,*neg=NULL,*q=NULL,*a;
  if(func_is_poly(f) && func_is_poly(g)){
    neg=func_bigint_int(-1,1);
    r=FR(f);                                    // r=f
    q=func_zero();
    while(func_is_poly(r) && func_poly_can_div(r,g)) {
      a=func_div(FR(func_poly_get_lt(r)),
		 FR(func_poly_get_lt(g))); // a=LT(r)/LT(g)
      q=func_add(q,FR(a));                      // q+=LT(r)/LT(g)
      a=func_mul(FR(neg),a);                    // a=(-1)*LT(r)/LT(g)
      a=func_expand(func_mul(a,FR(g)));         // a=((-1)*LT(r)/LT(g))*g
      r=func_add(r,a);                          // r-=(LT(r)/LT(g))*g
    }
  }
  f=func_del(f);
  g=func_del(g);
  neg=func_del(neg);
  r=func_del(r);
  return q;
}

// r=mod(f,g), where f=g*q+r
/**
 @if en
 @brief Symbolic expressions: poly div r.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `r`.
 @code{.c}
 func_t * result = func_poly_div_r(f, g);
 @endcode
 @see func_is_poly(), func_bigint_int(), func_poly_can_div(), func_div(), func_poly_get_lt()
 @else
 @brief 数式処理の多項式・商・余り。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `r`。
 @code{.c}
 func_t * result = func_poly_div_r(f, g);
 @endcode
 @see func_is_poly(), func_bigint_int(), func_poly_can_div(), func_div(), func_poly_get_lt()
 @endif
 */
func_t *func_poly_div_r(func_t *f, func_t *g)
{
  func_t *r=NULL,*neg=NULL,*a;
  if(func_is_poly(f) && func_is_poly(g)){
    neg=func_bigint_int(-1,1);
    r=FR(f);                                    // r=f
    while(func_is_poly(r) && func_poly_can_div(r,g)) {
      a=func_div(FR(func_poly_get_lt(r)),
		 FR(func_poly_get_lt(g))); // a=LT(r)/LT(g)
      a=func_mul(FR(neg),a);                    // a=(-1)*LT(r)/LT(g)
      a=func_expand(func_mul(a,FR(g)));         // a=((-1)*LT(r)/LT(g))*g
      r=func_add(r,a);                                   // r-=(LT(r)/LT(g))*g
    }
  }
  f=func_del(f);
  g=func_del(g);
  neg=func_del(neg);
  return r;
}

//////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: poly rm lt.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_poly_rm_lt(f);
 @endcode
 @see func_is_poly(), func_is_add(), func_power(), func_asize(), func_clone()
 @else
 @brief 数式処理の多項式・除去・先頭項。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_poly_rm_lt(f);
 @endcode
 @see func_is_poly(), func_is_add(), func_power(), func_asize(), func_clone()
 @endif
 */
func_t *func_poly_rm_lt(func_t *f)
{
  func_t *g=NULL;
  if(func_is_poly(f)){
    if(func_is_add(f) && func_power(f)==1 && func_asize(f)>=2){
      g=func_clone(FR(f));
      g->a[0]=func_del(g->a[0]);
      g=func_add_eval(g);
    }else{
      g=func_zero();
    }
  }
  f=func_del(f);
  return g;
}

////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: poly list div r.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `r`.
 @code{.c}
 func_t * result = func_poly_list_div_r(f, g);
 @endcode
 @see func_is_poly(), func_is_poly_list(), func_bigint_int(), func_clone(), func_zero()
 @else
 @brief 数式処理の多項式・リスト・商・余り。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `r`。
 @code{.c}
 func_t * result = func_poly_list_div_r(f, g);
 @endcode
 @see func_is_poly(), func_is_poly_list(), func_bigint_int(), func_clone(), func_zero()
 @endif
 */
func_t *func_poly_list_div_r(func_t *f, func_t *g)
{
  int i,flag;
  func_t *p=NULL,*r=NULL,*neg=NULL,*a=NULL;
  if(!(func_is_poly(f) && func_is_poly_list(g))){ FUNC_ERROR_ARG2("func_poly_list_div_r",f,g); }
  neg=func_bigint_int(-1,1);
  p=func_clone(FR(f));
  r=func_zero();
  while(!func_is_zero(p)){
    i=0;
    flag=0;
    while(i<func_asize(g) && flag==0){
      if(func_poly_can_div(p,g->a[i])){
	a=func_div(FR(func_poly_get_lt(p)),FR(func_poly_get_lt(g->a[i])));  // a:=LT(p)/LT(g[i])
	a=func_mul(FR(neg),a);                                                    // a:=-LT(p)/LT(g[i])
	a=func_expand(func_mul(a,func_poly_rm_lt(FR(g->a[i]))));            // a:=expand((-LT(p)/LT(g[i]))*(g[i]-LT(g[i])))
	p=func_poly_rm_lt(p);                                                     // p:=p-LT(p)
	p=func_add(p,FR(a));                                                      // p:=(p-LT(p))-(LT(p)/LT(g[i]))*(g[i]-LT(g[i])))=p-(LT(p)/LT(g[i]))*g[i]
	a=func_del(a);
	flag=1;
      }else{
	i=i+1;
      }
    }
    if(flag==0){
      r=func_add(r,FR(func_poly_get_lt(p)));
      p=func_poly_rm_lt(p);
    }
  }
  p=func_del(p);
  f=func_del(f);
  g=func_del(g);
  neg=func_del(neg);
  a=func_del(a);
  return r;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: poly monic.
 @param[in] f Expression node f.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Invalid arguments enter the expression error handler. Return expressions include `f`, `func_expand(func_mul(func_inv(FR(a)),f))`.
 @code{.c}
 func_t * result = func_poly_monic(f);
 @endcode
 @see func_is_poly(), func_poly_get_lc(), func_is_one(), func_mul(), func_inv()
 @else
 @brief 数式処理の多項式・モニック化。
 @param[in] f 式ノード f。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`, `func_expand(func_mul(func_inv(FR(a)),f))`。
 @code{.c}
 func_t * result = func_poly_monic(f);
 @endcode
 @see func_is_poly(), func_poly_get_lc(), func_is_one(), func_mul(), func_inv()
 @endif
 */
func_t *func_poly_monic(func_t *f)
{
  func_t *a=NULL;
  if(!(func_is_poly(f))){ FUNC_ERROR_ARG1("func_poly_monic",f); }
  a=func_poly_get_lc(f);
  if(a==NULL || func_is_one(a)){ return f; }  
  return func_expand(func_mul(func_inv(FR(a)),f));
}

/**
 @if en
 @brief Symbolic expressions: poly list monic.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `g`.
 @code{.c}
 func_t * result = func_poly_list_monic(f);
 @endcode
 @see func_is_poly_list(), func_clone(), func_asize(), func_aset(), func_poly_monic()
 @else
 @brief 数式処理の多項式・リスト・モニック化。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_poly_list_monic(f);
 @endcode
 @see func_is_poly_list(), func_clone(), func_asize(), func_aset(), func_poly_monic()
 @endif
 */
func_t *func_poly_list_monic(func_t *f)
{
  int i;
  func_t *g=NULL;
  if(!(func_is_poly_list(f))){ FUNC_ERROR_ARG1("func_poly_list_monic",f); }
  g=func_clone(FR(f));
  for(i=0; i<func_asize(g); i++){
    func_aset(g,i,func_poly_monic(FR(g->a[i])));
  }
  f=func_del(f);
  return g;
}



//EOF
