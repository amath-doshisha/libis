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

#define FR(F) libis_func_retain(F)

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Return the degree of an expression or the maximum degree in a polynomial list.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Returns zero for NULL or unrecognized expressions.
 @code{.c}
 int result = libis_func_degree(f);
 @endcode
 @see libis_func_is_var(), libis_func_is_mono_not_num(), libis_func_is_poly(), libis_func_is_poly_list()
 @else
 @brief 式の次数を返す。多項式リストでは次数の最大値を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details NULL または対象外の式では 0 を返す。
 @code{.c}
 int result = libis_func_degree(f);
 @endcode
 @see libis_func_is_var(), libis_func_is_mono_not_num(), libis_func_is_poly(), libis_func_is_poly_list()
 @endif
 */
int libis_func_degree(func_t *f)
{
  if(f==NULL)                     { return 0; }
  else if(libis_func_is_var(f))         { return libis_func_var_degree(f); }
  else if(libis_func_is_mono_not_num(f)){ return libis_func_mono_degree(f); }
  else if(libis_func_is_poly(f))        { return libis_func_poly_degree_max(f); }
  else if(libis_func_is_poly_list(f))   { return libis_func_list_degree_max(f); }
  else                            { return 0; }
}

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for a monomial or an unpowered sum of monomials.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_poly(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_is_number(), libis_func_is_add(), libis_func_power(), libis_func_asize()
 @else
 @brief 単項式または指数 1 の単項式の和かどうかを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_poly(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_is_number(), libis_func_is_add(), libis_func_power(), libis_func_asize()
 @endif
 */
int libis_func_is_poly(func_t *f)                                     //多項式であるか
{
  int i;
  if(f==NULL) return 0;
  if(libis_func_is_mono_not_num(f)) return 1;
  if(libis_func_is_number(f)) return 1;
  if(libis_func_is_add(f) && libis_func_power(f)==1){
    for(i=0; i<libis_func_asize(f); i++){
      if(!libis_func_is_mono_not_num(f->a[i]) && !libis_func_is_number(f->a[i])) return 0;
    }
    return 1;
  }
  return 0;
}

/**
 @if en
 @brief Test whether f is a list consisting entirely of polynomials.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_poly_list(f);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_is_poly()
 @else
 @brief すべての要素が多項式であるリストかどうかを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_poly_list(f);
 @endcode
 @see libis_func_is_list(), libis_func_asize(), libis_func_is_poly()
 @endif
 */
int libis_func_is_poly_list(func_t *f)                                 //listかつ多項式であるか
{
  int i;
  if(f==NULL) return 0;
  if(!libis_func_is_list(f)) return 0;
  for(i=0;i<libis_func_asize(f);i++){
    if(!libis_func_is_poly(f->a[i])) return 0;
  }
  return 1;
}

/////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Borrow the leading term of f.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @code{.c}
 func_t * result = libis_func_poly_get_lt(f);
 @endcode
 @see libis_func_is_poly(), libis_func_is_add(), libis_func_power(), libis_func_asize()
 @else
 @brief f の先頭項を借用する。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に libis_func_retain() する。
 @code{.c}
 func_t * result = libis_func_poly_get_lt(f);
 @endcode
 @see libis_func_is_poly(), libis_func_is_add(), libis_func_power(), libis_func_asize()
 @endif
 */
func_t *libis_func_poly_get_lt(func_t *f)
{
  if     (!libis_func_is_poly(f))                                   { return NULL; }
  else if(libis_func_is_add(f) && libis_func_power(f)==1 && libis_func_asize(f)>0){ return f->a[0]; }
  return f;
}

/**
 @if en
 @brief Borrow the explicit coefficient of a nonconstant leading term. Return NULL for constants and implicit coefficients.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @code{.c}
 func_t * result = libis_func_poly_get_lc(f);
 @endcode
 @see libis_func_poly_get_lt()
 @else
 @brief 非定数の先頭項の明示係数を借用する。定数や係数が省略された場合は NULL を返す。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に libis_func_retain() する。
 @code{.c}
 func_t * result = libis_func_poly_get_lc(f);
 @endcode
 @see libis_func_poly_get_lt()
 @endif
 */
func_t *libis_func_poly_get_lc(func_t *f)
{
  return libis_func_mono_get_coeff(libis_func_poly_get_lt(f));
}

/**
 @if en
 @brief Borrow the variable part of the leading term, or NULL if absent.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @code{.c}
 func_t * result = libis_func_poly_get_lm(f);
 @endcode
 @see libis_func_poly_get_lt()
 @else
 @brief 先頭項の変数部分を借用する。存在しない場合は NULL を返す。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に libis_func_retain() する。
 @code{.c}
 func_t * result = libis_func_poly_get_lm(f);
 @endcode
 @see libis_func_poly_get_lt()
 @endif
 */
func_t *libis_func_poly_get_lm(func_t *f)
{
  return libis_func_mono_get_var(libis_func_poly_get_lt(f));
}

/////////////////////////////////////////////////////////////////////

//n次の項をget x^n
/**
 @if en
 @brief Find the first term of total degree n.
 @param[in] f Expression node f.
 @param[in] n Total degree to match.
 @return Borrowed monomial or NULL if absent.
 @code{.c}
 func_t * result = libis_func_poly_get_mono_degree_n(f, n);
 @endcode
 @see libis_func_is_mono(), libis_func_mono_degree(), libis_func_is_poly(), libis_func_asize()
 @else
 @brief 全次数が n の最初の項を探す。
 @param[in] f 式ノード f。
 @param[in] n 検索する全次数。
 @return 借用した単項式。該当しなければ NULL。
 @code{.c}
 func_t * result = libis_func_poly_get_mono_degree_n(f, n);
 @endcode
 @see libis_func_is_mono(), libis_func_mono_degree(), libis_func_is_poly(), libis_func_asize()
 @endif
 */
func_t *libis_func_poly_get_mono_degree_n(func_t *f,int n)
{ 
  int i,j;
  if(libis_func_is_mono(f)){
    j=libis_func_mono_degree(f);
    if(n==j){ return f; }else{ return NULL; }
  }
  else if(libis_func_is_poly(f)){
    for(i=0; i<libis_func_asize(f); i++){
      j=libis_func_mono_degree(f->a[i]);
      if(n==j){ return f->a[i]; }
    }
  }
  return NULL;
}

/**
 @if en
 @brief Clone the coefficient of the first term of total degree n. A missing term gives zero and an implicit coefficient gives one.
 @param[in] f Expression node f.
 @param[in] n Total degree to match.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_poly_clone_coeff_degree_n(f, n);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_get_mono_degree_n(), libis_func_is_number(), libis_func_mono_get_coeff()
 @else
 @brief 全次数が n の最初の項の係数を複製する。該当項がなければ零、係数省略時は一。
 @param[in] f 式ノード f。
 @param[in] n 検索する全次数。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_poly_clone_coeff_degree_n(f, n);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_get_mono_degree_n(), libis_func_is_number(), libis_func_mono_get_coeff()
 @endif
 */
func_t *libis_func_poly_clone_coeff_degree_n(func_t *f,int n)
{
  func_t *a;
  if(!libis_func_is_poly(f)){ return NULL; }
  a=libis_func_poly_get_mono_degree_n(f,n);
  if(a==NULL){ return libis_func_zero(); }
  if(libis_func_is_number(a)){ return libis_func_clone(FR(a)); }
  a=libis_func_mono_get_coeff(a);
  if(a==NULL){ return libis_func_one(); }
  return libis_func_clone(FR(a));
}

/////////////////////////////////////////////////////////////////////

//変数の個数を数える
/**
 @if en
 @brief Count distinct polynomial variables, or return -1 for a non-polynomial.
 @param[in] f Expression node f.
 @return Result of type int.
 @code{.c}
 int result = libis_func_poly_n_var(f);
 @endcode
 @see libis_func_is_mono(), libis_func_is_poly(), libis_func_asize(), libis_func_mono_n_var(), libis_func_mono_get_var()
 @else
 @brief 多項式に現れる異なる変数の個数を返す。多項式以外では -1。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_poly_n_var(f);
 @endcode
 @see libis_func_is_mono(), libis_func_is_poly(), libis_func_asize(), libis_func_mono_n_var(), libis_func_mono_get_var()
 @endif
 */
int libis_func_poly_n_var(func_t *f)
{
  int i,j,k,count=0;
  if(libis_func_is_mono(f)) return libis_func_mono_n_var(f);
  if(!libis_func_is_poly(f)) return -1;
  for(i=0; i<libis_func_asize(f); i++){
    func_t *v=libis_func_mono_get_var(f->a[i]);
    if(v==NULL) continue;
    for(j=0; j<libis_func_var_size(v); j++){
      int n=v->p.var->num[j];
      for(k=0; k<i; k++){
        if(libis_func_mono_exist_varn(f->a[k],n)) break;
      }
      if(k==i) count++;
    }
  }
  return count;
}

//第n関数が存在するか
/**
 @if en
 @brief Test whether variable n occurs in the polynomial.
 @param[in] f Expression node f.
 @param[in] n Variable index.
 @return Result of type int.
 @code{.c}
 int result = libis_func_poly_exist_varn(f, n);
 @endcode
 @see libis_func_is_mono(), libis_func_is_poly(), libis_func_asize(), libis_func_mono_exist_varn()
 @else
 @brief 多項式に変数番号 n が現れるかを判定する。
 @param[in] f 式ノード f。
 @param[in] n 変数番号。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_poly_exist_varn(f, n);
 @endcode
 @see libis_func_is_mono(), libis_func_is_poly(), libis_func_asize(), libis_func_mono_exist_varn()
 @endif
 */
int libis_func_poly_exist_varn(func_t *f, int n)
{
  int i;
  if(libis_func_is_mono(f)) return libis_func_mono_exist_varn(f,n);
  if(!libis_func_is_poly(f)) return 0;
  for(i=0; i<libis_func_asize(f); i++){
    if(libis_func_mono_exist_varn(f->a[i],n)){ return 1; }
  }
  return 0;
}

//////////////////////////////////////////////////////////////////////////

//１変数多項式の判定 文字番号出力
/**
 @if en
 @brief Return the sole variable index, or -1 if there is no unique variable.
 @param[in] f Expression node f.
 @return Result of type int.
 @code{.c}
 int result = libis_func_poly_var1n(f);
 @endcode
 @see libis_func_is_number(), libis_func_is_mono_not_num(), libis_func_is_poly(), libis_func_is_add(), libis_func_power()
 @else
 @brief 一変数多項式の変数番号を返す。変数が一意に定まらない場合は -1。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_poly_var1n(f);
 @endcode
 @see libis_func_is_number(), libis_func_is_mono_not_num(), libis_func_is_poly(), libis_func_is_add(), libis_func_power()
 @endif
 */
int libis_func_poly_var1n(func_t *f)
{
  int i,a=-1;
  if(libis_func_is_mono(f)) return libis_func_mono_var1n(f);
  if(!libis_func_is_poly(f)) return -1;
  for(i=0; i<libis_func_asize(f); i++){
    int b;
    if(libis_func_is_number(f->a[i])) continue;
    b=libis_func_mono_var1n(f->a[i]);
    if(b<0 || (a>=0 && a!=b)) return -1;
    a=b;
  }
  return a;
}

//////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Return the least common multiple of the two leading monomials.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_lm_lcm(f, g);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_get_lm(), libis_func_var_lcm(), libis_func_one(), libis_func_del()
 @else
 @brief 二つの先頭単項式の最小公倍数を返す。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_lm_lcm(f, g);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_get_lm(), libis_func_var_lcm(), libis_func_one(), libis_func_del()
 @endif
 */
func_t *libis_func_poly_lm_lcm(func_t *f, func_t *g)
{
  func_t *lcm=NULL,*f_lm=NULL,*g_lm=NULL;
  if(libis_func_is_poly(f) && libis_func_is_poly(g)){
    f_lm=libis_func_poly_get_lm(f);
    g_lm=libis_func_poly_get_lm(g);
    if     (f_lm!=NULL && g_lm!=NULL) { lcm=libis_func_var_lcm(FR(f_lm),FR(g_lm)); }
    else if(f_lm==NULL && g_lm!=NULL) { lcm=FR(g_lm); }
    else if(f_lm!=NULL && g_lm==NULL) { lcm=FR(f_lm); }
    else                              { lcm=libis_func_one(); }
  }
  f_lm=NULL;
  g_lm=NULL;
  f=libis_func_del(f);
  g=libis_func_del(g);
  return lcm;
}

////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test divisibility of the variable part of the leading term of f by that of g.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return 1 if both leading terms are nonzero and divisibility holds, 0 otherwise. A nonzero constant divisor is allowed.
 @code{.c}
 int result = libis_func_poly_can_div(f, g);
 @endcode
 @see libis_func_poly_get_lt()
 @else
 @brief f の先頭項の変数部分が g の先頭項の変数部分で割り切れるかを判定する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 両方の先頭項が非零かつ整除できれば 1、それ以外は 0。非零定数でも割れる。
 @code{.c}
 int result = libis_func_poly_can_div(f, g);
 @endcode
 @see libis_func_poly_get_lt()
 @endif
 */
int libis_func_poly_can_div(func_t *f, func_t *g)
{
  return libis_func_mono_can_div(libis_func_poly_get_lt(f),libis_func_poly_get_lt(g));
}

////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Return the maximum total degree of the terms.
 @param[in] f Expression node f.
 @return Result of type int.
 @code{.c}
 int result = libis_func_poly_degree_max(f);
 @endcode
 @see libis_func_is_number(), libis_func_is_mono_not_num(), libis_func_is_poly(), libis_func_mono_degree(), libis_func_asize()
 @else
 @brief 各項の全次数の最大値を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_poly_degree_max(f);
 @endcode
 @see libis_func_is_number(), libis_func_is_mono_not_num(), libis_func_is_poly(), libis_func_mono_degree(), libis_func_asize()
 @endif
 */
int libis_func_poly_degree_max(func_t *f)
{
  int a,b,i;
  if(libis_func_is_number(f)) return 0;
  if(libis_func_is_mono_not_num(f)) return libis_func_mono_degree(f);
  if(libis_func_is_poly(f) && libis_func_asize(f)>0){
    a=libis_func_mono_degree(f->a[0]);
    for(i=1; i<libis_func_asize(f); i++){
      b=libis_func_mono_degree(f->a[i]);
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
 @brief Compute the quotient q and remainder r of polynomial division.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer a reference to a nonzero polynomial divisor.
 @return Owned list [q, r], in that order. Release with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_div_q_and_r(f, g);
 @endcode
 @see libis_func_list(), libis_func_poly_div_q(), libis_func_poly_div_r(), libis_func_del()
 @else
 @brief 多項式除算の商 q と余り r を求める。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 非零の除数多項式の参照を一つ渡す。
 @return 商 q、余り r の順に格納したリスト。libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_div_q_and_r(f, g);
 @endcode
 @see libis_func_list(), libis_func_poly_div_q(), libis_func_poly_div_r(), libis_func_del()
 @endif
 */
func_t *libis_func_poly_div_q_and_r(func_t *f, func_t *g)
{
  func_t *h=NULL;
  h=libis_func_list(2);
  h->a[0]=libis_func_poly_div_q(FR(f),FR(g));
  h->a[1]=libis_func_poly_div_r(FR(f),FR(g));
  f=libis_func_del(f);
  g=libis_func_del(g);
  return h;
}

// q=f/g, where f=g*q+r
/**
 @if en
 @brief Return the quotient from successive leading-term divisions of f by g.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer a reference to a nonzero polynomial divisor.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_div_q(f, g);
 @endcode
 @see libis_func_is_poly(), libis_func_bigint_int(), libis_func_zero(), libis_func_poly_can_div(), libis_func_div()
 @else
 @brief f の先頭項を g の先頭項で順次割って得た商を返す。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 非零の除数多項式の参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_div_q(f, g);
 @endcode
 @see libis_func_is_poly(), libis_func_bigint_int(), libis_func_zero(), libis_func_poly_can_div(), libis_func_div()
 @endif
 */
func_t *libis_func_poly_div_q(func_t *f, func_t *g)
{
  func_t *r=NULL,*neg=NULL,*q=NULL,*a;
  if(libis_func_is_poly(f) && libis_func_is_number(g) && !libis_func_is_zero(g)){
    return libis_func_expand(libis_func_div(f,g));
  }
  if(libis_func_is_poly(f) && libis_func_is_poly(g)){
    neg=libis_func_bigint_int(-1,1);
    r=FR(f);                                    // r=f
    q=libis_func_zero();
    while(libis_func_is_poly(r) && libis_func_poly_can_div(r,g)) {
      a=libis_func_div(FR(libis_func_poly_get_lt(r)),
		 FR(libis_func_poly_get_lt(g))); // a=LT(r)/LT(g)
      q=libis_func_add(q,FR(a));                      // q+=LT(r)/LT(g)
      a=libis_func_mul(FR(neg),a);                    // a=(-1)*LT(r)/LT(g)
      a=libis_func_expand(libis_func_mul(a,FR(g)));         // a=((-1)*LT(r)/LT(g))*g
      r=libis_func_add(r,a);                          // r-=(LT(r)/LT(g))*g
    }
  }
  f=libis_func_del(f);
  g=libis_func_del(g);
  neg=libis_func_del(neg);
  r=libis_func_del(r);
  return q;
}

// r=mod(f,g), where f=g*q+r
/**
 @if en
 @brief Return the remainder when the leading term can no longer be divided by that of g.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer a reference to a nonzero polynomial divisor.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_div_r(f, g);
 @endcode
 @see libis_func_is_poly(), libis_func_bigint_int(), libis_func_poly_can_div(), libis_func_div(), libis_func_poly_get_lt()
 @else
 @brief g の先頭項でそれ以上割れなくなった時点の余りを返す。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 非零の除数多項式の参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_div_r(f, g);
 @endcode
 @see libis_func_is_poly(), libis_func_bigint_int(), libis_func_poly_can_div(), libis_func_div(), libis_func_poly_get_lt()
 @endif
 */
func_t *libis_func_poly_div_r(func_t *f, func_t *g)
{
  func_t *r=NULL,*neg=NULL,*a;
  if(libis_func_is_poly(f) && libis_func_is_number(g) && !libis_func_is_zero(g)){
    libis_func_del(f);
    libis_func_del(g);
    return libis_func_zero();
  }
  if(libis_func_is_poly(f) && libis_func_is_poly(g)){
    neg=libis_func_bigint_int(-1,1);
    r=FR(f);                                    // r=f
    while(libis_func_is_poly(r) && libis_func_poly_can_div(r,g)) {
      a=libis_func_div(FR(libis_func_poly_get_lt(r)),
		 FR(libis_func_poly_get_lt(g))); // a=LT(r)/LT(g)
      a=libis_func_mul(FR(neg),a);                    // a=(-1)*LT(r)/LT(g)
      a=libis_func_expand(libis_func_mul(a,FR(g)));         // a=((-1)*LT(r)/LT(g))*g
      r=libis_func_add(r,a);                                   // r-=(LT(r)/LT(g))*g
    }
  }
  f=libis_func_del(f);
  g=libis_func_del(g);
  neg=libis_func_del(neg);
  return r;
}

//////////////////////////////////////////////////////////////

/**
 @if en
 @brief Remove the leading term and return the remaining polynomial.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_poly_rm_lt(f);
 @endcode
 @see libis_func_is_poly(), libis_func_is_add(), libis_func_power(), libis_func_asize(), libis_func_clone()
 @else
 @brief 先頭項を除いた多項式を返す。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_poly_rm_lt(f);
 @endcode
 @see libis_func_is_poly(), libis_func_is_add(), libis_func_power(), libis_func_asize(), libis_func_clone()
 @endif
 */
func_t *libis_func_poly_rm_lt(func_t *f)
{
  func_t *g=NULL;
  if(libis_func_is_poly(f)){
    if(libis_func_is_add(f) && libis_func_power(f)==1 && libis_func_asize(f)>=2){
      g=libis_func_clone(FR(f));
      g->a[0]=libis_func_del(g->a[0]);
      g=libis_func_add_eval(g);
    }else{
      g=libis_func_zero();
    }
  }
  f=libis_func_del(f);
  return g;
}

////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Reduce f by the ordered list of divisors g and return the remainder.
 @param[in] f Transfer one owned reference.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_poly_list_div_r(f, g);
 @endcode
 @see libis_func_is_poly(), libis_func_is_poly_list(), libis_func_bigint_int(), libis_func_clone(), libis_func_zero()
 @else
 @brief f を除数リスト g の順に簡約し、余りを返す。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_poly_list_div_r(f, g);
 @endcode
 @see libis_func_is_poly(), libis_func_is_poly_list(), libis_func_bigint_int(), libis_func_clone(), libis_func_zero()
 @endif
 */
func_t *libis_func_poly_list_div_r(func_t *f, func_t *g)
{
  int i,flag;
  func_t *p=NULL,*r=NULL,*neg=NULL,*a=NULL;
  if(!(libis_func_is_poly(f) && libis_func_is_poly_list(g))){ FUNC_ERROR_ARG2("libis_func_poly_list_div_r",f,g); }
  neg=libis_func_bigint_int(-1,1);
  p=libis_func_clone(FR(f));
  r=libis_func_zero();
  while(!libis_func_is_zero(p)){
    i=0;
    flag=0;
    while(i<libis_func_asize(g) && flag==0){
      if(libis_func_poly_can_div(p,g->a[i])){
	a=libis_func_div(FR(libis_func_poly_get_lt(p)),FR(libis_func_poly_get_lt(g->a[i])));  // a:=LT(p)/LT(g[i])
	a=libis_func_mul(FR(neg),a);                                                    // a:=-LT(p)/LT(g[i])
	a=libis_func_expand(libis_func_mul(a,libis_func_poly_rm_lt(FR(g->a[i]))));            // a:=expand((-LT(p)/LT(g[i]))*(g[i]-LT(g[i])))
	p=libis_func_poly_rm_lt(p);                                                     // p:=p-LT(p)
	p=libis_func_add(p,FR(a));                                                      // p:=(p-LT(p))-(LT(p)/LT(g[i]))*(g[i]-LT(g[i])))=p-(LT(p)/LT(g[i]))*g[i]
	a=libis_func_del(a);
	flag=1;
      }else{
	i=i+1;
      }
    }
    if(flag==0){
      r=libis_func_add(r,FR(libis_func_poly_get_lt(p)));
      p=libis_func_poly_rm_lt(p);
    }
  }
  p=libis_func_del(p);
  f=libis_func_del(f);
  g=libis_func_del(g);
  neg=libis_func_del(neg);
  a=libis_func_del(a);
  return r;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Normalize by the explicit leading coefficient, leaving implicit unit coefficients and constants unchanged.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_poly_monic(f);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_get_lc(), libis_func_is_one(), libis_func_mul(), libis_func_inv()
 @else
 @brief 明示された先頭係数で割ってモニックにする。係数が省略された場合と定数はそのまま返す。
 @param[in] f 所有する参照を 1 つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_poly_monic(f);
 @endcode
 @see libis_func_is_poly(), libis_func_poly_get_lc(), libis_func_is_one(), libis_func_mul(), libis_func_inv()
 @endif
 */
func_t *libis_func_poly_monic(func_t *f)
{
  func_t *a=NULL;
  if(!(libis_func_is_poly(f))){ FUNC_ERROR_ARG1("libis_func_poly_monic",f); }
  a=libis_func_poly_get_lc(f);
  if(a==NULL || libis_func_is_one(a)){ return f; }
  return libis_func_expand(libis_func_mul(libis_func_inv(FR(a)),f));
}

/**
 @if en
 @brief Apply libis_func_poly_monic() to each polynomial.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_poly_list_monic(f);
 @endcode
 @see libis_func_is_poly_list(), libis_func_clone(), libis_func_asize(), libis_func_aset(), libis_func_poly_monic()
 @else
 @brief 各多項式に libis_func_poly_monic() を適用する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_poly_list_monic(f);
 @endcode
 @see libis_func_is_poly_list(), libis_func_clone(), libis_func_asize(), libis_func_aset(), libis_func_poly_monic()
 @endif
 */
func_t *libis_func_poly_list_monic(func_t *f)
{
  int i;
  func_t *g=NULL;
  if(!(libis_func_is_poly_list(f))){ FUNC_ERROR_ARG1("libis_func_poly_list_monic",f); }
  g=libis_func_clone(FR(f));
  for(i=0; i<libis_func_asize(g); i++){
    libis_func_aset(g,i,libis_func_poly_monic(FR(g->a[i])));
  }
  f=libis_func_del(f);
  return g;
}



//EOF
