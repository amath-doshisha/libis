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

#define FR(F) (libis_func_retain(F))

///private////////////////////////////////////////////////////

/**
 @if en
 @brief Distribute the exponent of a product over its factors.
 @param[in] f Transfer a product node whose stored exponent differs from one.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_expand_mul_pow_n(f);
 @endcode
 @see libis_func_is_mul(), libis_func_power(), libis_func_one(), libis_func_asize(), libis_func_mul()
 @else
 @brief 積の指数を各因子に分配する。
 @param[in] f 指数が 1 でない積のノードの所有権を渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_expand_mul_pow_n(f);
 @endcode
 @see libis_func_is_mul(), libis_func_power(), libis_func_one(), libis_func_asize(), libis_func_mul()
 @endif
 */
func_t *libis_func_expand_mul_pow_n(func_t *f)
{
  int i;
  func_t *g=NULL;
  if(libis_func_is_mul(f) && libis_func_power(f)!=1){
    g=libis_func_one();
    for(i=0; i<libis_func_asize(f); i++){
      g=libis_func_mul(g,libis_func_expand(libis_func_pow_n(FR(f->a[i]),libis_func_power(f))));
    }
  }else{ FUNC_ERROR_ARG1("libis_func_expand_mul_pow_n",f); }
  f=libis_func_del(f);
  return g;
}

/**
 @if en
 @brief Expand a sum raised to an integer power of at least two.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_expand_add_pow_n(f);
 @endcode
 @see libis_func_is_add(), libis_func_power(), libis_func_clone(), libis_func_set_power(), libis_func_zero()
 @else
 @brief 和の 2 以上の整数乗を展開する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_expand_add_pow_n(f);
 @endcode
 @see libis_func_is_add(), libis_func_power(), libis_func_clone(), libis_func_set_power(), libis_func_zero()
 @endif
 */
func_t *libis_func_expand_add_pow_n(func_t *f)
{
  int i,j,k;
  func_t *g=NULL,*h=NULL;
  if(libis_func_is_add(f) && libis_func_power(f)>=2){
    g=libis_func_clone(FR(f)); libis_func_set_power(g,1);
    for(k=1; k<libis_func_power(f); k++){
      h=libis_func_zero();
      int sum=libis_func_is_add(g) && libis_func_power(g)==1;
      int terms=sum ? libis_func_asize(g) : 1;
      for(i=0; i<terms; i++){
        func_t *term=sum ? g->a[i] : g;
	for(j=0; j<libis_func_asize(f); j++){
	  h=libis_func_add(h,libis_func_expand(libis_func_mul(FR(term),FR(f->a[j]))));
	}
      }
      g=libis_func_del(g); g=h; h=NULL;
    }
  }else{ FUNC_ERROR_ARG1("libis_func_expand_add_pow_n",f); }
  f=libis_func_del(f);
  return g;
}

/**
 @if en
 @brief Distribute multiplication over sums of exponent one.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_expand_mul1_add1(f);
 @endcode
 @see libis_func_is_mul(), libis_func_power(), libis_func_a_has_op_pow1(), libis_func_clone(), libis_func_args_del_add_pow1()
 @else
 @brief 指数が 1 の和に分配法則を適用して積を展開する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_expand_mul1_add1(f);
 @endcode
 @see libis_func_is_mul(), libis_func_power(), libis_func_a_has_op_pow1(), libis_func_clone(), libis_func_args_del_add_pow1()
 @endif
 */
func_t *libis_func_expand_mul1_add1(func_t *f)
{
  int i,j,k;
  func_t *h=NULL,*g=NULL;
  if(libis_func_is_mul(f) && libis_func_power(f)==1 && libis_func_a_has_op_pow1(f,libis_func_is_add)){
    // get terms without (add)^1
    g=libis_func_clone(FR(f));
    libis_func_args_del_add_pow1(g);
    libis_func_a_rm_null(g);
    g=libis_func_mul_eval(g);
    // loop
    for(i=0; i<libis_func_asize(f); i++){
      if(libis_func_is_add(f->a[i]) && libis_func_power(f->a[i])==1){
	if(libis_func_is_add(g) && libis_func_power(g)==1){
	  h=libis_func_zero();
	  for(k=0; k<libis_func_asize(g); k++){
	    for(j=0; j<libis_func_asize(f->a[i]); j++){
	      h=libis_func_add(h,libis_func_expand(libis_func_mul(FR(g->a[k]),FR(f->a[i]->a[j]))));
	    }
	  }
	}else{	  
	  h=libis_func_zero();
	  for(j=0; j<libis_func_asize(f->a[i]); j++){
	    h=libis_func_add(h,libis_func_expand(libis_func_mul(FR(g),FR(f->a[i]->a[j]))));
	  }
	}
	g=libis_func_del(g); g=h; h=NULL;
      }
    }
  }else{ FUNC_ERROR_ARG1("libis_func_expand_mul1_add1",f); }
  f=libis_func_del(f);
  return g;
}

/**
 @if en
 @brief Expand each term of a sum with exponent one.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_expand_add_pow1(f);
 @endcode
 @see libis_func_is_add(), libis_func_power(), libis_func_zero(), libis_func_asize(), libis_func_add()
 @else
 @brief 指数が 1 の和の各項を展開する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_expand_add_pow1(f);
 @endcode
 @see libis_func_is_add(), libis_func_power(), libis_func_zero(), libis_func_asize(), libis_func_add()
 @endif
 */
func_t *libis_func_expand_add_pow1(func_t *f)
{
  int i;
  func_t *g=NULL;
  if(libis_func_is_add(f) && libis_func_power(f)==1){
    g=libis_func_zero();
    for(i=0; i<libis_func_asize(f); i++){
      g=libis_func_add(g,libis_func_expand(FR(f->a[i])));
    }
  }else{ FUNC_ERROR_ARG1("libis_func_expand_add_pow1",f); }
  f=libis_func_del(f);
  return g;
}

/**
 @if en
 @brief Expand the factors of a product with exponent one.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_expand_mul_pow1(f);
 @endcode
 @see libis_func_is_mul(), libis_func_power(), libis_func_one(), libis_func_asize(), libis_func_expand()
 @else
 @brief 指数が 1 の積の各因子を展開する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_expand_mul_pow1(f);
 @endcode
 @see libis_func_is_mul(), libis_func_power(), libis_func_one(), libis_func_asize(), libis_func_expand()
 @endif
 */
func_t *libis_func_expand_mul_pow1(func_t *f)
{
  int i;
  func_t *g=NULL,*h=NULL;
  if(libis_func_is_mul(f) && libis_func_power(f)==1){
    g=libis_func_one();
    for(i=0; i<libis_func_asize(f); i++){
      h=libis_func_expand(FR(f->a[i]));
      if((libis_func_is_add(g) && libis_func_power(g)==1) || (libis_func_is_add(h) && libis_func_power(h)==1)){
	g=libis_func_expand(libis_func_mul(g,h));
      }else{
	g=libis_func_mul(g,h);
      }
    }
  }else{ FUNC_ERROR_ARG1("libis_func_expand_mul_pow1",f); }
  f=libis_func_del(f);
  return g;
}

/**
 @if en
 @brief Expand each entry of a list independently.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_expand_list(f);
 @endcode
 @see libis_func_is_list(), libis_func_list(), libis_func_asize(), libis_func_expand(), libis_func_del()
 @else
 @brief リストの各要素を個別に展開する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_expand_list(f);
 @endcode
 @see libis_func_is_list(), libis_func_list(), libis_func_asize(), libis_func_expand(), libis_func_del()
 @endif
 */
func_t *libis_func_expand_list(func_t *f)
{
  int i;
  func_t *g=NULL;
  if(libis_func_is_list(f)){
    g=libis_func_list(libis_func_asize(f));
    for(i=0; i<libis_func_asize(f); i++){
      g->a[i]=libis_func_expand(FR(f->a[i]));
    }
  }else{ FUNC_ERROR_ARG1("libis_func_expand_list",f); }
  f=libis_func_del(f);
  return g;
}

///////////////////////////////////////////////////////

/**
 @if en
 @brief Expand products and powers in the expression.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_expand(f);
 @endcode
 @see libis_func_arg1_new()
 @else
 @brief 式中の積とべき乗を展開する。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_expand(f);
 @endcode
 @see libis_func_arg1_new()
 @endif
 */
func_t *libis_func_expand(func_t *f)
{
  return libis_func_expand_eval(libis_func_arg1_new("expand",f));
}

/**
 @if en
 @brief Expand the sole non-null argument of the expand command.
 @param[in] g Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_expand_eval(g);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_aget(), libis_func_clone(), libis_func_is_mul()
 @else
 @brief expand 命令の唯一の非 NULL 引数を展開する。
 @param[in] g 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_expand_eval(g);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_aget(), libis_func_clone(), libis_func_is_mul()
 @endif
 */
func_t *libis_func_expand_eval(func_t *g)
{
  func_t *f=NULL,*h=NULL;
  if(g==NULL || !libis_func_is(g,"expand") || libis_func_asize(g)!=1 || libis_func_aget(g,0)==NULL){ FUNC_ERROR_ARG1("libis_func_expand_eval",g); }
  f=libis_func_aget(g,0);
  h=libis_func_clone(FR(f));
  if(libis_func_is_mul(h)){ h=libis_func_flatten(h,"mul"); }   // (mul)^1
  if(libis_func_is_add(h)){ h=libis_func_flatten(h,"add"); }   // (add)^1
  if     (libis_func_is_mul(h) && libis_func_power(h)!=1)                              { h=libis_func_expand(libis_func_expand_mul_pow_n(h)); } // (mul)^n with n!=1
  else if(libis_func_is_add(h) && libis_func_power(h)>=2)                              { h=libis_func_expand_add_pow_n(h); }              // (add)^n with n>=2
  else if(libis_func_is_mul(h) && libis_func_power(h)==1 && libis_func_a_has_op_pow1(h,libis_func_is_add)){ h=libis_func_expand_mul1_add1(h); }              // (mul ... add^1 ...)^1
  else if(libis_func_is_add(h) && libis_func_power(h)==1)                              { h=libis_func_expand_add_pow1(h); }               // (add)^1
  else if(libis_func_is_mul(h) && libis_func_power(h)==1)                              { h=libis_func_expand_mul_pow1(h); }               // (mul)^1
  else if(libis_func_is_list(h))                                                 { h=libis_func_expand_list(h); }                   // {...}
  else                                                                     { }                                          // otherwise
  g=libis_func_del(g);
  return h;
}

//EOF
