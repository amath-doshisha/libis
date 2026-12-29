/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_strings.h"
#include"is_print.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"
#include"is_bigint.h"
#include"is_ivec.h"
#include"is_rvec.h"
#include"is_cvec.h"

#define FR(F) libis_func_retain(F)

////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Print the bracketed structure of the expression.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_put(f);
 @endcode
 @see libis_func_op(), libis_func_has_power(), libis_func_power(), libis_func_asize(), libis_func_aget()
 @else
 @brief 式の構造を角括弧で囲んで表示する。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_put(f);
 @endcode
 @see libis_func_op(), libis_func_has_power(), libis_func_power(), libis_func_asize(), libis_func_aget()
 @endif
 */
void libis_func_put(func_t *f)
{  
  int i;
  if(f==NULL){ printf("[NULL]"); return; }
  printf("[%s",libis_func_op(f));
  if(libis_func_has_power(f)){
    printf("^%d",libis_func_power(f));
  }
  if((libis_func_asize(f))>0){
    for(i=0; i<libis_func_asize(f); i++){
      printf(" ");
      libis_func_put(libis_func_aget(f,i));
    }
  }
  printf("]");
}

/**
 @if en
 @brief Print the exponent suffix, omitting one and enclosing negative exponents in parentheses.
 @param[in] pow Exponent.
 @details No return value.
 @code{.c}
 libis_func_print_hat(pow);
 @endcode
 @see func_print.c
 @else
 @brief 指数 1 は省略し、負の指数には括弧を付けてべき乗の記号と指数を表示する。
 @param[in] pow 指数。
 @details 戻り値なし。
 @code{.c}
 libis_func_print_hat(pow);
 @endcode
 @see func_print.c
 @endif
 */
void libis_func_print_hat(int pow)
{
  if(pow<0){
    printf("^(%d)",pow);
  }else if(pow!=1){
    printf("^%d",pow);
  }
}


///////////////////////////////////////////////////////////


/**
 @if en
 @brief Print the operator name, exponent and arguments.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_print_args(f);
 @endcode
 @see libis_func_op(), libis_func_has_power(), libis_func_print_hat(), libis_func_power(), libis_func_asize()
 @else
 @brief 演算子名、指数、引数列を表示する。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_print_args(f);
 @endcode
 @see libis_func_op(), libis_func_has_power(), libis_func_print_hat(), libis_func_power(), libis_func_asize()
 @endif
 */
void libis_func_print_args(func_t *f)
{
  int i;
  printf("%s",libis_func_op(f));
  if(libis_func_has_power(f)){ libis_func_print_hat(libis_func_power(f)); }
  if(libis_func_asize(f)>0){
    printf("(");
    for(i=0; i<libis_func_asize(f); i++){
      libis_func_print(libis_func_aget(f,i));
      if(i<libis_func_asize(f)-1){ printf(","); }
    }
    printf(")");
  }
}

///////////////////////////////////////////////////////////

/**
 @if en
 @brief Print f using its operator’s display callback when available.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_print(f);
 @endcode
 @see libis_func_is(), libis_func_find_print(), libis_func_print_args(), libis_func_ptype()
 @else
 @brief 演算子の表示関数があればそれを使って式 f を表示する。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_print(f);
 @endcode
 @see libis_func_is(), libis_func_find_print(), libis_func_print_args(), libis_func_ptype()
 @endif
 */
void libis_func_print(func_t *f)
{
  func_set_t *print=NULL;
  if     (f==NULL)          { printf("NULL"); }
  else if(libis_func_is(f,"null")){ printf("null"); }
  else{
    print=libis_func_find_print(f);
    if(print!=NULL){ print(f); }
    else{
      libis_func_print_args(f);
      if(libis_func_ptype(f)!=FUNC_P_NULL){ printf("_%d",libis_func_ptype(f)); }
    }
  }
}

//////////////////////////////////

/**
 @if en
 @brief Print the single argument of a print expression and release the expression.
 @param[in] f Transfer one owned reference.
 @return NULL.
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_print_eval(f);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_print(), libis_func_aget(), libis_func_del()
 @else
 @brief print 式の唯一の引数を表示して式を解放する。
 @param[in] f 所有する参照を一つ渡す。
 @return NULL。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_print_eval(f);
 @endcode
 @see libis_func_is(), libis_func_asize(), libis_func_print(), libis_func_aget(), libis_func_del()
 @endif
 */
func_t *libis_func_print_eval(func_t *f)
{
  if(f==NULL || !libis_func_is(f,"print") || libis_func_asize(f)!=1){ FUNC_ERROR_ARG1("libis_func_print_eval",f); }
  libis_func_print(libis_func_aget(f,0));
  f=libis_func_del(f);
  return NULL;
}

////////////////////////////////////////////////

//EOF
