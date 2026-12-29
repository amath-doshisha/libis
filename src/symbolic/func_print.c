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

#define FR(F) func_retain(F)

////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: put.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_put(f);
 @endcode
 @see func_op(), func_has_power(), func_power(), func_asize(), func_aget()
 @else
 @brief 数式処理の出力。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_put(f);
 @endcode
 @see func_op(), func_has_power(), func_power(), func_asize(), func_aget()
 @endif
 */
void func_put(func_t *f)
{  
  int i;
  if(f==NULL){ printf("[NULL]"); return; }
  printf("[%s",func_op(f));
  if(func_has_power(f)){
    printf("^%d",func_power(f));
  }
  if((func_asize(f))>0){
    for(i=0; i<func_asize(f); i++){
      printf(" ");
      func_put(func_aget(f,i));
    }
  }
  printf("]");
}

/**
 @if en
 @brief Symbolic expressions: print hat.
 @param[in] pow Exponent.
 @details No return value.
 @code{.c}
 func_print_hat(pow);
 @endcode
 @see func_print.c
 @else
 @brief 数式処理の表示・ハット記号。
 @param[in] pow 指数。
 @details 戻り値なし。
 @code{.c}
 func_print_hat(pow);
 @endcode
 @see func_print.c
 @endif
 */
void func_print_hat(int pow)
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
 @brief Symbolic expressions: print args.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_print_args(f);
 @endcode
 @see func_op(), func_has_power(), func_print_hat(), func_power(), func_asize()
 @else
 @brief 数式処理の表示・引数列。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_print_args(f);
 @endcode
 @see func_op(), func_has_power(), func_print_hat(), func_power(), func_asize()
 @endif
 */
void func_print_args(func_t *f)
{
  int i;
  printf("%s",func_op(f));
  if(func_has_power(f)){ func_print_hat(func_power(f)); }
  if(func_asize(f)>0){
    printf("(");
    for(i=0; i<func_asize(f); i++){
      func_print(func_aget(f,i));
      if(i<func_asize(f)-1){ printf(","); }
    }
    printf(")");
  }
}

///////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: print.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_print(f);
 @endcode
 @see func_is(), func_find_print(), func_print_args(), func_ptype()
 @else
 @brief 数式処理の表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_print(f);
 @endcode
 @see func_is(), func_find_print(), func_print_args(), func_ptype()
 @endif
 */
void func_print(func_t *f)
{
  func_set_t *print=NULL;
  if     (f==NULL)          { printf("NULL"); }
  else if(func_is(f,"null")){ printf("null"); }
  else{
    print=func_find_print(f);
    if(print!=NULL){ print(f); }
    else{
      func_print_args(f);
      if(func_ptype(f)!=FUNC_P_NULL){ printf("_%d",func_ptype(f)); }
    }
  }
}

//////////////////////////////////

/**
 @if en
 @brief Evaluate or simplify print.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `NULL`.
 @code{.c}
 func_t * result = func_print_eval(f);
 @endcode
 @see func_is(), func_asize(), func_print(), func_aget(), func_del()
 @else
 @brief 表示を評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `NULL`。
 @code{.c}
 func_t * result = func_print_eval(f);
 @endcode
 @see func_is(), func_asize(), func_print(), func_aget(), func_del()
 @endif
 */
func_t *func_print_eval(func_t *f)
{
  if(f==NULL || !func_is(f,"print") || func_asize(f)!=1){ FUNC_ERROR_ARG1("func_print_eval",f); }
  func_print(func_aget(f,0));
  f=func_del(f);
  return NULL;
}

////////////////////////////////////////////////

//EOF
