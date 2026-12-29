/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"

#define FR(F) (func_retain(F))

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Construct pow p.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_pow_p_new(f);
 @endcode
 @see func_pow_p_del()
 @else
 @brief べき・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_pow_p_new(f);
 @endcode
 @see func_pow_p_del()
 @endif
 */
void func_pow_p_new(func_t *f)
{
  if(f->p.mem!=NULL){ func_pow_p_del(f); }
  f->ptype=FUNC_P_POWER;
  f->p.mem=malloc(sizeof(int)*1);
  f->p.i[0]=1;
}

/**
 @if en
 @brief Symbolic expressions: pow p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_pow_p_del(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理のべき・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_pow_p_del(f);
 @endcode
 @see func_ptype()
 @endif
 */
void func_pow_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_POWER){ FUNC_ERROR_ARG1("func_pow_p_del",f); }
  if(f->p.mem!=NULL){
    free(f->p.mem);
    f->p.mem=NULL;
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Symbolic expressions: pow p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_pow_p_clone(f, g);
 @endcode
 @see func_ptype(), func_pow_p_del()
 @else
 @brief 数式処理のべき・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_pow_p_clone(f, g);
 @endcode
 @see func_ptype(), func_pow_p_del()
 @endif
 */
void func_pow_p_clone(func_t *f, func_t *g)
{
  if(func_ptype(g)!=FUNC_P_POWER){ FUNC_ERROR_ARG2("func_pow_p_clone",f,g); }
  if(f->p.mem!=NULL){ func_pow_p_del(f); }
  f->ptype=FUNC_P_POWER;
  f->p.mem=malloc(sizeof(int)*1);
  f->p.i[0]=g->p.i[0];
}

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: has power.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `(func_ptype(f)==FUNC_P_POWER)`.
 @code{.c}
 int result = func_has_power(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の有無・指数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `(func_ptype(f)==FUNC_P_POWER)`。
 @code{.c}
 int result = func_has_power(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_has_power(func_t *f)
{
  return (func_ptype(f)==FUNC_P_POWER);
}

/**
 @if en
 @brief Symbolic expressions: power.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.i[0]`.
 @code{.c}
 int result = func_power(f);
 @endcode
 @see func_has_power()
 @else
 @brief 数式処理の指数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.i[0]`。
 @code{.c}
 int result = func_power(f);
 @endcode
 @see func_has_power()
 @endif
 */
int func_power(func_t *f)
{
  if(f!=NULL && f->p.i!=NULL && func_has_power(f)){ return f->p.i[0]; }
  else{ FUNC_ERROR_ARG1("func_power",f); }
}

/**
 @if en
 @brief Symbolic expressions: set power.
 @param[in,out] f Expression to update.
 @param[in] pow Exponent.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_set_power(f, pow);
 @endcode
 @see func_has_power()
 @else
 @brief 数式処理の設定・指数。
 @param[in,out] f 更新対象の式。
 @param[in] pow 指数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set_power(f, pow);
 @endcode
 @see func_has_power()
 @endif
 */
void func_set_power(func_t *f, int pow)
{
  if(f!=NULL && f->p.i!=NULL && func_has_power(f)){ f->p.i[0]=pow; }
  else{ FUNC_ERROR_ARG1("func_set_power",f); }
}

//////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Compare power operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `-1`, `+1`, `0`.
 @code{.c}
 int result = func_power_cmp(f, g);
 @endcode
 @see func_ptype()
 @else
 @brief 指数を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `-1`, `+1`, `0`。
 @code{.c}
 int result = func_power_cmp(f, g);
 @endcode
 @see func_ptype()
 @endif
 */
int func_power_cmp(func_t *f, func_t *g)
{
  if(f==NULL || g==NULL || func_ptype(f)!=FUNC_P_POWER || func_ptype(g)!=FUNC_P_POWER || f->p.i==NULL || g->p.i==NULL){ FUNC_ERROR_ARG2("func_power_cmp",f,g); }
  if((f->p.i[0]) < (g->p.i[0])){ return -1; } // f<g
  if((f->p.i[0]) > (g->p.i[0])){ return +1; } // f>g
  return 0;                                   // f==g
}

//EOF
