/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"

#define FR(F) (libis_func_retain(F))

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Initialize the stored integer exponent to one.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_pow_p_new(f);
 @endcode
 @see libis_func_pow_p_del()
 @else
 @brief 整数指数の格納領域を確保し、初期値を 1 にする。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_pow_p_new(f);
 @endcode
 @see libis_func_pow_p_del()
 @endif
 */
void libis_func_pow_p_new(func_t *f)
{
  if(f->p.mem!=NULL){ libis_func_pow_p_del(f); }
  f->ptype=FUNC_P_POWER;
  f->p.mem=malloc(sizeof(int)*1);
  if(!f->p.mem) LIBIS_FAIL();
  f->p.i[0]=1;
}

/**
 @if en
 @brief Release the power payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_pow_p_del(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief f のべき乗データを解放する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_pow_p_del(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
void libis_func_pow_p_del(func_t *f)
{
  if(libis_func_ptype(f)!=FUNC_P_POWER){ FUNC_ERROR_ARG1("libis_func_pow_p_del",f); }
  if(f->p.mem!=NULL){
    free(f->p.mem);
    f->p.mem=NULL;
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Copy the power payload from g to f.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_pow_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_pow_p_del()
 @else
 @brief g のべき乗データを f に複製する。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_pow_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_pow_p_del()
 @endif
 */
void libis_func_pow_p_clone(func_t *f, func_t *g)
{
  if(f==g) return;
  if(libis_func_ptype(g)!=FUNC_P_POWER){ FUNC_ERROR_ARG2("libis_func_pow_p_clone",f,g); }
  if(f->p.mem!=NULL){ libis_func_pow_p_del(f); }
  f->ptype=FUNC_P_POWER;
  f->p.mem=malloc(sizeof(int)*1);
  if(!f->p.mem) LIBIS_FAIL();
  f->p.i[0]=g->p.i[0];
}

//////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test whether the node stores an explicit exponent.
 @param[in] f Expression node f.
 @return 1 for payload type FUNC_P_POWER, otherwise 0.
 @code{.c}
 int result = libis_func_has_power(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief ノードが指数の格納領域を持つかを判定する。
 @param[in] f 式ノード f。
 @return 付加データ型が FUNC_P_POWER なら 1、それ以外は 0。
 @code{.c}
 int result = libis_func_has_power(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_has_power(func_t *f)
{
  return (libis_func_ptype(f)==FUNC_P_POWER);
}

/**
 @if en
 @brief Return the integer exponent stored in f.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_power(f);
 @endcode
 @see libis_func_has_power()
 @else
 @brief f に格納された整数指数を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_power(f);
 @endcode
 @see libis_func_has_power()
 @endif
 */
int libis_func_power(func_t *f)
{
  if(f!=NULL && f->p.i!=NULL && libis_func_has_power(f)){ return f->p.i[0]; }
  else{ FUNC_ERROR_ARG1("libis_func_power",f); }
}

/**
 @if en
 @brief Set the exponent stored in f to pow.
 @param[in,out] f Expression to update.
 @param[in] pow Exponent.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_set_power(f, pow);
 @endcode
 @see libis_func_has_power()
 @else
 @brief f に格納された指数を pow に設定する。
 @param[in,out] f 更新対象の式。
 @param[in] pow 指数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_set_power(f, pow);
 @endcode
 @see libis_func_has_power()
 @endif
 */
void libis_func_set_power(func_t *f, int pow)
{
  if(f!=NULL && f->p.i!=NULL && libis_func_has_power(f)){ f->p.i[0]=pow; }
  else{ FUNC_ERROR_ARG1("libis_func_set_power",f); }
}

//////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Compare power operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return −1, 0 or 1 if the exponent of f is less than, equal to or greater than that of g.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_power_cmp(f, g);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 指数を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return f の指数が g の指数より小さければ −1、等しければ 0、大きければ 1。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_power_cmp(f, g);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_power_cmp(func_t *f, func_t *g)
{
  if(f==NULL || g==NULL || libis_func_ptype(f)!=FUNC_P_POWER || libis_func_ptype(g)!=FUNC_P_POWER || f->p.i==NULL || g->p.i==NULL){ FUNC_ERROR_ARG2("libis_func_power_cmp",f,g); }
  if((f->p.i[0]) < (g->p.i[0])){ return -1; } // f<g
  if((f->p.i[0]) > (g->p.i[0])){ return +1; } // f>g
  return 0;                                   // f==g
}

//EOF
