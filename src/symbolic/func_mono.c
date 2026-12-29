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

/**
 @if en
 @brief Test for mono not num.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `0`, `1`.
 @code{.c}
 int result = func_is_mono_not_num(f);
 @endcode
 @see func_is_var(), func_is_split_mul(), func_get_split_part()
 @else
 @brief 単項式・以外・番号かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `0`, `1`。
 @code{.c}
 int result = func_is_mono_not_num(f);
 @endcode
 @see func_is_var(), func_is_split_mul(), func_get_split_part()
 @endif
 */
int func_is_mono_not_num(func_t *f)
{
  if(f==NULL) return 0;
  if(func_is_var(f)) return 1;
  if(func_is_split_mul(f) && func_is_var(func_get_split_part(f))){ return 1; }
  return 0;
}

/**
 @if en
 @brief Test for mono.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `0`, `1`, `func_is_mono_not_num(f)`.
 @code{.c}
 int result = func_is_mono(f);
 @endcode
 @see func_is_number()
 @else
 @brief 単項式かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `0`, `1`, `func_is_mono_not_num(f)`。
 @code{.c}
 int result = func_is_mono(f);
 @endcode
 @see func_is_number()
 @endif
 */
int func_is_mono(func_t *f)
{
  if(f==NULL) return 0;
  if(func_is_number(f)) return 1;
  return func_is_mono_not_num(f);
}


////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: mono n var.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `-1`, `0`, `func_var_n_var(func_mono_get_var(f))`.
 @code{.c}
 int result = func_mono_n_var(f);
 @endcode
 @see func_is_mono(), func_is_number(), func_mono_get_var()
 @else
 @brief 数式処理の単項式・整数指数・変数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `-1`, `0`, `func_var_n_var(func_mono_get_var(f))`。
 @code{.c}
 int result = func_mono_n_var(f);
 @endcode
 @see func_is_mono(), func_is_number(), func_mono_get_var()
 @endif
 */
int func_mono_n_var(func_t *f)
{
  if(!func_is_mono(f)) return -1;
  if(func_is_number(f)) return 0;
  return func_var_n_var(func_mono_get_var(f));
}

//////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: mono exist varn.
 @param[in] f Expression node f.
 @param[in] n Integer count, index or exponent for this operation.
 @return Result of type int.
 @details Return expressions include `0`, `func_var_exist_varn(func_mono_get_var(f),n)`.
 @code{.c}
 int result = func_mono_exist_varn(f, n);
 @endcode
 @see func_is_mono_not_num(), func_mono_get_var()
 @else
 @brief 数式処理の単項式・存在・変数番号。
 @param[in] f 式ノード f。
 @param[in] n 処理対象の個数、添字または指数。
 @return int 型の結果。
 @details 戻り式の例は `0`, `func_var_exist_varn(func_mono_get_var(f),n)`。
 @code{.c}
 int result = func_mono_exist_varn(f, n);
 @endcode
 @see func_is_mono_not_num(), func_mono_get_var()
 @endif
 */
int func_mono_exist_varn(func_t *f, int n)
{
  if(!func_is_mono_not_num(f)) return 0;
  return func_var_exist_varn(func_mono_get_var(f),n);
}

//////////////////////////////////////////////////////////////////////////////////


/**
 @if en
 @brief Symbolic expressions: mono var1n.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `-1`, `func_var_var1n(func_mono_get_var(f))`.
 @code{.c}
 int result = func_mono_var1n(f);
 @endcode
 @see func_is_mono_not_num(), func_mono_get_var()
 @else
 @brief 数式処理の単項式・単一変数番号。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `-1`, `func_var_var1n(func_mono_get_var(f))`。
 @code{.c}
 int result = func_mono_var1n(f);
 @endcode
 @see func_is_mono_not_num(), func_mono_get_var()
 @endif
 */
int func_mono_var1n(func_t *f)
{
  if(!func_is_mono_not_num(f)) return -1;
  return func_var_var1n(func_mono_get_var(f));
}

///////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: mono can div.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Return expressions include `func_var_can_div(func_mono_get_var(f),func_mono_get_var(g))`.
 @code{.c}
 int result = func_mono_can_div(f, g);
 @endcode
 @see func_mono_get_var()
 @else
 @brief 数式処理の単項式・可否・商。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 戻り式の例は `func_var_can_div(func_mono_get_var(f),func_mono_get_var(g))`。
 @code{.c}
 int result = func_mono_can_div(f, g);
 @endcode
 @see func_mono_get_var()
 @endif
 */
int func_mono_can_div(func_t *f, func_t *g)
{
  return func_var_can_div(func_mono_get_var(f),func_mono_get_var(g));
}

/**
 @if en
 @brief Symbolic expressions: mono degree.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `func_var_degree(func_mono_get_var(f))`, `0`.
 @code{.c}
 int result = func_mono_degree(f);
 @endcode
 @see func_is_mono_not_num(), func_mono_get_var()
 @else
 @brief 数式処理の単項式・次数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `func_var_degree(func_mono_get_var(f))`, `0`。
 @code{.c}
 int result = func_mono_degree(f);
 @endcode
 @see func_is_mono_not_num(), func_mono_get_var()
 @endif
 */
int func_mono_degree(func_t *f)
{
  if(func_is_mono_not_num(f)){ return func_var_degree(func_mono_get_var(f)); }
  return 0; 
}

////////private///////////////////////////

/**
 @if en
 @brief Symbolic expressions: mono get var.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @details Return expressions include `NULL`, `f`, `func_get_split_part(f)`.
 @code{.c}
 func_t * result = func_mono_get_var(f);
 @endcode
 @see func_is_mono_not_num(), func_is_var()
 @else
 @brief 数式処理の単項式・取得・変数。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 戻り式の例は `NULL`, `f`, `func_get_split_part(f)`。
 @code{.c}
 func_t * result = func_mono_get_var(f);
 @endcode
 @see func_is_mono_not_num(), func_is_var()
 @endif
 */
func_t *func_mono_get_var(func_t *f)
{
  if(!func_is_mono_not_num(f)){ return NULL; }
  else if(func_is_var(f))     { return f; }
  else                        { return func_get_split_part(f); }
}

/**
 @if en
 @brief Symbolic expressions: mono get coeff.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @details Return expressions include `NULL`, `func_get_number_part(f)`.
 @code{.c}
 func_t * result = func_mono_get_coeff(f);
 @endcode
 @see func_is_mono_not_num(), func_is_var()
 @else
 @brief 数式処理の単項式・取得・係数。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 戻り式の例は `NULL`, `func_get_number_part(f)`。
 @code{.c}
 func_t * result = func_mono_get_coeff(f);
 @endcode
 @see func_is_mono_not_num(), func_is_var()
 @endif
 */
func_t *func_mono_get_coeff(func_t *f)
{
  if(!func_is_mono_not_num(f)){ return NULL; }
  else if(func_is_var(f))     { return NULL; }
  else                        { return func_get_number_part(f); }
}

//EOF
