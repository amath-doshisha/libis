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

/**
 @if en
 @brief Test for a nonconstant monomial.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_mono_not_num(f);
 @endcode
 @see libis_func_is_var(), libis_func_is_split_mul(), libis_func_get_split_part()
 @else
 @brief 定数でない単項式かどうかを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_mono_not_num(f);
 @endcode
 @see libis_func_is_var(), libis_func_is_split_mul(), libis_func_get_split_part()
 @endif
 */
int libis_func_is_mono_not_num(func_t *f)
{
  if(f==NULL) return 0;
  if(libis_func_is_var(f)) return 1;
  if(libis_func_is_split_mul(f) && libis_func_is_var(libis_func_get_split_part(f))){ return 1; }
  return 0;
}

/**
 @if en
 @brief Test for a monomial, including numeric constants.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_mono(f);
 @endcode
 @see libis_func_is_number()
 @else
 @brief 数値定数も含めて単項式かどうかを判定する。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_mono(f);
 @endcode
 @see libis_func_is_number()
 @endif
 */
int libis_func_is_mono(func_t *f)
{
  if(f==NULL) return 0;
  if(libis_func_is_number(f)) return 1;
  return libis_func_is_mono_not_num(f);
}


////////////////////////////////////////////////

/**
 @if en
 @brief Count variables in a monomial, returning -1 for other expressions.
 @param[in] f Expression node f.
 @return Result of type int.
 @code{.c}
 int result = libis_func_mono_n_var(f);
 @endcode
 @see libis_func_is_mono(), libis_func_is_number(), libis_func_mono_get_var()
 @else
 @brief 単項式の変数の個数を返す。単項式以外では -1。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_mono_n_var(f);
 @endcode
 @see libis_func_is_mono(), libis_func_is_number(), libis_func_mono_get_var()
 @endif
 */
int libis_func_mono_n_var(func_t *f)
{
  if(!libis_func_is_mono(f)) return -1;
  if(libis_func_is_number(f)) return 0;
  return libis_func_var_n_var(libis_func_mono_get_var(f));
}

//////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test whether variable n occurs in the monomial.
 @param[in] f Expression node f.
 @param[in] n Variable index to find.
 @return 1 if present, 0 otherwise.
 @code{.c}
 int result = libis_func_mono_exist_varn(f, n);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_mono_get_var()
 @else
 @brief 単項式に変数番号 n が現れるかを判定する。
 @param[in] f 式ノード f。
 @param[in] n 調べる変数の番号。
 @return 含まれれば 1、それ以外は 0。
 @code{.c}
 int result = libis_func_mono_exist_varn(f, n);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_mono_get_var()
 @endif
 */
int libis_func_mono_exist_varn(func_t *f, int n)
{
  if(!libis_func_is_mono_not_num(f)) return 0;
  return libis_func_var_exist_varn(libis_func_mono_get_var(f),n);
}

//////////////////////////////////////////////////////////////////////////////////


/**
 @if en
 @brief Return the unique variable index of the monomial, or -1 otherwise.
 @param[in] f Expression node f.
 @return Result of type int.
 @code{.c}
 int result = libis_func_mono_var1n(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_mono_get_var()
 @else
 @brief 単項式の変数が一つならその番号を、それ以外では -1 を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_mono_var1n(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_mono_get_var()
 @endif
 */
int libis_func_mono_var1n(func_t *f)
{
  if(!libis_func_is_mono_not_num(f)) return -1;
  return libis_func_var_var1n(libis_func_mono_get_var(f));
}

///////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test divisibility of the variable part of f by that of g.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return 1 if divisible, 0 otherwise. A nonzero constant divides every nonzero monomial. Zero has no leading monomial.
 @code{.c}
 int result = libis_func_mono_can_div(f, g);
 @endcode
 @see libis_func_mono_get_var()
 @else
 @brief 単項式 f の変数部分が g の変数部分で割り切れるかを判定する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 整除できれば 1、それ以外は 0。非零定数はすべての非零単項式を割り切る。零には先頭単項式がない。
 @code{.c}
 int result = libis_func_mono_can_div(f, g);
 @endcode
 @see libis_func_mono_get_var()
 @endif
 */
int libis_func_mono_can_div(func_t *f, func_t *g)
{
  if(libis_func_is_number(g)) return !libis_func_is_zero(g) && libis_func_is_mono(f) && !libis_func_is_zero(f);
  return libis_func_var_can_div(libis_func_mono_get_var(f),libis_func_mono_get_var(g));
}

/**
 @if en
 @brief Return the total degree of the monomial, or zero for a constant.
 @param[in] f Expression node f.
 @return Result of type int.
 @code{.c}
 int result = libis_func_mono_degree(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_mono_get_var()
 @else
 @brief 単項式の全次数を返す。定数では 0。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_mono_degree(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_mono_get_var()
 @endif
 */
int libis_func_mono_degree(func_t *f)
{
  if(libis_func_is_mono_not_num(f)){ return libis_func_var_degree(libis_func_mono_get_var(f)); }
  return 0; 
}

////////private///////////////////////////

/**
 @if en
 @brief Borrow the variable part of a nonconstant monomial.
 @param[in] f Expression node f.
 @return Borrowed variable node or NULL for constants and nonmonomials.
 @code{.c}
 func_t * result = libis_func_mono_get_var(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_is_var()
 @else
 @brief 定数でない単項式の変数部分を借用する。
 @param[in] f 式ノード f。
 @return 借用した変数ノード。定数や単項式以外では NULL。
 @code{.c}
 func_t * result = libis_func_mono_get_var(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_is_var()
 @endif
 */
func_t *libis_func_mono_get_var(func_t *f)
{
  if(!libis_func_is_mono_not_num(f)){ return NULL; }
  else if(libis_func_is_var(f))     { return f; }
  else                        { return libis_func_get_split_part(f); }
}

/**
 @if en
 @brief Borrow the explicit coefficient of a nonconstant monomial, or NULL if absent.
 @param[in] f Expression node f.
 @return Borrowed node. Retain it before releasing its owner.
 @code{.c}
 func_t * result = libis_func_mono_get_coeff(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_is_var()
 @else
 @brief 定数でない単項式の明示された係数を借用する。省略時は NULL を返す。
 @param[in] f 式ノード f。
 @return 借用ノード。所有元を解放した後も使う場合は事前に libis_func_retain() する。
 @code{.c}
 func_t * result = libis_func_mono_get_coeff(f);
 @endcode
 @see libis_func_is_mono_not_num(), libis_func_is_var()
 @endif
 */
func_t *libis_func_mono_get_coeff(func_t *f)
{
  if(!libis_func_is_mono_not_num(f)){ return NULL; }
  else if(libis_func_is_var(f))     { return NULL; }
  else                        { return libis_func_get_number_part(f); }
}

//EOF
