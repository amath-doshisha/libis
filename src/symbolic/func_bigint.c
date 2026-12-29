/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"is_bigint.h"

#define FR(F) func_retain(F)

//////////////////////////////////////////////////////////

#define SPC " \t\n"

/**
 @if en
 @brief Parse bigint syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_bigint_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_bigint_str()
 @else
 @brief 有理数の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_bigint_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_bigint_str()
 @endif
 */
func_t *func_bigint_script(func_t *f)
{
  strings *a=NULL;
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if(str_match(func_strings_at(f,0),"^-?%d+$",NULL,NULL)){ // Z
      g=func_bigint_str(func_strings_at(f,0),"1");
    }else if(str_match(func_strings_at(f,0),"^(-?%d+)$",NULL,NULL)){ // Z
      a=strings_split(func_strings_at(f,0),"()",NULL,NULL,SPC);
      if(strings_size(a)==1){ g=func_bigint_str(strings_at(a,0),"1"); }
    }else if(str_match(func_strings_at(f,0),"^-?%d+/%d+$",NULL,NULL)){ // Q
      a=strings_split(func_strings_at(f,0),"/",NULL,NULL,SPC);
      if(strings_size(a)==2){ g=func_bigint_str(strings_at(a,0),strings_at(a,1)); }
    }else if(str_match(func_strings_at(f,0),"^(-?%d+/%d+)$",NULL,NULL)){ // Q
      a=strings_split(func_strings_at(f,0),"/()",NULL,NULL,SPC);
      if(a->n==2){ g=func_bigint_str(strings_at(a,0),strings_at(a,1)); }
    }
  }
  if(g==NULL){ g=f; }else{ f=func_del(f); }
  a=strings_del(a);
  return g;
}

//////////////////////////////////////////////////////////

/**
 @if en
 @brief Print the bigint representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_bigint_print(f);
 @endcode
 @see bigint_print(), func_bigint_p()
 @else
 @brief 有理数を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_bigint_print(f);
 @endcode
 @see bigint_print(), func_bigint_p()
 @endif
 */
void func_bigint_print(func_t *f)
{
  bigint_print(func_bigint_p(f));
}

//////////////////////////////////////////////////////////

/**
 @if en
 @brief Construct bigint p.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_bigint_p_new(f);
 @endcode
 @see func_bigint_p_del(), bigint_allocate()
 @else
 @brief 有理数・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_bigint_p_new(f);
 @endcode
 @see func_bigint_p_del(), bigint_allocate()
 @endif
 */
void func_bigint_p_new(func_t *f)
{
  if(f->p.bi!=NULL){ func_bigint_p_del(f); }
  f->ptype=FUNC_P_BIGINT;
  f->p.bi=bigint_allocate();
}

/**
 @if en
 @brief Symbolic expressions: bigint p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_bigint_p_del(f);
 @endcode
 @see func_ptype(), bigint_free()
 @else
 @brief 数式処理の有理数・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_bigint_p_del(f);
 @endcode
 @see func_ptype(), bigint_free()
 @endif
 */
void func_bigint_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_BIGINT){ FUNC_ERROR_ARG1("func_bigint_p_del",f); }
  if(f->p.bi!=NULL){
    f->p.bi=bigint_free(f->p.bi);
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Symbolic expressions: bigint p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_bigint_p_clone(f, g);
 @endcode
 @see func_ptype(), func_bigint_p_del(), bigint_allocate_clone()
 @else
 @brief 数式処理の有理数・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_bigint_p_clone(f, g);
 @endcode
 @see func_ptype(), func_bigint_p_del(), bigint_allocate_clone()
 @endif
 */
void func_bigint_p_clone(func_t *f, func_t *g)
{
  if(func_ptype(g)!=FUNC_P_BIGINT){ FUNC_ERROR_ARG2("func_bigint_p_new",f,g); }
  if(f->p.bi!=NULL){ func_bigint_p_del(f); }
  f->ptype=FUNC_P_BIGINT;
  f->p.bi=bigint_allocate_clone(g->p.bi);
}

/**
 @if en
 @brief Access the bigint payload.
 @param[in] f Expression node f.
 @return Borrowed bigint *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.bi`.
 @code{.c}
 bigint * result = func_bigint_p(f);
 @endcode
 @see func_ptype()
 @else
 @brief 有理数の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する bigint *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.bi`。
 @code{.c}
 bigint * result = func_bigint_p(f);
 @endcode
 @see func_ptype()
 @endif
 */
bigint *func_bigint_p(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BIGINT){ FUNC_ERROR_ARG1("func_bigint_p",f); }
  return f->p.bi;
}

/////////////////////////////////////////////////////

/**
 @if en
 @brief Evaluate or simplify bigint.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = func_bigint_eval(f);
 @endcode
 @see func_is_bigint(), bigint_is_nan(), func_del(), bigint_is_inf(), bigint_is_zero()
 @else
 @brief 有理数を評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = func_bigint_eval(f);
 @endcode
 @see func_is_bigint(), bigint_is_nan(), func_del(), bigint_is_inf(), bigint_is_zero()
 @endif
 */
func_t *func_bigint_eval(func_t *f)
{
  if     (!func_is_bigint(f))      { FUNC_ERROR_ARG1("func_bigint_eval",f); }
  else if(bigint_is_nan(f->p.bi))  { f=func_del(f); return func_nan(); }
  else if(bigint_is_inf(f->p.bi))  { f=func_del(f); return func_inf(); }
  else if(bigint_is_zero(f->p.bi)) { f=func_del(f); return func_zero(); }
  else if(bigint_is_one(f->p.bi))  { f=func_del(f); return func_one(); }
  else                             { return f; }
}

/////////////////////////////////////////////////////

static char *__func_bigint="@Q";

/**
 @if en
 @brief Symbolic expressions: bigint.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `func_new(__func_bigint)`.
 @code{.c}
 func_t * result = func_bigint();
 @endcode
 @see func_bigint.c
 @else
 @brief 数式処理の有理数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `func_new(__func_bigint)`。
 @code{.c}
 func_t * result = func_bigint();
 @endcode
 @see func_bigint.c
 @endif
 */
func_t *func_bigint(void)
{
  return func_new(__func_bigint);
}

/**
 @if en
 @brief Symbolic expressions: bigint int.
 @param[in] num Argument `int num`.
 @param[in] den Argument `int den`.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `func_bigint_eval(f)`.
 @code{.c}
 func_t * result = func_bigint_int(num, den);
 @endcode
 @see func_new(), bigint_set_int()
 @else
 @brief 数式処理の有理数・整数。
 @param[in] num 引数 num（宣言の型を使用）。
 @param[in] den 引数 den（宣言の型を使用）。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `func_bigint_eval(f)`。
 @code{.c}
 func_t * result = func_bigint_int(num, den);
 @endcode
 @see func_new(), bigint_set_int()
 @endif
 */
func_t *func_bigint_int(int num, int den)
{
  func_t *f=NULL;
  f=func_new(__func_bigint);
  bigint_set_int(f->p.bi,num,den);
  return func_bigint_eval(f);
}

/**
 @if en
 @brief Symbolic expressions: bigint str.
 @param[in] num Argument `char *num`.
 @param[in] den Argument `char *den`.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `func_bigint_eval(f)`.
 @code{.c}
 func_t * result = func_bigint_str(num, den);
 @endcode
 @see func_new(), bigint_set_str()
 @else
 @brief 数式処理の有理数・文字列。
 @param[in] num 引数 num（宣言の型を使用）。
 @param[in] den 引数 den（宣言の型を使用）。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `func_bigint_eval(f)`。
 @code{.c}
 func_t * result = func_bigint_str(num, den);
 @endcode
 @see func_new(), bigint_set_str()
 @endif
 */
func_t *func_bigint_str(char *num, char *den)
{
  func_t *f=NULL;
  f=func_new(__func_bigint);
  bigint_set_str(f->p.bi,num,den);
  return func_bigint_eval(f);
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: bigint is integer.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `(func_is_bigint(f)&&bigint_is_integer(f->p.bi))`.
 @code{.c}
 int result = func_bigint_is_integer(f);
 @endcode
 @see func_is_bigint(), bigint_is_integer()
 @else
 @brief 数式処理の有理数・判定・整数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `(func_is_bigint(f)&&bigint_is_integer(f->p.bi))`。
 @code{.c}
 int result = func_bigint_is_integer(f);
 @endcode
 @see func_is_bigint(), bigint_is_integer()
 @endif
 */
int func_bigint_is_integer(func_t *f)
{
  return (func_is_bigint(f) && bigint_is_integer(f->p.bi));
}

/**
 @if en
 @brief Symbolic expressions: bigint sgn.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `bigint_sgn(f->p.bi)`.
 @code{.c}
 int result = func_bigint_sgn(f);
 @endcode
 @see func_bigint.c
 @else
 @brief 数式処理の有理数・符号。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `bigint_sgn(f->p.bi)`。
 @code{.c}
 int result = func_bigint_sgn(f);
 @endcode
 @see func_bigint.c
 @endif
 */
int func_bigint_sgn(func_t *f)
{
  return bigint_sgn(f->p.bi);
}

/**
 @if en
 @brief Symbolic expressions: bigint get si.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `bigint_get_si(f->p.bi)`.
 @code{.c}
 int result = func_bigint_get_si(f);
 @endcode
 @see func_bigint_is_integer()
 @else
 @brief 数式処理の有理数・取得・符号付き整数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `bigint_get_si(f->p.bi)`。
 @code{.c}
 int result = func_bigint_get_si(f);
 @endcode
 @see func_bigint_is_integer()
 @endif
 */
int func_bigint_get_si(func_t *f)
{
  if(!func_bigint_is_integer(f)){ FUNC_ERROR_ARG1("func_bigint_int",f); }
  return bigint_get_si(f->p.bi);
}

////////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for bigint.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_bigint)`.
 @code{.c}
 int result = func_is_bigint(f);
 @endcode
 @see func_bigint.c
 @else
 @brief 有理数かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_bigint)`。
 @code{.c}
 int result = func_is_bigint(f);
 @endcode
 @see func_bigint.c
 @endif
 */
int func_is_bigint(func_t *f)
{
  return func_is(f,__func_bigint);
}

/**
 @if en
 @brief Symbolic expressions: in bigint.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `(func_is_zero(f)||func_is_one(f)||func_is_bigint(f))`.
 @code{.c}
 int result = func_in_bigint(f);
 @endcode
 @see func_is_zero(), func_is_one(), func_is_bigint()
 @else
 @brief 数式処理の型変換可否・有理数。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `(func_is_zero(f)||func_is_one(f)||func_is_bigint(f))`。
 @code{.c}
 int result = func_in_bigint(f);
 @endcode
 @see func_is_zero(), func_is_one(), func_is_bigint()
 @endif
 */
int func_in_bigint(func_t *f)
{
  return (func_is_zero(f) || func_is_one(f) || func_is_bigint(f));
}

/**
 @if en
 @brief Symbolic expressions: bigint cast.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_bigint_cast(f);
 @endcode
 @see func_is_zero(), func_bigint(), bigint_set_zero(), func_is_one(), bigint_set_one()
 @else
 @brief 数式処理の有理数・型変換。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_bigint_cast(f);
 @endcode
 @see func_is_zero(), func_bigint(), bigint_set_zero(), func_is_one(), bigint_set_one()
 @endif
 */
func_t *func_bigint_cast(func_t *f)
{
  func_t *g=NULL;
  if     (func_is_zero(f))  { g=func_bigint(); bigint_set_zero(g->p.bi); }
  else if(func_is_one(f))   { g=func_bigint(); bigint_set_one(g->p.bi); }
  else if(func_is_bigint(f)){ g=FR(f); }
  f=func_del(f);
  return g;
}

////////////////////////////////////////////////////////

/**
 @if en
 @brief Compare bigint operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `value`.
 @code{.c}
 int result = func_bigint_cmp(f, g);
 @endcode
 @see func_in_bigint(), func_bigint_cast(), func_is_bigint(), bigint_cmp(), func_bigint_p()
 @else
 @brief 有理数を比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `value`。
 @code{.c}
 int result = func_bigint_cmp(f, g);
 @endcode
 @see func_in_bigint(), func_bigint_cast(), func_is_bigint(), bigint_cmp(), func_bigint_p()
 @endif
 */
int func_bigint_cmp(func_t *f, func_t *g)
{
  int value;
  func_t *a=NULL,*b=NULL;
  if(!func_in_bigint(f) || !func_in_bigint(g)){ FUNC_ERROR_ARG2("func_bigint_cmp",f,g); }
  a=func_bigint_cast(FR(f));
  b=func_bigint_cast(FR(g));
  if(!func_is_bigint(a) || !func_is_bigint(b)){ FUNC_ERROR_ARG2("func_bigint_cmp",f,g); }
  value=bigint_cmp(func_bigint_p(a),func_bigint_p(b));
  a=func_del(a);
  b=func_del(b);
  return value;
}

////////////////////////////////////////////////////////

// f=f1+f2
/**
 @if en
 @brief Evaluate `f1 + f2` (bigint add).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `func_bigint_eval(f)`.
 @code{.c}
 func_t * result = func_bigint_add(f1, f2);
 @endcode
 @see func_in_bigint(), func_bigint_cast(), func_is_bigint(), func_bigint(), bigint_add()
 @else
 @brief `f1 + f2` を計算（有理数・和）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `func_bigint_eval(f)`。
 @code{.c}
 func_t * result = func_bigint_add(f1, f2);
 @endcode
 @see func_in_bigint(), func_bigint_cast(), func_is_bigint(), func_bigint(), bigint_add()
 @endif
 */
func_t *func_bigint_add(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_bigint(f1) || !func_in_bigint(f2)){ FUNC_ERROR_ARG2("func_bigint_add",f1,f2); }
  a=func_bigint_cast(FR(f1));
  b=func_bigint_cast(FR(f2));
  if(!func_is_bigint(a) || !func_is_bigint(b)){ FUNC_ERROR_ARG2("func_bigint_add",f1,f2); }
  f=func_bigint();
  bigint_add(func_bigint_p(f),func_bigint_p(a),func_bigint_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_bigint_eval(f);
}

// f=f1-f2
/**
 @if en
 @brief Evaluate `f1 - f2` (bigint sub).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `func_bigint_eval(f)`.
 @code{.c}
 func_t * result = func_bigint_sub(f1, f2);
 @endcode
 @see func_in_bigint(), func_bigint_cast(), func_is_bigint(), func_bigint(), bigint_sub()
 @else
 @brief `f1 - f2` を計算（有理数・差）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `func_bigint_eval(f)`。
 @code{.c}
 func_t * result = func_bigint_sub(f1, f2);
 @endcode
 @see func_in_bigint(), func_bigint_cast(), func_is_bigint(), func_bigint(), bigint_sub()
 @endif
 */
func_t *func_bigint_sub(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_bigint(f1) || !func_in_bigint(f2)){ FUNC_ERROR_ARG2("func_bigint_sub",f1,f2); }
  a=func_bigint_cast(FR(f1));
  b=func_bigint_cast(FR(f2));
  if(!func_is_bigint(a) || !func_is_bigint(b)){ FUNC_ERROR_ARG2("func_bigint_sub",f1,f2); }
  f=func_bigint();
  bigint_sub(func_bigint_p(f),func_bigint_p(a),func_bigint_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_bigint_eval(f);
}

// f=f1*f2
/**
 @if en
 @brief Evaluate `f1 * f2` (bigint mul).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `func_bigint_eval(f)`.
 @code{.c}
 func_t * result = func_bigint_mul(f1, f2);
 @endcode
 @see func_in_bigint(), func_bigint_cast(), func_is_bigint(), func_bigint(), bigint_mul()
 @else
 @brief `f1 * f2` を計算（有理数・積）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `func_bigint_eval(f)`。
 @code{.c}
 func_t * result = func_bigint_mul(f1, f2);
 @endcode
 @see func_in_bigint(), func_bigint_cast(), func_is_bigint(), func_bigint(), bigint_mul()
 @endif
 */
func_t *func_bigint_mul(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_bigint(f1) || !func_in_bigint(f2)){ FUNC_ERROR_ARG2("func_bigint_mul",f1,f2); }
  a=func_bigint_cast(FR(f1));
  b=func_bigint_cast(FR(f2));
  if(!func_is_bigint(a) || !func_is_bigint(b)){ FUNC_ERROR_ARG2("func_bigint_mul",f1,f2); }
  f=func_bigint();
  bigint_mul(func_bigint_p(f),func_bigint_p(a),func_bigint_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_bigint_eval(f);
}

// f=f1/f2
/**
 @if en
 @brief Evaluate `f1 / f2` (bigint div).
 @param[in] f1 Transfer one owned reference.
 @param[in] f2 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `func_bigint_eval(f)`.
 @code{.c}
 func_t * result = func_bigint_div(f1, f2);
 @endcode
 @see func_in_bigint(), func_bigint_cast(), func_is_bigint(), func_bigint(), bigint_div()
 @else
 @brief `f1 / f2` を計算（有理数・商）。
 @param[in] f1 所有する参照を一つ渡す。
 @param[in] f2 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `func_bigint_eval(f)`。
 @code{.c}
 func_t * result = func_bigint_div(f1, f2);
 @endcode
 @see func_in_bigint(), func_bigint_cast(), func_is_bigint(), func_bigint(), bigint_div()
 @endif
 */
func_t *func_bigint_div(func_t *f1, func_t *f2)
{
  func_t *f=NULL,*a=NULL,*b=NULL;
  if(!func_in_bigint(f1) || !func_in_bigint(f2)){ FUNC_ERROR_ARG2("func_bigint_div",f1,f2); }
  a=func_bigint_cast(FR(f1));
  b=func_bigint_cast(FR(f2));
  if(!func_is_bigint(a) || !func_is_bigint(b)){ FUNC_ERROR_ARG2("func_bigint_div",f1,f2); }
  f=func_bigint();
  bigint_div(func_bigint_p(f),func_bigint_p(a),func_bigint_p(b));
  f1=func_del(f1);
  f2=func_del(f2);
  a=func_del(a);
  b=func_del(b);
  return func_bigint_eval(f);
}

// f=1/f1
/**
 @if en
 @brief Symbolic expressions: bigint inv.
 @param[in] f1 Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `func_bigint_eval(f)`.
 @code{.c}
 func_t * result = func_bigint_inv(f1);
 @endcode
 @see func_in_bigint(), func_bigint_cast(), func_is_bigint(), func_bigint(), bigint_inv()
 @else
 @brief 数式処理の有理数・逆数。
 @param[in] f1 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `func_bigint_eval(f)`。
 @code{.c}
 func_t * result = func_bigint_inv(f1);
 @endcode
 @see func_in_bigint(), func_bigint_cast(), func_is_bigint(), func_bigint(), bigint_inv()
 @endif
 */
func_t *func_bigint_inv(func_t *f1)
{
  func_t *f=NULL,*a=NULL;
  if(!func_in_bigint(f1)){ FUNC_ERROR_ARG1("func_bigint_inv",f1); }
  a=func_bigint_cast(FR(f1));
  if(!func_is_bigint(a)){ FUNC_ERROR_ARG1("func_bigint_inv",f1); }
  f=func_bigint();
  bigint_inv(func_bigint_p(f),func_bigint_p(a));
  f1=func_del(f1);
  a=func_del(a);
  return func_bigint_eval(f);
}

// g=f^p
/**
 @if en
 @brief Symbolic expressions: bigint pow n.
 @param[in] f Transfer one owned reference.
 @param[in] p Argument `int p`.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `func_one()`, `f`, `func_bigint_eval(g)`.
 @code{.c}
 func_t * result = func_bigint_pow_n(f, p);
 @endcode
 @see func_in_bigint(), func_del(), func_bigint_cast(), func_bigint(), bigint_pow_n()
 @else
 @brief 数式処理の有理数・べき・整数指数。
 @param[in] f 所有する参照を一つ渡す。
 @param[in] p 引数 p（宣言の型を使用）。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `func_one()`, `f`, `func_bigint_eval(g)`。
 @code{.c}
 func_t * result = func_bigint_pow_n(f, p);
 @endcode
 @see func_in_bigint(), func_del(), func_bigint_cast(), func_bigint(), bigint_pow_n()
 @endif
 */
func_t *func_bigint_pow_n(func_t *f, int p)
{
  func_t *g=NULL,*a=NULL;
  if(!func_in_bigint(f)){ FUNC_ERROR_ARG1("func_bigint_pow_n",f); }
  if(p==0){ f=func_del(f); return func_one(); }
  if(p==1){ return f; }
  a=func_bigint_cast(FR(f));
  g=func_bigint();  
  bigint_pow_n(func_bigint_p(g),func_bigint_p(a),p);
  f=func_del(f);
  a=func_del(a);
  return func_bigint_eval(g);
}

////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for bigint.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_BIGINT`, `type = FUNC_SCALAR`, `ptype = FUNC_P_BIGINT`, `eval = func_bigint_eval`, `print = func_bigint_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_bigint_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief bigint の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_BIGINT`, `type = FUNC_SCALAR`, `ptype = FUNC_P_BIGINT`, `eval = func_bigint_eval`, `print = func_bigint_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_bigint_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_bigint_new(void)
{
  func_t *f=func_builtin_new(__func_bigint);
  func_builtin_p(f)->order=FUNC_ORDER_BIGINT;
  func_builtin_p(f)->type=FUNC_SCALAR;
  func_builtin_p(f)->ptype=FUNC_P_BIGINT;
  func_builtin_p(f)->p_new=func_bigint_p_new;
  func_builtin_p(f)->p_del=func_bigint_p_del;
  func_builtin_p(f)->p_clone=func_bigint_p_clone;
  func_builtin_p(f)->p_cmp=func_bigint_cmp;
  func_builtin_p(f)->eval=func_bigint_eval;
  func_builtin_p(f)->print=func_bigint_print;
  return f;
}

//EOF
