/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<inttypes.h>
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"


////////////////////////////////////////

#define SPC " \t\n"
#define BLK0 "({["
#define BLK1 ")}]"

/**
 @if en
 @brief Parse builtin syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_builtin_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_scope_find()
 @else
 @brief 組込み演算子の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_builtin_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_scope_find()
 @endif
 */
func_t *func_builtin_script(func_t *f)
{
  int i;
  strings *a=NULL,*b=NULL;
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if(str_match(func_strings_at(f,0),"^%A%I*$",BLK0,BLK1)){
      // f
      g=func_scope_find(0,func_strings_at(f,0));
      if(func_is_builtin(g) && func_builtin_name(g)!=NULL){
	g=func_new(func_builtin_name(g));
	if(func_find_amin(g)!=0){ g=func_del(g); }
      }else{ g=NULL; }
    }else if(str_match(func_strings_at(f,0),"^%A%I*(%m+)$",BLK0,BLK1)){
      // f(.....) 
      a=strings_split_mask(func_strings_at(f,0),BLK0,BLK1,SPC);
      if(strings_size(a)==2){
	g=func_scope_find(0,strings_at(a,0));
	b=strings_split(strings_at(a,1),",",BLK0,BLK1,SPC);
	if(func_is_builtin(g) && func_builtin_name(g)!=NULL && char_eq(func_builtin_name(g),"begin")){
	  g=func_begin(func_strings_strings(b));
	}else if(func_is_builtin(g) && func_builtin_name(g)!=NULL){
	  g=func_new(func_builtin_name(g));
	  if(func_find_amin(g)<=strings_size(b) && (strings_size(b)<=func_find_amax(g) || func_find_amax(g)!=FUNC_NOLIMIT)){
	    for(i=0; i<strings_size(b); i++){
	      if(func_asize(g)<=i+1){ func_a_resize(g,i+1); }
	      func_aset(g,i,func_script(strings_at(b,i)));
	    }
	  }else{ g=func_del(g); }
	}else{ g=NULL; }
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=func_del(f); }
  a=strings_del(a);
  b=strings_del(b);
  return g;
}


/////////////////////////////////////////////////////////////

static char *__func_builtin="@B";

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for builtin.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_BUILTIN`, `ptype = FUNC_P_BUILTIN`, `print = func_builtin_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_builtin_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief builtin の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_BUILTIN`, `ptype = FUNC_P_BUILTIN`, `print = func_builtin_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_builtin_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_builtin_new(void)
{
  func_t *f=func_builtin_new(__func_builtin);
  func_builtin_p(f)->order=FUNC_ORDER_BUILTIN;
  func_builtin_p(f)->ptype=FUNC_P_BUILTIN;
  func_builtin_p(f)->p_new=func_builtin_p_new;
  func_builtin_p(f)->p_del=func_builtin_p_del;
  func_builtin_p(f)->p_clone=func_builtin_p_clone;
  func_builtin_p(f)->p_cmp=func_builtin_p_cmp;
  func_builtin_p(f)->print=func_builtin_print;
  return f;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for builtin.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_builtin)`.
 @code{.c}
 int result = func_is_builtin(f);
 @endcode
 @see func_builtin.c
 @else
 @brief 組込み演算子かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_builtin)`。
 @code{.c}
 int result = func_is_builtin(f);
 @endcode
 @see func_builtin.c
 @endif
 */
int func_is_builtin(func_t *f)
{
  return func_is(f,__func_builtin);
}

/**
 @if en
 @brief Construct builtin.
 @param[in] name Lookup or registration name.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_builtin_new(name);
 @endcode
 @see func_new(), char_new()
 @else
 @brief 組込み演算子を生成。
 @param[in] name 検索名または登録名。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_builtin_new(name);
 @endcode
 @see func_new(), char_new()
 @endif
 */
func_t *func_builtin_new(char *name)
{
  func_t *f=NULL;
  f=func_new(__func_builtin);
  f->p.builtin->name=char_new(name," \t\n");
  return f;
}

/**
 @if en
 @brief Construct builtin p.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_builtin_p_new(f);
 @endcode
 @see func_builtin_p_del(), func_builtin_struct_new()
 @else
 @brief 組込み演算子・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_builtin_p_new(f);
 @endcode
 @see func_builtin_p_del(), func_builtin_struct_new()
 @endif
 */
void func_builtin_p_new(func_t *f)
{
  if(f->p.builtin!=NULL){ func_builtin_p_del(f); }
  f->ptype=FUNC_P_BUILTIN;
  f->p.builtin=func_builtin_struct_new();
}

/**
 @if en
 @brief Symbolic expressions: builtin p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_builtin_p_del(f);
 @endcode
 @see func_ptype(), func_builtin_struct_del()
 @else
 @brief 数式処理の組込み演算子・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_builtin_p_del(f);
 @endcode
 @see func_ptype(), func_builtin_struct_del()
 @endif
 */
void func_builtin_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_BUILTIN){ FUNC_ERROR_ARG1("func_builtin_p_del",f); }
  if(f->p.builtin!=NULL){
    f->p.builtin=func_builtin_struct_del(f->p.builtin);
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Symbolic expressions: builtin p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_builtin_p_clone(f, g);
 @endcode
 @see func_ptype(), func_builtin_p_del(), func_builtin_struct_new(), char_new()
 @else
 @brief 数式処理の組込み演算子・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_builtin_p_clone(f, g);
 @endcode
 @see func_ptype(), func_builtin_p_del(), func_builtin_struct_new(), char_new()
 @endif
 */
void func_builtin_p_clone(func_t *f, func_t *g)
{
  if(func_ptype(g)!=FUNC_P_BUILTIN){ FUNC_ERROR_ARG2("func_builtin_p_clone",f,g); }
  if(f->p.builtin!=NULL){ func_builtin_p_del(f); }
  f->ptype=FUNC_P_BUILTIN;
  f->p.builtin=func_builtin_struct_new();
  (*(f->p.builtin))=(*(g->p.builtin));
  f->p.builtin->name=char_new(g->p.builtin->name," \t\n");
}

//////////////////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Compare builtin p operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `char_cmp(f->p.builtin->name,g->p.builtin->name)`.
 @code{.c}
 int result = func_builtin_p_cmp(f, g);
 @endcode
 @see func_ptype()
 @else
 @brief 組込み演算子付加データを比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `char_cmp(f->p.builtin->name,g->p.builtin->name)`。
 @code{.c}
 int result = func_builtin_p_cmp(f, g);
 @endcode
 @see func_ptype()
 @endif
 */
int func_builtin_p_cmp(func_t *f, func_t *g)
{
  if(f==NULL || g==NULL || func_ptype(f)!=FUNC_P_BUILTIN || func_ptype(g)!=FUNC_P_BUILTIN || f->p.builtin==NULL || g->p.builtin==NULL){ FUNC_ERROR_ARG2("func_builtin_cmp",f,g); }
  return char_cmp(f->p.builtin->name,g->p.builtin->name);
}
////////////////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Access the builtin payload.
 @param[in] f Expression node f.
 @return Borrowed func_builtin_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin`.
 @code{.c}
 func_builtin_t * result = func_builtin_p(f);
 @endcode
 @see func_ptype()
 @else
 @brief 組込み演算子の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する func_builtin_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin`。
 @code{.c}
 func_builtin_t * result = func_builtin_p(f);
 @endcode
 @see func_ptype()
 @endif
 */
func_builtin_t *func_builtin_p(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN){ FUNC_ERROR_ARG1("func_builtin_p",f); }
  return f->p.builtin;
}

/**
 @if en
 @brief Symbolic expressions: builtin name.
 @param[in] f Expression node f.
 @return Borrowed char *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin->name`.
 @code{.c}
 char * result = func_builtin_name(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の組込み演算子・名前。
 @param[in] f 式ノード f。
 @return 借用する char *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin->name`。
 @code{.c}
 char * result = func_builtin_name(f);
 @endcode
 @see func_ptype()
 @endif
 */
char *func_builtin_name(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("func_builtin_name",f); }
  return f->p.builtin->name;
}

/**
 @if en
 @brief Symbolic expressions: builtin order.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin->order`.
 @code{.c}
 int result = func_builtin_order(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の組込み演算子・順序。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin->order`。
 @code{.c}
 int result = func_builtin_order(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_builtin_order(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("func_builtin_order",f); }
  return f->p.builtin->order;
}

/**
 @if en
 @brief Symbolic expressions: builtin amin.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin->amin`.
 @code{.c}
 int result = func_builtin_amin(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の組込み演算子・最小引数数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin->amin`。
 @code{.c}
 int result = func_builtin_amin(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_builtin_amin(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("func_builtin_amin",f); }
  return f->p.builtin->amin;
}

/**
 @if en
 @brief Symbolic expressions: builtin amax.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin->amax`.
 @code{.c}
 int result = func_builtin_amax(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の組込み演算子・最大引数数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin->amax`。
 @code{.c}
 int result = func_builtin_amax(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_builtin_amax(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("func_builtin_amax",f); }
  return f->p.builtin->amax;
}

/**
 @if en
 @brief Symbolic expressions: builtin type.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin->type`.
 @code{.c}
 int result = func_builtin_type(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の組込み演算子・型。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin->type`。
 @code{.c}
 int result = func_builtin_type(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_builtin_type(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("func_builtin_type",f); }
  return f->p.builtin->type;
}

/**
 @if en
 @brief Symbolic expressions: builtin ptype.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin->ptype`.
 @code{.c}
 int result = func_builtin_ptype(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の組込み演算子・データ型。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin->ptype`。
 @code{.c}
 int result = func_builtin_ptype(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_builtin_ptype(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("func_builtin_p_p",f); }
  return f->p.builtin->ptype;
}

/**
 @if en
 @brief Symbolic expressions: builtin p new call.
 @param[in] f Expression node f.
 @return Borrowed func_set_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin->p_new`.
 @code{.c}
 func_set_t * result = func_builtin_p_new_call(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の組込み演算子・付加データ・生成・コールバック。
 @param[in] f 式ノード f。
 @return 借用する func_set_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin->p_new`。
 @code{.c}
 func_set_t * result = func_builtin_p_new_call(f);
 @endcode
 @see func_ptype()
 @endif
 */
func_set_t *func_builtin_p_new_call(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("func_builtin_p_new_call",f); }
  return f->p.builtin->p_new;
}

/**
 @if en
 @brief Symbolic expressions: builtin p del call.
 @param[in] f Expression node f.
 @return Borrowed func_set_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin->p_del`.
 @code{.c}
 func_set_t * result = func_builtin_p_del_call(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の組込み演算子・付加データ・解放・コールバック。
 @param[in] f 式ノード f。
 @return 借用する func_set_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin->p_del`。
 @code{.c}
 func_set_t * result = func_builtin_p_del_call(f);
 @endcode
 @see func_ptype()
 @endif
 */
func_set_t *func_builtin_p_del_call(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("func_builtin_p_del_call",f); }
  return f->p.builtin->p_del;
}

/**
 @if en
 @brief Symbolic expressions: builtin p clone call.
 @param[in] f Expression node f.
 @return Borrowed func_set2_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin->p_clone`.
 @code{.c}
 func_set2_t * result = func_builtin_p_clone_call(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の組込み演算子・付加データ・複製・コールバック。
 @param[in] f 式ノード f。
 @return 借用する func_set2_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin->p_clone`。
 @code{.c}
 func_set2_t * result = func_builtin_p_clone_call(f);
 @endcode
 @see func_ptype()
 @endif
 */
func_set2_t *func_builtin_p_clone_call(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("func_builtin_p_clone_call",f); }
  return f->p.builtin->p_clone;
}

/**
 @if en
 @brief Symbolic expressions: builtin eval call.
 @param[in] f Expression node f.
 @return Borrowed func_arg1_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin->eval`.
 @code{.c}
 func_arg1_t * result = func_builtin_eval_call(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の組込み演算子・評価・コールバック。
 @param[in] f 式ノード f。
 @return 借用する func_arg1_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin->eval`。
 @code{.c}
 func_arg1_t * result = func_builtin_eval_call(f);
 @endcode
 @see func_ptype()
 @endif
 */
func_arg1_t *func_builtin_eval_call(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("func_builtin_eval_call",f); }
  return f->p.builtin->eval;
}

/**
 @if en
 @brief Symbolic expressions: builtin print call.
 @param[in] f Expression node f.
 @return Borrowed func_set_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin->print`.
 @code{.c}
 func_set_t * result = func_builtin_print_call(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の組込み演算子・表示・コールバック。
 @param[in] f 式ノード f。
 @return 借用する func_set_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin->print`。
 @code{.c}
 func_set_t * result = func_builtin_print_call(f);
 @endcode
 @see func_ptype()
 @endif
 */
func_set_t *func_builtin_print_call(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("func_builtin_print_call",f); }
  return f->p.builtin->print;
}

/**
 @if en
 @brief Symbolic expressions: builtin cmp call.
 @param[in] f Expression node f.
 @return Borrowed func_cmp_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.builtin->p_cmp`.
 @code{.c}
 func_cmp_t * result = func_builtin_cmp_call(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の組込み演算子・比較・コールバック。
 @param[in] f 式ノード f。
 @return 借用する func_cmp_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.builtin->p_cmp`。
 @code{.c}
 func_cmp_t * result = func_builtin_cmp_call(f);
 @endcode
 @see func_ptype()
 @endif
 */
func_cmp_t *func_builtin_cmp_call(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("func_builtin_cmp_call",f); }
  return f->p.builtin->p_cmp;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Construct builtin struct.
 @return Release with func_builtin_struct_del().
 @details Return expressions include `builtin`.
 @code{.c}
 func_builtin_t * result = func_builtin_struct_new();
 @endcode
 @see func_builtin.c
 @else
 @brief 組込み演算子・構造体を生成。
 @return func_builtin_struct_del() で解放する。
 @details 戻り式の例は `builtin`。
 @code{.c}
 func_builtin_t * result = func_builtin_struct_new();
 @endcode
 @see func_builtin.c
 @endif
 */
func_builtin_t *func_builtin_struct_new(void)
{
  func_builtin_t *builtin=NULL;
  builtin=(func_builtin_t*)malloc(sizeof(func_builtin_t)*1);
  builtin->name=NULL;
  builtin->order=FUNC_ORDER_DEFAULT;
  builtin->amin=0;
  builtin->amax=0;
  builtin->type=FUNC_SCALAR_NO;
  builtin->ptype=FUNC_P_NULL;
  builtin->p_new=NULL;
  builtin->p_del=NULL;
  builtin->p_clone=NULL;
  builtin->p_cmp=NULL;
  builtin->eval=NULL;
  builtin->print=NULL;
  return builtin;
}

/**
 @if en
 @brief Symbolic expressions: builtin struct del.
 @param[in] builtin Argument `func_builtin_t *builtin`.
 @return NULL.
 @details Return expressions include `NULL`.
 @code{.c}
 func_builtin_t * result = func_builtin_struct_del(builtin);
 @endcode
 @see char_del()
 @else
 @brief 数式処理の組込み演算子・構造体・解放。
 @param[in] builtin 引数 builtin（宣言の型を使用）。
 @return NULL。
 @details 戻り式の例は `NULL`。
 @code{.c}
 func_builtin_t * result = func_builtin_struct_del(builtin);
 @endcode
 @see char_del()
 @endif
 */
func_builtin_t *func_builtin_struct_del(func_builtin_t *builtin)
{
  if(builtin!=NULL){
    builtin->name=char_del(builtin->name);
    free(builtin);
  }
  return NULL;
}


/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Print the builtin representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_builtin_print(f);
 @endcode
 @see func_builtin_name(), func_builtin_amin(), func_builtin_amax(), func_builtin_order(), func_builtin_type()
 @else
 @brief 組込み演算子を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_builtin_print(f);
 @endcode
 @see func_builtin_name(), func_builtin_amin(), func_builtin_amax(), func_builtin_order(), func_builtin_type()
 @endif
 */
void func_builtin_print(func_t *f)
{
  int i;
  void *p=NULL;
  char *ptype[]= { "FUNC_P_NULL", "FUNC_P_BUILTIN", "FUNC_P_DEF", "FUNC_P_POWER",
		   "FUNC_P_BIGINT", "FUNC_P_REAL", "FUNC_P_COMPLEX", "FUNC_P_STRINGS",
		   "FUNC_P_VAR", "FUNC_P_IVEC", "FUNC_P_RVEC", "FUNC_P_CVEC", "FUNC_P_RMAT", "FUNC_P_CMAT" };
  
  printf("%s",func_builtin_name(f));
  if(!(func_builtin_amin(f)==0 && func_builtin_amax(f)==0)){
    printf("(");
    for(i=0; i<MAX2(func_builtin_amin(f),func_builtin_amax(f)); i++){
      if(i!=0){ if(i==func_builtin_amin(f)){ printf(";"); }else{ printf(","); } }
      printf("#%d",i);
    }
    if(func_builtin_amax(f)<0){
      if(func_builtin_amin(f)>0){ printf(","); }
      printf("...");
    }
    printf(")");
  }
  printf("=built-in operator,");
  if(func_builtin_order(f)<0){ printf(" order=any"); }
  else                       { printf(" order=%d",func_builtin_order(f)); }  
  if     (func_builtin_type(f)==FUNC_SCALAR_NO)    { printf(" type=scalar_no"); }
  else if(func_builtin_type(f)==FUNC_SCALAR)       { printf(" type=scalar"); }
  else if(func_builtin_type(f)==FUNC_SCALAR_DEPEND){ printf(" type=scalar_depend"); }
  else if(func_builtin_type(f)==FUNC_COMMAND)      { printf(" type=command"); }
  else                                             { printf(" type=%d",func_builtin_type(f)); }
  if(func_builtin_ptype(f)<=FUNC_P_NULL || func_builtin_ptype(f)>=FUNC_P_SIZE){ printf(" p=no"); }
  else{ printf(" p=%s",ptype[func_builtin_ptype(f)]); }
  if(func_builtin_ptype(f)!=FUNC_P_NULL){
    p=(void*)func_builtin_p_new_call(f);   printf(" p_new=0x%" PRIxPTR, (uintptr_t)p);
    p=(void*)func_builtin_p_del_call(f);   printf(" p_del=0x%" PRIxPTR, (uintptr_t)p);
    p=(void*)func_builtin_p_clone_call(f); printf(" p_clone=0x%" PRIxPTR, (uintptr_t)p);
  }
  p=(void*)func_builtin_eval_call(f);    printf(" eval=0x%" PRIxPTR, (uintptr_t)p);
  p=(void*)func_builtin_print_call(f);   printf(" print=0x%" PRIxPTR, (uintptr_t)p);
}


//EOF
