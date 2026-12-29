/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"

///////////////////////////////////////////

/**
 @if en
 @brief Look up ptype for this operator.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = func_find_ptype(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @else
 @brief 演算子のデータ型を検索。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = func_find_ptype(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @endif
 */
int func_find_ptype(func_t *f) {
  func_t *g=NULL;
  if     (func_is_builtin(f)){ return FUNC_P_BUILTIN; }
  else if(func_is_list(f))   { return FUNC_P_NULL; }
  else if(func_is_table(f))  { return FUNC_P_NULL; }
  else if(func_is_strings(f)){ return FUNC_P_STRINGS; }
  else if(func_is_scope(f))  { return FUNC_P_NULL; }
  else if(func_is_def(f))    { return FUNC_P_DEF; }
  g=func_scope_find(0,func_op(f));
  if     (func_is_builtin(g)){ return func_builtin_ptype(g); }
  else if(func_is_def(g))    { return FUNC_P_NULL; }
  else                       { FUNC_ERROR_ARG1("func_find_ptype",f); }

}

/**
 @if en
 @brief Construct find p.
 @param[in] f Expression node f.
 @return Borrowed func_set_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_set_t * result = func_find_p_new(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @else
 @brief 検索・付加データを生成。
 @param[in] f 式ノード f。
 @return 借用する func_set_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set_t * result = func_find_p_new(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @endif
 */
func_set_t *func_find_p_new(func_t *f){
  func_t *g=NULL;
  if     (func_is_builtin(f)){ return func_builtin_p_new; }
  else if(func_is_list(f))   { return NULL; }
  else if(func_is_table(f))  { return NULL; }
  else if(func_is_strings(f)){ return func_strings_p_new; }
  else if(func_is_scope(f))  { return NULL; }
  else if(func_is_def(f))    { return func_def_p_new; }
  g=func_scope_find(0,func_op(f));
  if     (g==NULL)           { return NULL; }
  else if(func_is_builtin(g)){ return func_builtin_p_new_call(g); }
  else if(func_is_def(g))    { return NULL; }
  else                       { FUNC_ERROR_ARG1("func_find_p_new",f); }
}

/**
 @if en
 @brief Look up p del for this operator.
 @param[in] f Expression node f.
 @return Borrowed func_set_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_set_t * result = func_find_p_del(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @else
 @brief 演算子の付加データ・解放を検索。
 @param[in] f 式ノード f。
 @return 借用する func_set_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set_t * result = func_find_p_del(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @endif
 */
func_set_t *func_find_p_del(func_t *f){
  func_t *g=NULL;
  if     (func_is_builtin(f)){ return func_builtin_p_del; }
  else if(func_is_list(f))   { return NULL; }
  else if(func_is_table(f))  { return NULL; }
  else if(func_is_strings(f)){ return func_strings_p_del; }
  else if(func_is_scope(f))  { return NULL; }
  else if(func_is_def(f))    { return func_def_p_del; }
  g=func_scope_find(0,func_op(f));
  if     (g==NULL)           { return NULL; }
  else if(func_is_builtin(g)){ return func_builtin_p_del_call(g); }
  else if(func_is_def(g))    { return NULL; }
  else                       { FUNC_ERROR_ARG2("func_find_p_del",f,g); }
}

/**
 @if en
 @brief Look up p clone for this operator.
 @param[in] f Expression node f.
 @return Borrowed func_set2_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_set2_t * result = func_find_p_clone(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @else
 @brief 演算子の付加データ・複製を検索。
 @param[in] f 式ノード f。
 @return 借用する func_set2_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set2_t * result = func_find_p_clone(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @endif
 */
func_set2_t *func_find_p_clone(func_t *f)
{
  func_t *g=NULL;
  if     (func_is_builtin(f)){ return func_builtin_p_clone; }
  else if(func_is_list(f))   { return NULL; }
  else if(func_is_table(f))  { return NULL; }
  else if(func_is_strings(f)){ return func_strings_p_clone; }
  else if(func_is_scope(f))  { return NULL; }
  else if(func_is_def(f))    { return func_def_p_clone; }
  g=func_scope_find(0,func_op(f));
  if     (g==NULL)           { return NULL; }
  else if(func_is_builtin(g)){ return func_builtin_p_clone_call(g); }
  else if(func_is_def(g))    { return NULL; }
  else                       { FUNC_ERROR_ARG1("func_find_p_clone",f); }
}

/**
 @if en
 @brief Look up p cmp for this operator.
 @param[in] f Expression node f.
 @return Borrowed func_cmp_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_cmp_t * result = func_find_p_cmp(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @else
 @brief 演算子の付加データ・比較を検索。
 @param[in] f 式ノード f。
 @return 借用する func_cmp_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_cmp_t * result = func_find_p_cmp(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @endif
 */
func_cmp_t *func_find_p_cmp(func_t *f)
{
  func_t *g=NULL;
  if     (func_is_builtin(f)){ return func_builtin_p_cmp; }
  else if(func_is_list(f))   { return NULL; }
  else if(func_is_table(f))  { return NULL; }
  else if(func_is_strings(f)){ return func_strings_p_cmp; }
  else if(func_is_scope(f))  { return NULL; }
  else if(func_is_def(f))    { return func_def_p_cmp; }
  g=func_scope_find(0,func_op(f));
  if     (func_is_builtin(g)){ return func_builtin_cmp_call(g); }
  else if(func_is_def(g))    { return NULL; }
  else                       { FUNC_ERROR_ARG1("func_find_p_cmp",f); }
}

/**
 @if en
 @brief Evaluate or simplify find.
 @param[in] f Expression node f.
 @return Borrowed func_arg1_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `NULL`, `func_list_eval`, `func_builtin_eval_call(g)`, `func_def_any_eval`.
 @code{.c}
 func_arg1_t * result = func_find_eval(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @else
 @brief 検索を評価・簡約。
 @param[in] f 式ノード f。
 @return 借用する func_arg1_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `NULL`, `func_list_eval`, `func_builtin_eval_call(g)`, `func_def_any_eval`。
 @code{.c}
 func_arg1_t * result = func_find_eval(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @endif
 */
func_arg1_t *func_find_eval(func_t *f)
{
  func_t *g=NULL;
  if     (func_is_builtin(f)){ return NULL; }
  else if(func_is_list(f))   { return func_list_eval; }
  else if(func_is_table(f))  { return NULL; }
  else if(func_is_strings(f)){ return NULL; }
  else if(func_is_scope(f))  { return NULL; }
  else if(func_is_def(f))    { return NULL; }
  g=func_scope_find(0,func_op(f));
  if     (g==NULL)           { return NULL; }
  else if(func_is_builtin(g)){ return func_builtin_eval_call(g); }
  else if(func_is_def(g))    { return func_def_any_eval; }
  else                       { FUNC_ERROR_ARG1("func_find_eval",f); }
}

/**
 @if en
 @brief Look up print for this operator.
 @param[in] f Expression node f.
 @return Borrowed func_set_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_set_t * result = func_find_print(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @else
 @brief 演算子の表示を検索。
 @param[in] f 式ノード f。
 @return 借用する func_set_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set_t * result = func_find_print(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @endif
 */
func_set_t *func_find_print(func_t *f)
{
  func_t *g=NULL;
  if     (func_is_builtin(f)){ return func_builtin_print; }
  else if(func_is_list(f))   { return func_list_print; }
  else if(func_is_table(f))  { return func_print_table; }
  else if(func_is_strings(f)){ return func_strings_print; }
  else if(func_is_scope(f))  { return func_print_scope; }
  else if(func_is_def(f))    { return func_def_print; }
  g=func_scope_find(0,func_op(f));
  if     (g==NULL)           { return NULL; }
  else if(func_is_builtin(g)){ return func_builtin_print_call(g); }
  else if(func_is_def(g))    { return NULL; }
  else                       { FUNC_ERROR_ARG1("func_find_print",f); }
}

/**
 @if en
 @brief Look up amin for this operator.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = func_find_amin(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @else
 @brief 演算子の最小引数数を検索。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = func_find_amin(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @endif
 */
int func_find_amin(func_t *f)
{
  func_t *g=NULL;
  if     (func_is_builtin(f)){ return 0; }
  else if(func_is_list(f))   { return 0; }
  else if(func_is_table(f))  { return 0; }
  else if(func_is_strings(f)){ return 0; }
  else if(func_is_scope(f))  { return 3; }
  else if(func_is_def(f))    { return 1; }
  g=func_scope_find(0,func_op(f));
  if     (func_is_builtin(g)){ return func_builtin_amin(g); }
  else if(func_is_def(g))    { return func_def_amin(g); }
  else                       { FUNC_ERROR_ARG1("func_find_amin",f); }
}

/**
 @if en
 @brief Look up amax for this operator.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = func_find_amax(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @else
 @brief 演算子の最大引数数を検索。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = func_find_amax(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @endif
 */
int func_find_amax(func_t *f)
{
  func_t *g=NULL;
  if     (func_is_builtin(f)){ return 0; }
  else if(func_is_list(f))   { return FUNC_NOLIMIT; }
  else if(func_is_table(f))  { return FUNC_NOLIMIT; }
  else if(func_is_strings(f)){ return 0; }
  else if(func_is_scope(f))  { return 3; }
  else if(func_is_def(f))    { return 1; }
  g=func_scope_find(0,func_op(f));
  if     (func_is_builtin(g)){ return func_builtin_amax(g); }
  else if(func_is_def(g))    { return func_def_amax(g); }
  else                       { FUNC_ERROR_ARG1("func_find_amax",f); }
}

/**
 @if en
 @brief Look up order for this operator.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = func_find_order(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @else
 @brief 演算子の順序を検索。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = func_find_order(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @endif
 */
int func_find_order(func_t *f)
{
  func_t *g=NULL;
  if     (func_is_builtin(f)){ return FUNC_ORDER_BUILTIN; }
  else if(func_is_list(f))   { return FUNC_ORDER_LIST; }
  else if(func_is_table(f))  { return FUNC_ORDER_TABLE; }
  else if(func_is_strings(f)){ return FUNC_ORDER_STRINGS; }
  else if(func_is_scope(f))  { return FUNC_ORDER_SCOPE; }
  else if(func_is_def(f))    { return FUNC_ORDER_DEF; }
  g=func_scope_find(0,func_op(f));
  if     (func_is_builtin(g)){ return func_builtin_order(g); }
  else if(func_is_def(g))    { return FUNC_ORDER_DEFAULT; }
  else                       { FUNC_ERROR_ARG1("func_find_order",f); }
}

/**
 @if en
 @brief Look up type for this operator.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `FUNC_SCALAR_NO`, `func_builtin_type(g)`.
 @code{.c}
 int result = func_find_type(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @else
 @brief 演算子の型を検索。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `FUNC_SCALAR_NO`, `func_builtin_type(g)`。
 @code{.c}
 int result = func_find_type(f);
 @endcode
 @see func_is_builtin(), func_is_list(), func_is_table(), func_is_strings(), func_is_scope()
 @endif
 */
int func_find_type(func_t *f)
{
  func_t *g=NULL;
  if     (func_is_builtin(f)){ return FUNC_SCALAR_NO; }
  else if(func_is_list(f))   { return FUNC_SCALAR_NO; }
  else if(func_is_table(f))  { return FUNC_SCALAR_NO; }
  else if(func_is_strings(f)){ return FUNC_SCALAR_NO; }
  else if(func_is_scope(f))  { return FUNC_SCALAR_NO; }
  else if(func_is_def(f))    { return FUNC_SCALAR_NO; }
  g=func_scope_find(0,func_op(f));
  if     (func_is_builtin(g)){ return func_builtin_type(g); }
  else if(func_is_def(g))    { return FUNC_SCALAR_NO; }
  else                       { FUNC_ERROR_ARG1("func_find_type",f); }
}

//EOF
