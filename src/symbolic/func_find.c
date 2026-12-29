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
 @return Payload type identifier, or FUNC_P_NULL for operators without a payload.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_find_ptype(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @else
 @brief 演算子のデータ型を検索。
 @param[in] f 式ノード f。
 @return 付加データの型を表す値。付加データを持たない演算子は FUNC_P_NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_find_ptype(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @endif
 */
int libis_func_find_ptype(func_t *f) {
  func_t *g=NULL;
  if     (libis_func_is_builtin(f)){ return FUNC_P_BUILTIN; }
  else if(libis_func_is_list(f))   { return FUNC_P_NULL; }
  else if(libis_func_is_table(f))  { return FUNC_P_NULL; }
  else if(libis_func_is_strings(f)){ return FUNC_P_STRINGS; }
  else if(libis_func_is_scope(f))  { return FUNC_P_NULL; }
  else if(libis_func_is_def(f))    { return FUNC_P_DEF; }
  g=libis_func_scope_find(0,libis_func_op(f));
  if     (libis_func_is_builtin(g)){ return libis_func_builtin_ptype(g); }
  else if(libis_func_is_def(g))    { return FUNC_P_NULL; }
  else                       { FUNC_ERROR_ARG1("libis_func_find_ptype",f); }

}

/**
 @if en
 @brief Look up the callback for payload initialization without invoking it.
 @param[in] f Expression node f.
 @return Function pointer, or NULL if no callback applies.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_set_t * result = libis_func_find_p_new(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @else
 @brief 付加データの初期化に使う関数を検索する。関数自体は呼び出さない。
 @param[in] f 式ノード f。
 @return 該当する関数へのポインタ。該当しない場合は NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set_t * result = libis_func_find_p_new(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @endif
 */
func_set_t *libis_func_find_p_new(func_t *f){
  func_t *g=NULL;
  if     (libis_func_is_builtin(f)){ return libis_func_builtin_p_new; }
  else if(libis_func_is_list(f))   { return NULL; }
  else if(libis_func_is_table(f))  { return NULL; }
  else if(libis_func_is_strings(f)){ return libis_func_strings_p_new; }
  else if(libis_func_is_scope(f))  { return NULL; }
  else if(libis_func_is_def(f))    { return libis_func_def_p_new; }
  g=libis_func_scope_find(0,libis_func_op(f));
  if     (g==NULL)           { return NULL; }
  else if(libis_func_is_builtin(g)){ return libis_func_builtin_p_new_call(g); }
  else if(libis_func_is_def(g))    { return NULL; }
  else                       { FUNC_ERROR_ARG1("libis_func_find_p_new",f); }
}

/**
 @if en
 @brief Look up the callback for payload deletion without invoking it.
 @param[in] f Expression node f.
 @return Function pointer, or NULL if no callback applies.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_set_t * result = libis_func_find_p_del(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @else
 @brief 付加データの解放に使う関数を検索する。関数自体は呼び出さない。
 @param[in] f 式ノード f。
 @return 該当する関数へのポインタ。該当しない場合は NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set_t * result = libis_func_find_p_del(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @endif
 */
func_set_t *libis_func_find_p_del(func_t *f){
  func_t *g=NULL;
  if     (libis_func_is_builtin(f)){ return libis_func_builtin_p_del; }
  else if(libis_func_is_list(f))   { return NULL; }
  else if(libis_func_is_table(f))  { return NULL; }
  else if(libis_func_is_strings(f)){ return libis_func_strings_p_del; }
  else if(libis_func_is_scope(f))  { return NULL; }
  else if(libis_func_is_def(f))    { return libis_func_def_p_del; }
  g=libis_func_scope_find(0,libis_func_op(f));
  if     (g==NULL)           { return NULL; }
  else if(libis_func_is_builtin(g)){ return libis_func_builtin_p_del_call(g); }
  else if(libis_func_is_def(g))    { return NULL; }
  else                       { FUNC_ERROR_ARG2("libis_func_find_p_del",f,g); }
}

/**
 @if en
 @brief Look up the callback for payload copying without invoking it.
 @param[in] f Expression node f.
 @return Function pointer, or NULL if no callback applies.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_set2_t * result = libis_func_find_p_clone(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @else
 @brief 付加データの複製に使う関数を検索する。関数自体は呼び出さない。
 @param[in] f 式ノード f。
 @return 該当する関数へのポインタ。該当しない場合は NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set2_t * result = libis_func_find_p_clone(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @endif
 */
func_set2_t *libis_func_find_p_clone(func_t *f)
{
  func_t *g=NULL;
  if     (libis_func_is_builtin(f)){ return libis_func_builtin_p_clone; }
  else if(libis_func_is_list(f))   { return NULL; }
  else if(libis_func_is_table(f))  { return NULL; }
  else if(libis_func_is_strings(f)){ return libis_func_strings_p_clone; }
  else if(libis_func_is_scope(f))  { return NULL; }
  else if(libis_func_is_def(f))    { return libis_func_def_p_clone; }
  g=libis_func_scope_find(0,libis_func_op(f));
  if     (g==NULL)           { return NULL; }
  else if(libis_func_is_builtin(g)){ return libis_func_builtin_p_clone_call(g); }
  else if(libis_func_is_def(g))    { return NULL; }
  else                       { FUNC_ERROR_ARG1("libis_func_find_p_clone",f); }
}

/**
 @if en
 @brief Look up the callback for payload comparison without invoking it.
 @param[in] f Expression node f.
 @return Function pointer, or NULL if no callback applies.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_cmp_t * result = libis_func_find_p_cmp(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @else
 @brief 付加データの比較に使う関数を検索する。関数自体は呼び出さない。
 @param[in] f 式ノード f。
 @return 該当する関数へのポインタ。該当しない場合は NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_cmp_t * result = libis_func_find_p_cmp(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @endif
 */
func_cmp_t *libis_func_find_p_cmp(func_t *f)
{
  func_t *g=NULL;
  if     (libis_func_is_builtin(f)){ return libis_func_builtin_p_cmp; }
  else if(libis_func_is_list(f))   { return NULL; }
  else if(libis_func_is_table(f))  { return NULL; }
  else if(libis_func_is_strings(f)){ return libis_func_strings_p_cmp; }
  else if(libis_func_is_scope(f))  { return NULL; }
  else if(libis_func_is_def(f))    { return libis_func_def_p_cmp; }
  g=libis_func_scope_find(0,libis_func_op(f));
  if     (libis_func_is_builtin(g)){ return libis_func_builtin_p_cmp_call(g); }
  else if(libis_func_is_def(g))    { return NULL; }
  else                       { FUNC_ERROR_ARG1("libis_func_find_p_cmp",f); }
}

/**
 @if en
 @brief Look up the callback for expression evaluation without invoking it.
 @param[in] f Expression node f.
 @return Function pointer, or NULL if no callback applies.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_arg1_t * result = libis_func_find_eval(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @else
 @brief 式の評価に使う関数を検索する。関数自体は呼び出さない。
 @param[in] f 式ノード f。
 @return 該当する関数へのポインタ。該当しない場合は NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_arg1_t * result = libis_func_find_eval(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @endif
 */
func_arg1_t *libis_func_find_eval(func_t *f)
{
  func_t *g=NULL;
  if     (libis_func_is_builtin(f)){ return NULL; }
  else if(libis_func_is_list(f))   { return libis_func_list_eval; }
  else if(libis_func_is_table(f))  { return NULL; }
  else if(libis_func_is_strings(f)){ return NULL; }
  else if(libis_func_is_scope(f))  { return NULL; }
  else if(libis_func_is_def(f))    { return NULL; }
  g=libis_func_scope_find(0,libis_func_op(f));
  if     (g==NULL)           { return NULL; }
  else if(libis_func_is_builtin(g)){ return libis_func_builtin_eval_call(g); }
  else if(libis_func_is_def(g))    { return libis_func_def_any_eval; }
  else                       { FUNC_ERROR_ARG1("libis_func_find_eval",f); }
}

/**
 @if en
 @brief Look up the callback for printing without invoking it.
 @param[in] f Expression node f.
 @return Function pointer, or NULL if no callback applies.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_set_t * result = libis_func_find_print(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @else
 @brief 表示に使う関数を検索する。関数自体は呼び出さない。
 @param[in] f 式ノード f。
 @return 該当する関数へのポインタ。該当しない場合は NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set_t * result = libis_func_find_print(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @endif
 */
func_set_t *libis_func_find_print(func_t *f)
{
  func_t *g=NULL;
  if     (libis_func_is_builtin(f)){ return libis_func_builtin_print; }
  else if(libis_func_is_list(f))   { return libis_func_list_print; }
  else if(libis_func_is_table(f))  { return libis_func_print_table; }
  else if(libis_func_is_strings(f)){ return libis_func_strings_print; }
  else if(libis_func_is_scope(f))  { return libis_func_print_scope; }
  else if(libis_func_is_def(f))    { return libis_func_def_print; }
  g=libis_func_scope_find(0,libis_func_op(f));
  if     (g==NULL)           { return NULL; }
  else if(libis_func_is_builtin(g)){ return libis_func_builtin_print_call(g); }
  else if(libis_func_is_def(g))    { return NULL; }
  else                       { FUNC_ERROR_ARG1("libis_func_find_print",f); }
}

/**
 @if en
 @brief Look up amin for this operator.
 @param[in] f Expression node f.
 @return Minimum number of arguments.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_find_amin(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @else
 @brief 演算子の最小引数数を検索。
 @param[in] f 式ノード f。
 @return 引数の最小個数。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_find_amin(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @endif
 */
int libis_func_find_amin(func_t *f)
{
  func_t *g=NULL;
  if     (libis_func_is_builtin(f)){ return 0; }
  else if(libis_func_is_list(f))   { return 0; }
  else if(libis_func_is_table(f))  { return 0; }
  else if(libis_func_is_strings(f)){ return 0; }
  else if(libis_func_is_scope(f))  { return 3; }
  else if(libis_func_is_def(f))    { return 1; }
  g=libis_func_scope_find(0,libis_func_op(f));
  if     (libis_func_is_builtin(g)){ return libis_func_builtin_amin(g); }
  else if(libis_func_is_def(g))    { return libis_func_def_amin(g); }
  else                       { FUNC_ERROR_ARG1("libis_func_find_amin",f); }
}

/**
 @if en
 @brief Look up amax for this operator.
 @param[in] f Expression node f.
 @return Maximum number of arguments, or FUNC_NOLIMIT for no upper bound.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_find_amax(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @else
 @brief 演算子の最大引数数を検索。
 @param[in] f 式ノード f。
 @return 引数の最大個数。上限がなければ FUNC_NOLIMIT。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_find_amax(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @endif
 */
int libis_func_find_amax(func_t *f)
{
  func_t *g=NULL;
  if     (libis_func_is_builtin(f)){ return 0; }
  else if(libis_func_is_list(f))   { return FUNC_NOLIMIT; }
  else if(libis_func_is_table(f))  { return FUNC_NOLIMIT; }
  else if(libis_func_is_strings(f)){ return 0; }
  else if(libis_func_is_scope(f))  { return 3; }
  else if(libis_func_is_def(f))    { return 1; }
  g=libis_func_scope_find(0,libis_func_op(f));
  if     (libis_func_is_builtin(g)){ return libis_func_builtin_amax(g); }
  else if(libis_func_is_def(g))    { return libis_func_def_amax(g); }
  else                       { FUNC_ERROR_ARG1("libis_func_find_amax",f); }
}

/**
 @if en
 @brief Look up order for this operator.
 @param[in] f Expression node f.
 @return Operator rank used for expression comparison.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_find_order(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @else
 @brief 演算子の順序を検索。
 @param[in] f 式ノード f。
 @return 式の比較に用いる演算子の順位。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_find_order(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @endif
 */
int libis_func_find_order(func_t *f)
{
  func_t *g=NULL;
  if     (libis_func_is_builtin(f)){ return FUNC_ORDER_BUILTIN; }
  else if(libis_func_is_list(f))   { return FUNC_ORDER_LIST; }
  else if(libis_func_is_table(f))  { return FUNC_ORDER_TABLE; }
  else if(libis_func_is_strings(f)){ return FUNC_ORDER_STRINGS; }
  else if(libis_func_is_scope(f))  { return FUNC_ORDER_SCOPE; }
  else if(libis_func_is_def(f))    { return FUNC_ORDER_DEF; }
  g=libis_func_scope_find(0,libis_func_op(f));
  if     (libis_func_is_builtin(g)){ return libis_func_builtin_order(g); }
  else if(libis_func_is_def(g))    { return FUNC_ORDER_DEFAULT; }
  else                       { FUNC_ERROR_ARG1("libis_func_find_order",f); }
}

/**
 @if en
 @brief Look up type for this operator.
 @param[in] f Expression node f.
 @return Scalar or command classification. User-defined operators give FUNC_SCALAR_NO.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_find_type(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @else
 @brief 演算子の型を検索。
 @param[in] f 式ノード f。
 @return スカラーやコマンドなどの分類値。利用者定義の演算子は FUNC_SCALAR_NO。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_find_type(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_list(), libis_func_is_table(), libis_func_is_strings(), libis_func_is_scope()
 @endif
 */
int libis_func_find_type(func_t *f)
{
  func_t *g=NULL;
  if     (libis_func_is_builtin(f)){ return FUNC_SCALAR_NO; }
  else if(libis_func_is_list(f))   { return FUNC_SCALAR_NO; }
  else if(libis_func_is_table(f))  { return FUNC_SCALAR_NO; }
  else if(libis_func_is_strings(f)){ return FUNC_SCALAR_NO; }
  else if(libis_func_is_scope(f))  { return FUNC_SCALAR_NO; }
  else if(libis_func_is_def(f))    { return FUNC_SCALAR_NO; }
  g=libis_func_scope_find(0,libis_func_op(f));
  if     (libis_func_is_builtin(g)){ return libis_func_builtin_type(g); }
  else if(libis_func_is_def(g))    { return FUNC_SCALAR_NO; }
  else                       { FUNC_ERROR_ARG1("libis_func_find_type",f); }
}

//EOF
