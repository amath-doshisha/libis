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
 @return Parsed expression, or the input reference if parsing does not produce a built-in call. Release with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_builtin_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_scope_find()
 @else
 @brief 組込み演算子の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 解析した式。組み込み演算子の呼び出しにならない場合は入力参照を返す。使用後は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_builtin_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_scope_find()
 @endif
 */
func_t *libis_func_builtin_script(func_t *f)
{
  int i;
  strings *a=NULL,*b=NULL;
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if(libis_str_match(libis_func_strings_at(f,0),"^%A%I*$",BLK0,BLK1)){
      // f
      g=libis_func_scope_find(0,libis_func_strings_at(f,0));
      if(libis_func_is_builtin(g) && libis_func_builtin_name(g)!=NULL){
	g=libis_func_new(libis_func_builtin_name(g));
	if(libis_func_find_amin(g)!=0){ g=libis_func_del(g); }
      }else{ g=NULL; }
    }else if(libis_str_match(libis_func_strings_at(f,0),"^%A%I*(%m+)$",BLK0,BLK1)){
      // f(.....) 
      a=libis_strings_split_mask(libis_func_strings_at(f,0),BLK0,BLK1,SPC);
      if(libis_strings_size(a)==2){
	g=libis_func_scope_find(0,libis_strings_at(a,0));
	b=libis_strings_split(libis_strings_at(a,1),",",BLK0,BLK1,SPC);
	if(libis_func_is_builtin(g) && libis_func_builtin_name(g)!=NULL && libis_char_eq(libis_func_builtin_name(g),"begin")){
	  g=libis_func_begin(libis_func_strings_strings(b));
	}else if(libis_func_is_builtin(g) && libis_func_builtin_name(g)!=NULL){
	  g=libis_func_new(libis_func_builtin_name(g));
	  if(libis_func_find_amin(g)<=libis_strings_size(b) && (libis_strings_size(b)<=libis_func_find_amax(g) || libis_func_find_amax(g)==FUNC_NOLIMIT)){
	    for(i=0; i<libis_strings_size(b); i++){
	      if(libis_func_asize(g)<=i){ libis_func_a_resize(g,i+1); }
	      libis_func_aset(g,i,libis_func_script(libis_strings_at(b,i)));
	    }
	  }else{ g=libis_func_del(g); }
	}else{ g=NULL; }
      }
    }
  }
  if(g==NULL){ g=f; }else{ f=libis_func_del(f); }
  a=libis_strings_del(a);
  b=libis_strings_del(b);
  return g;
}


/////////////////////////////////////////////////////////////

static char *__func_builtin="@B";

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for builtin.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_BUILTIN`, `ptype = FUNC_P_BUILTIN`, `print = libis_func_builtin_print`.
 @code{.c}
 func_t * result = libis_func_op_builtin_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief builtin の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_BUILTIN`, `ptype = FUNC_P_BUILTIN`, `print = libis_func_builtin_print`。
 @code{.c}
 func_t * result = libis_func_op_builtin_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_builtin_new(void)
{
  func_t *f=libis_func_builtin_new(__func_builtin);
  libis_func_builtin_p(f)->order=FUNC_ORDER_BUILTIN;
  libis_func_builtin_p(f)->ptype=FUNC_P_BUILTIN;
  libis_func_builtin_p(f)->p_new=libis_func_builtin_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_builtin_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_builtin_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_builtin_p_cmp;
  libis_func_builtin_p(f)->print=libis_func_builtin_print;
  return f;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for builtin.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_builtin(f);
 @endcode
 @see func_builtin.c
 @else
 @brief 組込み演算子かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_builtin(f);
 @endcode
 @see func_builtin.c
 @endif
 */
int libis_func_is_builtin(func_t *f)
{
  return libis_func_is(f,__func_builtin);
}

/**
 @if en
 @brief Construct builtin.
 @param[in] name Lookup or registration name.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_builtin_new(name);
 @endcode
 @see libis_func_new(), libis_char_new()
 @else
 @brief 組込み演算子を生成。
 @param[in] name 検索名または登録名。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_builtin_new(name);
 @endcode
 @see libis_func_new(), libis_char_new()
 @endif
 */
func_t *libis_func_builtin_new(char *name)
{
  func_t *f=NULL;
  f=libis_func_new(__func_builtin);
  f->p.builtin->name=libis_char_new(name," \t\n");
  return f;
}

/**
 @if en
 @brief Initialize the built-in operator payload of f.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_builtin_p_new(f);
 @endcode
 @see libis_func_builtin_p_del(), libis_func_builtin_struct_new()
 @else
 @brief f の組み込み演算子データを初期化する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_builtin_p_new(f);
 @endcode
 @see libis_func_builtin_p_del(), libis_func_builtin_struct_new()
 @endif
 */
void libis_func_builtin_p_new(func_t *f)
{
  if(f->p.builtin!=NULL){ libis_func_builtin_p_del(f); }
  f->ptype=FUNC_P_BUILTIN;
  f->p.builtin=libis_func_builtin_struct_new();
}

/**
 @if en
 @brief Release the built-in operator payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_builtin_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_func_builtin_struct_del()
 @else
 @brief f の組み込み演算子データを解放する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_builtin_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_func_builtin_struct_del()
 @endif
 */
void libis_func_builtin_p_del(func_t *f)
{
  if(libis_func_ptype(f)!=FUNC_P_BUILTIN){ FUNC_ERROR_ARG1("libis_func_builtin_p_del",f); }
  if(f->p.builtin!=NULL){
    f->p.builtin=libis_func_builtin_struct_del(f->p.builtin);
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Copy the built-in operator payload from g to f.
 @param[in,out] f Expression to update.
 @param[in] g Source descriptor node distinct from f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_builtin_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_builtin_p_del(), libis_func_builtin_struct_new(), libis_char_new()
 @else
 @brief g の組み込み演算子データを f に複製する。
 @param[in,out] f 更新対象の式。
 @param[in] g f と異なる複製元のノード。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_builtin_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_builtin_p_del(), libis_func_builtin_struct_new(), libis_char_new()
 @endif
 */
void libis_func_builtin_p_clone(func_t *f, func_t *g)
{
  if(libis_func_ptype(g)!=FUNC_P_BUILTIN){ FUNC_ERROR_ARG2("libis_func_builtin_p_clone",f,g); }
  if(f->p.builtin!=NULL){ libis_func_builtin_p_del(f); }
  f->ptype=FUNC_P_BUILTIN;
  f->p.builtin=libis_func_builtin_struct_new();
  (*(f->p.builtin))=(*(g->p.builtin));
  f->p.builtin->name=libis_char_new(g->p.builtin->name," \t\n");
}

//////////////////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Compare built-in operators by name only.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Negative, zero or positive according to libis_char_cmp().
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_builtin_p_cmp(f, g);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 組み込み演算子の名前だけを比較する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return libis_char_cmp() による負、0、正の比較結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_builtin_p_cmp(f, g);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_builtin_p_cmp(func_t *f, func_t *g)
{
  if(f==NULL || g==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || libis_func_ptype(g)!=FUNC_P_BUILTIN || f->p.builtin==NULL || g->p.builtin==NULL){ FUNC_ERROR_ARG2("libis_func_builtin_p_cmp",f,g); }
  return libis_char_cmp(f->p.builtin->name,g->p.builtin->name);
}
////////////////////////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Access the builtin payload.
 @param[in] f Expression node f.
 @return Borrowed func_builtin_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_builtin_t * result = libis_func_builtin_p(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 組込み演算子の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する func_builtin_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_builtin_t * result = libis_func_builtin_p(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
func_builtin_t *libis_func_builtin_p(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN){ FUNC_ERROR_ARG1("libis_func_builtin_p",f); }
  return f->p.builtin;
}

/**
 @if en
 @brief Return the name of the built-in operator.
 @param[in] f Expression node f.
 @return Borrowed char *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 char * result = libis_func_builtin_name(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 組み込み演算子の名前を返す。
 @param[in] f 式ノード f。
 @return 借用する char *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 char * result = libis_func_builtin_name(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
char *libis_func_builtin_name(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("libis_func_builtin_name",f); }
  return f->p.builtin->name;
}

/**
 @if en
 @brief Return the ordering key of the built-in operator.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_builtin_order(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 組み込み演算子の順序を表す値を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_builtin_order(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_builtin_order(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("libis_func_builtin_order",f); }
  return f->p.builtin->order;
}

/**
 @if en
 @brief Return the minimum argument count of the built-in operator.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_builtin_amin(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 組み込み演算子の引数の最小個数を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_builtin_amin(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_builtin_amin(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("libis_func_builtin_amin",f); }
  return f->p.builtin->amin;
}

/**
 @if en
 @brief Return the maximum argument count of the built-in operator.
 @param[in] f Expression node f.
 @return Upper bound or FUNC_NOLIMIT for unrestricted arity.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_builtin_amax(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 組み込み演算子の引数の最大個数を返す。
 @param[in] f 式ノード f。
 @return 引数の個数の上限。制限がなければ FUNC_NOLIMIT。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_builtin_amax(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_builtin_amax(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("libis_func_builtin_amax",f); }
  return f->p.builtin->amax;
}

/**
 @if en
 @brief Return the type code of the built-in operator.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_builtin_type(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 組み込み演算子の型コードを返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_builtin_type(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_builtin_type(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("libis_func_builtin_type",f); }
  return f->p.builtin->type;
}

/**
 @if en
 @brief Return the payload type of the built-in operator.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_builtin_ptype(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 組み込み演算子の付加データの型を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_builtin_ptype(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_builtin_ptype(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("libis_func_builtin_ptype",f); }
  return f->p.builtin->ptype;
}

/**
 @if en
 @brief Return the callback for payload initialization without invoking it.
 @param[in] f Expression node f.
 @return Registered function pointer or NULL when unset.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_set_t * result = libis_func_builtin_p_new_call(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 付加データの初期化用の関数ポインタを返す。関数の呼び出しは行わない。
 @param[in] f 式ノード f。
 @return 登録された関数ポインタ。未設定なら NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set_t * result = libis_func_builtin_p_new_call(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
func_set_t *libis_func_builtin_p_new_call(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("libis_func_builtin_p_new_call",f); }
  return f->p.builtin->p_new;
}

/**
 @if en
 @brief Return the callback for payload release without invoking it.
 @param[in] f Expression node f.
 @return Registered function pointer or NULL when unset.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_set_t * result = libis_func_builtin_p_del_call(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 付加データの解放用の関数ポインタを返す。関数の呼び出しは行わない。
 @param[in] f 式ノード f。
 @return 登録された関数ポインタ。未設定なら NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set_t * result = libis_func_builtin_p_del_call(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
func_set_t *libis_func_builtin_p_del_call(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("libis_func_builtin_p_del_call",f); }
  return f->p.builtin->p_del;
}

/**
 @if en
 @brief Return the callback for payload copying without invoking it.
 @param[in] f Expression node f.
 @return Registered function pointer or NULL when unset.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_set2_t * result = libis_func_builtin_p_clone_call(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 付加データの複製用の関数ポインタを返す。関数の呼び出しは行わない。
 @param[in] f 式ノード f。
 @return 登録された関数ポインタ。未設定なら NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set2_t * result = libis_func_builtin_p_clone_call(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
func_set2_t *libis_func_builtin_p_clone_call(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("libis_func_builtin_p_clone_call",f); }
  return f->p.builtin->p_clone;
}

/**
 @if en
 @brief Return the callback for evaluation without invoking it.
 @param[in] f Expression node f.
 @return Registered function pointer or NULL when unset.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_arg1_t * result = libis_func_builtin_eval_call(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 評価用の関数ポインタを返す。関数の呼び出しは行わない。
 @param[in] f 式ノード f。
 @return 登録された関数ポインタ。未設定なら NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_arg1_t * result = libis_func_builtin_eval_call(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
func_arg1_t *libis_func_builtin_eval_call(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("libis_func_builtin_eval_call",f); }
  return f->p.builtin->eval;
}

/**
 @if en
 @brief Return the callback for printing without invoking it.
 @param[in] f Expression node f.
 @return Registered function pointer or NULL when unset.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_set_t * result = libis_func_builtin_print_call(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 表示用の関数ポインタを返す。関数の呼び出しは行わない。
 @param[in] f 式ノード f。
 @return 登録された関数ポインタ。未設定なら NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_set_t * result = libis_func_builtin_print_call(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
func_set_t *libis_func_builtin_print_call(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("libis_func_builtin_print_call",f); }
  return f->p.builtin->print;
}

/**
 @if en
 @brief Return the callback for payload comparison without invoking it.
 @param[in] f Expression node f.
 @return Registered function pointer or NULL when unset.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_cmp_t * result = libis_func_builtin_p_cmp_call(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 付加データの比較用の関数ポインタを返す。関数の呼び出しは行わない。
 @param[in] f 式ノード f。
 @return 登録された関数ポインタ。未設定なら NULL。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_cmp_t * result = libis_func_builtin_p_cmp_call(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
func_cmp_t *libis_func_builtin_p_cmp_call(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_BUILTIN || f->p.builtin==NULL){ FUNC_ERROR_ARG1("libis_func_builtin_p_cmp_call",f); }
  return f->p.builtin->p_cmp;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Create a built-in operator descriptor with an empty name pointer and no callbacks.
 @return Release with libis_func_builtin_struct_del().
 @code{.c}
 func_builtin_t * result = libis_func_builtin_struct_new();
 @endcode
 @see func_builtin.c
 @else
 @brief 名前と関数ポインタがすべて NULL の組み込み演算子情報を生成する。
 @return libis_func_builtin_struct_del() で解放する。
 @code{.c}
 func_builtin_t * result = libis_func_builtin_struct_new();
 @endcode
 @see func_builtin.c
 @endif
 */
func_builtin_t *libis_func_builtin_struct_new(void)
{
  func_builtin_t *builtin=NULL;
  builtin=(func_builtin_t*)malloc(sizeof(func_builtin_t)*1);
  if(!builtin) LIBIS_FAIL();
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
 @brief Release the built-in operator structure.
 @param[in] builtin Owned descriptor to free together with its name, or NULL.
 @return NULL.
 @code{.c}
 func_builtin_t * result = libis_func_builtin_struct_del(builtin);
 @endcode
 @see libis_char_del()
 @else
 @brief 組み込み演算子の構造体を解放する。
 @param[in] builtin 名前とともに解放する所有済みの演算子情報、または NULL。
 @return NULL。
 @code{.c}
 func_builtin_t * result = libis_func_builtin_struct_del(builtin);
 @endcode
 @see libis_char_del()
 @endif
 */
func_builtin_t *libis_func_builtin_struct_del(func_builtin_t *builtin)
{
  if(builtin!=NULL){
    builtin->name=libis_char_del(builtin->name);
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
 libis_func_builtin_print(f);
 @endcode
 @see libis_func_builtin_name(), libis_func_builtin_amin(), libis_func_builtin_amax(), libis_func_builtin_order(), libis_func_builtin_type()
 @else
 @brief 組込み演算子を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_builtin_print(f);
 @endcode
 @see libis_func_builtin_name(), libis_func_builtin_amin(), libis_func_builtin_amax(), libis_func_builtin_order(), libis_func_builtin_type()
 @endif
 */
void libis_func_builtin_print(func_t *f)
{
  int i;
  void *p=NULL;
  char *ptype[]= { "FUNC_P_NULL", "FUNC_P_BUILTIN", "FUNC_P_DEF", "FUNC_P_POWER",
		   "FUNC_P_BIGINT", "FUNC_P_REAL", "FUNC_P_COMPLEX", "FUNC_P_STRINGS",
		   "FUNC_P_VAR", "FUNC_P_IVEC", "FUNC_P_RVEC", "FUNC_P_CVEC", "FUNC_P_RMAT", "FUNC_P_CMAT" };
  
  printf("%s",libis_func_builtin_name(f));
  if(!(libis_func_builtin_amin(f)==0 && libis_func_builtin_amax(f)==0)){
    printf("(");
    for(i=0; i<MAX2(libis_func_builtin_amin(f),libis_func_builtin_amax(f)); i++){
      if(i!=0){ if(i==libis_func_builtin_amin(f)){ printf(";"); }else{ printf(","); } }
      printf("#%d",i);
    }
    if(libis_func_builtin_amax(f)<0){
      if(libis_func_builtin_amin(f)>0){ printf(","); }
      printf("...");
    }
    printf(")");
  }
  printf("=built-in operator,");
  if(libis_func_builtin_order(f)<0){ printf(" order=any"); }
  else                       { printf(" order=%d",libis_func_builtin_order(f)); }
  if     (libis_func_builtin_type(f)==FUNC_SCALAR_NO)    { printf(" type=scalar_no"); }
  else if(libis_func_builtin_type(f)==FUNC_SCALAR)       { printf(" type=scalar"); }
  else if(libis_func_builtin_type(f)==FUNC_SCALAR_DEPEND){ printf(" type=scalar_depend"); }
  else if(libis_func_builtin_type(f)==FUNC_COMMAND)      { printf(" type=command"); }
  else                                             { printf(" type=%d",libis_func_builtin_type(f)); }
  if(libis_func_builtin_ptype(f)<=FUNC_P_NULL || libis_func_builtin_ptype(f)>=FUNC_P_SIZE){ printf(" p=no"); }
  else{ printf(" p=%s",ptype[libis_func_builtin_ptype(f)]); }
  if(libis_func_builtin_ptype(f)!=FUNC_P_NULL){
    p=(void*)libis_func_builtin_p_new_call(f);   printf(" p_new=0x%" PRIxPTR, (uintptr_t)p);
    p=(void*)libis_func_builtin_p_del_call(f);   printf(" p_del=0x%" PRIxPTR, (uintptr_t)p);
    p=(void*)libis_func_builtin_p_clone_call(f); printf(" p_clone=0x%" PRIxPTR, (uintptr_t)p);
  }
  p=(void*)libis_func_builtin_eval_call(f);    printf(" eval=0x%" PRIxPTR, (uintptr_t)p);
  p=(void*)libis_func_builtin_print_call(f);   printf(" print=0x%" PRIxPTR, (uintptr_t)p);
}


//EOF
