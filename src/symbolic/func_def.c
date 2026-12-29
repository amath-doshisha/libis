/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_strings.h"
#include"is_func.h"

#define FR(f) func_retain(f)

///////////////////////////////////////////////

static char *__func_def="@D";


////////////////////////////////////////

/**
 @if en
 @brief Evaluate or simplify def any.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_def_any_eval(f);
 @endcode
 @see func_scope_find(), func_op(), func_is_def(), func_aget(), func_asize()
 @else
 @brief 定義・anyを評価・簡約。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_def_any_eval(f);
 @endcode
 @see func_scope_find(), func_op(), func_is_def(), func_aget(), func_asize()
 @endif
 */
func_t *func_def_any_eval(func_t *f)
{
  int i;
  func_t *g=NULL,*x=NULL;
  g=func_scope_find(0,func_op(f));
  if(func_is_def(g) && func_aget(g,0)!=NULL){
    g=FR(func_aget(g,0));
    if(func_asize(f)>0){
      x=func_list(func_asize(f));
      for(i=0; i<func_asize(f); i++){ func_aset(x,i,FR(func_aget(f,i))); }
      g=func_maps(g,0,FR(x));
    }
    f=func_del(f);
  }else{ g=f; }
  x=func_del(x);
  return g;
}

////////////////////////////////////////

#define SPC " \t\n"
#define BLK0 "({["
#define BLK1 ")}]"

/**
 @if en
 @brief Parse def syntax.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `g`.
 @code{.c}
 func_t * result = func_def_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_scope_find()
 @else
 @brief 定義の構文を解析。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `g`。
 @code{.c}
 func_t * result = func_def_script(f);
 @endcode
 @see func_is_strings(), func_strings_size(), str_match(), func_strings_at(), func_scope_find()
 @endif
 */
func_t *func_def_script(func_t *f)
{
  int i;
  strings *a=NULL,*b=NULL;
  func_t *g=NULL;
  if(func_is_strings(f) && func_strings_size(f)==1){
    if(str_match(func_strings_at(f,0),"^%A%I*$",BLK0,BLK1)){
      // f
      g=func_scope_find(0,func_strings_at(f,0));
      if(func_is_def(g) && func_def_name(g)!=NULL){
	g=func_new(func_def_name(g));
	if(func_find_amin(g)>0){ g=func_del(g); }
      }else{ g=NULL; }
    }else if(str_match(func_strings_at(f,0),"^%A%I*(%m+)$",BLK0,BLK1)){
      // f(.....) 
      a=strings_split_mask(func_strings_at(f,0),BLK0,BLK1,SPC);
      if(strings_size(a)==2){
	g=func_scope_find(0,strings_at(a,0));
	b=strings_split(strings_at(a,1),",",BLK0,BLK1,SPC);
	if(func_is_def(g) && func_def_name(g)!=NULL){
	  g=func_new(func_def_name(g));
	  if(func_find_amin(g)<=strings_size(b) && (strings_size(b)<=func_find_amax(g) || func_find_amax(g)==FUNC_NOLIMIT)){
	    func_a_resize(g,strings_size(b));
	    for(i=0; i<strings_size(b); i++){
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

////////////////////////////////////////

/**
 @if en
 @brief Print the def representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_def_print(f);
 @endcode
 @see func_scope_vlist(), func_def_name(), func_def_amin(), func_def_amax(), func_strings_size()
 @else
 @brief 定義を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_def_print(f);
 @endcode
 @see func_scope_vlist(), func_def_name(), func_def_amin(), func_def_amax(), func_strings_size()
 @endif
 */
void func_def_print(func_t *f)
{
  func_t *vars=NULL;
  int i;
  vars=func_scope_vlist(0);
  printf("%s",func_def_name(f));
  if(!(func_def_amin(f)==0 && func_def_amax(f)==0)){
    printf("(");
    for(i=0; i<MAX2(func_def_amin(f),func_def_amax(f)); i++){
      if(i!=0){ if(i==func_def_amin(f)){ printf(";"); }else{ printf(","); } }
      if(vars!=NULL && i>=0 && i<(func_strings_size(vars))){
	printf("%s",func_strings_at(vars,i));
      }else{
	printf("#%d",i);
      }
    }
    if(func_def_amax(f)<0){
      if(func_def_amin(f)>0){ printf(","); }
      printf("...");
    }
    printf(")");
  }
  printf("=");
  func_print(func_aget(f,0));
}

////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for def.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_DEF`, `amin = 1`, `amax = 1`, `ptype = FUNC_P_DEF`, `print = func_def_print`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_def_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief def の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_DEF`, `amin = 1`, `amax = 1`, `ptype = FUNC_P_DEF`, `print = func_def_print`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_def_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_def_new(void)
{
  func_t *f=func_builtin_new(__func_def);
  func_builtin_p(f)->order=FUNC_ORDER_DEF;
  func_builtin_p(f)->amin=1;
  func_builtin_p(f)->amax=1;
  func_builtin_p(f)->ptype=FUNC_P_DEF;
  func_builtin_p(f)->p_new=func_def_p_new;
  func_builtin_p(f)->p_del=func_def_p_del;
  func_builtin_p(f)->p_clone=func_def_p_clone;
  func_builtin_p(f)->p_cmp=func_def_p_cmp;
  func_builtin_p(f)->print=func_def_print;
  return f;
}

////////////////////////////////////////

// def
/**
 @if en
 @brief Symbolic expressions: def.
 @param[in] name Lookup or registration name.
 @param[in] g Transfer one owned reference.
 @param[in] amin Minimum arity.
 @param[in] amax Maximum arity.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Return expressions include `f`.
 @code{.c}
 func_t * result = func_def(name, g, amin, amax);
 @endcode
 @see func_new(), char_new(), func_aset()
 @else
 @brief 数式処理の定義。
 @param[in] name 検索名または登録名。
 @param[in] g 所有する参照を一つ渡す。
 @param[in] amin 最小引数数。
 @param[in] amax 最大引数数。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_def(name, g, amin, amax);
 @endcode
 @see func_new(), char_new(), func_aset()
 @endif
 */
func_t *func_def(char *name, func_t *g, int amin, int amax)
{
  func_t *f=NULL;
  f=func_new(__func_def);
  f->p.def->name=char_new(name," \t\n");
  f->p.def->amin=amin;
  f->p.def->amax=amax;
  func_aset(f,0,g);
  return f;
}

//////////////////////

/**
 @if en
 @brief Test for def.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_def)`.
 @code{.c}
 int result = func_is_def(f);
 @endcode
 @see func_def.c
 @else
 @brief 定義かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_def)`。
 @code{.c}
 int result = func_is_def(f);
 @endcode
 @see func_def.c
 @endif
 */
int func_is_def(func_t *f)
{
  return func_is(f,__func_def);
}


////////////////////////////////////////

/**
 @if en
 @brief Construct def p.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_def_p_new(f);
 @endcode
 @see func_def_p_del(), func_def_struct_new()
 @else
 @brief 定義・付加データを生成。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_def_p_new(f);
 @endcode
 @see func_def_p_del(), func_def_struct_new()
 @endif
 */
void func_def_p_new(func_t *f)
{
  if(f->p.def!=NULL){ func_def_p_del(f); }
  f->ptype=FUNC_P_DEF;
  f->p.def=func_def_struct_new();
}

/**
 @if en
 @brief Symbolic expressions: def p del.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_def_p_del(f);
 @endcode
 @see func_ptype(), func_def_struct_del()
 @else
 @brief 数式処理の定義・付加データ・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_def_p_del(f);
 @endcode
 @see func_ptype(), func_def_struct_del()
 @endif
 */
void func_def_p_del(func_t *f)
{
  if(func_ptype(f)!=FUNC_P_DEF){ FUNC_ERROR_ARG1("func_def_p_del",f); }
  if(f->p.def!=NULL){
    f->p.def=func_def_struct_del(f->p.def);
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Symbolic expressions: def p clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_def_p_clone(f, g);
 @endcode
 @see func_ptype(), func_def_p_del(), func_def_struct_new(), char_new()
 @else
 @brief 数式処理の定義・付加データ・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_def_p_clone(f, g);
 @endcode
 @see func_ptype(), func_def_p_del(), func_def_struct_new(), char_new()
 @endif
 */
void func_def_p_clone(func_t *f, func_t *g)
{
  if(func_ptype(g)!=FUNC_P_DEF){ FUNC_ERROR_ARG2("func_def_p_clone",f,g); }
  if(f->p.def!=NULL){ func_def_p_del(f); }
  f->ptype=FUNC_P_DEF;
  f->p.def=func_def_struct_new();
  (*(f->p.def))=(*(g->p.def));
  f->p.def->name=char_new(g->p.def->name," \t\n");
}

/**
 @if en
 @brief Compare def p operands.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `char_cmp(f->p.def->name,g->p.def->name)`.
 @code{.c}
 int result = func_def_p_cmp(f, g);
 @endcode
 @see func_ptype()
 @else
 @brief 定義付加データを比較。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `char_cmp(f->p.def->name,g->p.def->name)`。
 @code{.c}
 int result = func_def_p_cmp(f, g);
 @endcode
 @see func_ptype()
 @endif
 */
int func_def_p_cmp(func_t *f, func_t *g)
{
  if(f==NULL || g==NULL || func_ptype(f)!=FUNC_P_DEF || func_ptype(g)!=FUNC_P_DEF || f->p.def==NULL || g->p.def==NULL){ FUNC_ERROR_ARG2("func_def_cmp",f,g); }
  return char_cmp(f->p.def->name,g->p.def->name);
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Access the def payload.
 @param[in] f Expression node f.
 @return Borrowed func_def_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.def`.
 @code{.c}
 func_def_t * result = func_def_p(f);
 @endcode
 @see func_ptype()
 @else
 @brief 定義の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する func_def_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.def`。
 @code{.c}
 func_def_t * result = func_def_p(f);
 @endcode
 @see func_ptype()
 @endif
 */
func_def_t *func_def_p(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_DEF){ FUNC_ERROR_ARG1("func_def_p",f); }
  return f->p.def;
}

/**
 @if en
 @brief Symbolic expressions: def name.
 @param[in] f Expression node f.
 @return Borrowed char *. Do not free separately.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.def->name`.
 @code{.c}
 char * result = func_def_name(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の定義・名前。
 @param[in] f 式ノード f。
 @return 借用する char *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.def->name`。
 @code{.c}
 char * result = func_def_name(f);
 @endcode
 @see func_ptype()
 @endif
 */
char *func_def_name(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_DEF || f->p.def==NULL){ FUNC_ERROR_ARG1("func_def_name",f); }
  return f->p.def->name;
}

/**
 @if en
 @brief Symbolic expressions: def amin.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.def->amin`.
 @code{.c}
 int result = func_def_amin(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の定義・最小引数数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.def->amin`。
 @code{.c}
 int result = func_def_amin(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_def_amin(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_DEF || f->p.def==NULL){ FUNC_ERROR_ARG1("func_def_amin",f); }
  return f->p.def->amin;
}

/**
 @if en
 @brief Symbolic expressions: def amax.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `f->p.def->amax`.
 @code{.c}
 int result = func_def_amax(f);
 @endcode
 @see func_ptype()
 @else
 @brief 数式処理の定義・最大引数数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f->p.def->amax`。
 @code{.c}
 int result = func_def_amax(f);
 @endcode
 @see func_ptype()
 @endif
 */
int func_def_amax(func_t *f)
{
  if(f==NULL || func_ptype(f)!=FUNC_P_DEF || f->p.def==NULL){ FUNC_ERROR_ARG1("func_def_amax",f); }
  return f->p.def->amax;
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Construct def struct.
 @return Release with func_def_struct_del().
 @details Return expressions include `def`.
 @code{.c}
 func_def_t * result = func_def_struct_new();
 @endcode
 @see func_def.c
 @else
 @brief 定義・構造体を生成。
 @return func_def_struct_del() で解放する。
 @details 戻り式の例は `def`。
 @code{.c}
 func_def_t * result = func_def_struct_new();
 @endcode
 @see func_def.c
 @endif
 */
func_def_t *func_def_struct_new(void)
{
  func_def_t *def=NULL;
  def=(func_def_t*)malloc(sizeof(func_def_t)*1);
  def->name=NULL;
  def->amin=0;
  def->amax=FUNC_NOLIMIT;
  return def;
}

/**
 @if en
 @brief Symbolic expressions: def struct del.
 @param[in] def Argument `func_def_t *def`.
 @return NULL.
 @details Return expressions include `NULL`.
 @code{.c}
 func_def_t * result = func_def_struct_del(def);
 @endcode
 @see char_del()
 @else
 @brief 数式処理の定義・構造体・解放。
 @param[in] def 引数 def（宣言の型を使用）。
 @return NULL。
 @details 戻り式の例は `NULL`。
 @code{.c}
 func_def_t * result = func_def_struct_del(def);
 @endcode
 @see char_del()
 @endif
 */
func_def_t *func_def_struct_del(func_def_t *def)
{
  if(def!=NULL){
    def->name=char_del(def->name);
    free(def);
  }
  return NULL;
}

//EOF
