/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_strings.h"
#include"is_func.h"

#define FR(f) libis_func_retain(f)

///////////////////////////////////////////////

static char *__func_def="@D";


////////////////////////////////////////

/**
 @if en
 @brief Substitute the arguments into the definition found by name. Return f unchanged when no body is available.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_def_any_eval(f);
 @endcode
 @see libis_func_scope_find(), libis_func_op(), libis_func_is_def(), libis_func_aget(), libis_func_asize()
 @else
 @brief 名前で検索した定義式に引数を代入する。定義式がないときは f をそのまま返す。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_def_any_eval(f);
 @endcode
 @see libis_func_scope_find(), libis_func_op(), libis_func_is_def(), libis_func_aget(), libis_func_asize()
 @endif
 */
func_t *libis_func_def_any_eval(func_t *f)
{
  int i;
  func_t *g=NULL,*x=NULL;
  g=libis_func_scope_find(0,libis_func_op(f));
  if(libis_func_is_def(g) && libis_func_aget(g,0)!=NULL){
    g=FR(libis_func_aget(g,0));
    if(libis_func_asize(f)>0){
      x=libis_func_list(libis_func_asize(f));
      for(i=0; i<libis_func_asize(f); i++){ libis_func_aset(x,i,FR(libis_func_aget(f,i))); }
      g=libis_func_maps(g,0,FR(x));
    }
    f=libis_func_del(f);
  }else{ g=f; }
  x=libis_func_del(x);
  return g;
}

////////////////////////////////////////

#define SPC " \t\n"
#define BLK0 "({["
#define BLK1 ")}]"

/**
 @if en
 @brief Parse a user-defined call, returning f unchanged if no valid call is recognized.
 @param[in] f Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_def_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_scope_find()
 @else
 @brief 利用者定義の呼び出しを解析する。該当しなければ f をそのまま返す。
 @param[in] f 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_def_script(f);
 @endcode
 @see libis_func_is_strings(), libis_func_strings_size(), libis_str_match(), libis_func_strings_at(), libis_func_scope_find()
 @endif
 */
func_t *libis_func_def_script(func_t *f)
{
  int i;
  strings *a=NULL,*b=NULL;
  func_t *g=NULL;
  if(libis_func_is_strings(f) && libis_func_strings_size(f)==1){
    if(libis_str_match(libis_func_strings_at(f,0),"^%A%I*$",BLK0,BLK1)){
      // f
      g=libis_func_scope_find(0,libis_func_strings_at(f,0));
      if(libis_func_is_def(g) && libis_func_def_name(g)!=NULL){
	g=libis_func_new(libis_func_def_name(g));
	if(libis_func_find_amin(g)>0){ g=libis_func_del(g); }
      }else{ g=NULL; }
    }else if(libis_str_match(libis_func_strings_at(f,0),"^%A%I*(%m+)$",BLK0,BLK1)){
      // f(.....) 
      a=libis_strings_split_mask(libis_func_strings_at(f,0),BLK0,BLK1,SPC);
      if(libis_strings_size(a)==2){
	g=libis_func_scope_find(0,libis_strings_at(a,0));
	b=libis_strings_split(libis_strings_at(a,1),",",BLK0,BLK1,SPC);
	if(libis_func_is_def(g) && libis_func_def_name(g)!=NULL){
	  g=libis_func_new(libis_func_def_name(g));
	  if(libis_func_find_amin(g)<=libis_strings_size(b) && (libis_strings_size(b)<=libis_func_find_amax(g) || libis_func_find_amax(g)==FUNC_NOLIMIT)){
	    libis_func_a_resize(g,libis_strings_size(b));
	    for(i=0; i<libis_strings_size(b); i++){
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

////////////////////////////////////////

/**
 @if en
 @brief Print the def representation.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_def_print(f);
 @endcode
 @see libis_func_scope_vlist(), libis_func_def_name(), libis_func_def_amin(), libis_func_def_amax(), libis_func_strings_size()
 @else
 @brief 定義を表示。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_def_print(f);
 @endcode
 @see libis_func_scope_vlist(), libis_func_def_name(), libis_func_def_amin(), libis_func_def_amax(), libis_func_strings_size()
 @endif
 */
void libis_func_def_print(func_t *f)
{
  func_t *vars=NULL;
  int i;
  vars=libis_func_scope_vlist(0);
  printf("%s",libis_func_def_name(f));
  if(!(libis_func_def_amin(f)==0 && libis_func_def_amax(f)==0)){
    printf("(");
    for(i=0; i<MAX2(libis_func_def_amin(f),libis_func_def_amax(f)); i++){
      if(i!=0){ if(i==libis_func_def_amin(f)){ printf(";"); }else{ printf(","); } }
      if(vars!=NULL && i>=0 && i<(libis_func_strings_size(vars))){
	printf("%s",libis_func_strings_at(vars,i));
      }else{
	printf("#%d",i);
      }
    }
    if(libis_func_def_amax(f)<0){
      if(libis_func_def_amin(f)>0){ printf(","); }
      printf("...");
    }
    printf(")");
  }
  printf("=");
  libis_func_print(libis_func_aget(f,0));
}

////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for def.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_DEF`, `amin = 1`, `amax = 1`, `ptype = FUNC_P_DEF`, `print = libis_func_def_print`.
 @code{.c}
 func_t * result = libis_func_op_def_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief def の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_DEF`, `amin = 1`, `amax = 1`, `ptype = FUNC_P_DEF`, `print = libis_func_def_print`。
 @code{.c}
 func_t * result = libis_func_op_def_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_def_new(void)
{
  func_t *f=libis_func_builtin_new(__func_def);
  libis_func_builtin_p(f)->order=FUNC_ORDER_DEF;
  libis_func_builtin_p(f)->amin=1;
  libis_func_builtin_p(f)->amax=1;
  libis_func_builtin_p(f)->ptype=FUNC_P_DEF;
  libis_func_builtin_p(f)->p_new=libis_func_def_p_new;
  libis_func_builtin_p(f)->p_del=libis_func_def_p_del;
  libis_func_builtin_p(f)->p_clone=libis_func_def_p_clone;
  libis_func_builtin_p(f)->p_cmp=libis_func_def_p_cmp;
  libis_func_builtin_p(f)->print=libis_func_def_print;
  return f;
}

////////////////////////////////////////

// def
/**
 @if en
 @brief Define name with body g and argument limits amin and amax.
 @param[in] name Lookup or registration name.
 @param[in] g Transfer one owned reference.
 @param[in] amin Minimum number of arguments.
 @param[in] amax Maximum number of arguments or FUNC_NOLIMIT.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_t * result = libis_func_def(name, g, amin, amax);
 @endcode
 @see libis_func_new(), libis_char_new(), libis_func_aset()
 @else
 @brief 名前 name、定義式 g、引数の最小個数 amin と最大個数 amax を指定して定義を作る。
 @param[in] name 検索名または登録名。
 @param[in] g 所有する参照を一つ渡す。
 @param[in] amin 引数の最小個数。
 @param[in] amax 引数の最大個数、または上限なしの FUNC_NOLIMIT。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_t * result = libis_func_def(name, g, amin, amax);
 @endcode
 @see libis_func_new(), libis_char_new(), libis_func_aset()
 @endif
 */
func_t *libis_func_def(char *name, func_t *g, int amin, int amax)
{
  func_t *f=NULL;
  f=libis_func_new(__func_def);
  f->p.def->name=libis_char_new(name," \t\n");
  f->p.def->amin=amin;
  f->p.def->amax=amax;
  libis_func_aset(f,0,g);
  return f;
}

//////////////////////

/**
 @if en
 @brief Test for def.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_def(f);
 @endcode
 @see func_def.c
 @else
 @brief 定義かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_def(f);
 @endcode
 @see func_def.c
 @endif
 */
int libis_func_is_def(func_t *f)
{
  return libis_func_is(f,__func_def);
}


////////////////////////////////////////

/**
 @if en
 @brief Initialize the definition payload of f.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_def_p_new(f);
 @endcode
 @see libis_func_def_p_del(), libis_func_def_struct_new()
 @else
 @brief f の定義データを初期化する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_def_p_new(f);
 @endcode
 @see libis_func_def_p_del(), libis_func_def_struct_new()
 @endif
 */
void libis_func_def_p_new(func_t *f)
{
  if(f->p.def!=NULL){ libis_func_def_p_del(f); }
  f->ptype=FUNC_P_DEF;
  f->p.def=libis_func_def_struct_new();
}

/**
 @if en
 @brief Release the definition payload of f.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_def_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_func_def_struct_del()
 @else
 @brief f の定義データを解放する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_def_p_del(f);
 @endcode
 @see libis_func_ptype(), libis_func_def_struct_del()
 @endif
 */
void libis_func_def_p_del(func_t *f)
{
  if(libis_func_ptype(f)!=FUNC_P_DEF){ FUNC_ERROR_ARG1("libis_func_def_p_del",f); }
  if(f->p.def!=NULL){
    f->p.def=libis_func_def_struct_del(f->p.def);
    f->ptype=FUNC_P_NULL;
  }
}

/**
 @if en
 @brief Copy the definition payload from g to f.
 @param[in,out] f Expression to update.
 @param[in] g Definition node distinct from f.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_def_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_def_p_del(), libis_func_def_struct_new(), libis_char_new()
 @else
 @brief g の定義データを f に複製する。
 @param[in,out] f 更新対象の式。
 @param[in] g f と異なる定義ノード。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_def_p_clone(f, g);
 @endcode
 @see libis_func_ptype(), libis_func_def_p_del(), libis_func_def_struct_new(), libis_char_new()
 @endif
 */
void libis_func_def_p_clone(func_t *f, func_t *g)
{
  if(libis_func_ptype(g)!=FUNC_P_DEF){ FUNC_ERROR_ARG2("libis_func_def_p_clone",f,g); }
  if(f->p.def!=NULL){ libis_func_def_p_del(f); }
  f->ptype=FUNC_P_DEF;
  f->p.def=libis_func_def_struct_new();
  (*(f->p.def))=(*(g->p.def));
  f->p.def->name=libis_char_new(g->p.def->name," \t\n");
}

/**
 @if en
 @brief Compare definition names only.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Signed comparison from libis_char_cmp().
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_def_p_cmp(f, g);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 定義名だけを比較する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return libis_char_cmp() による負、0、正の比較結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_def_p_cmp(f, g);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_def_p_cmp(func_t *f, func_t *g)
{
  if(f==NULL || g==NULL || libis_func_ptype(f)!=FUNC_P_DEF || libis_func_ptype(g)!=FUNC_P_DEF || f->p.def==NULL || g->p.def==NULL){ FUNC_ERROR_ARG2("libis_func_def_p_cmp",f,g); }
  return libis_char_cmp(f->p.def->name,g->p.def->name);
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Access the def payload.
 @param[in] f Expression node f.
 @return Borrowed func_def_t *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_def_t * result = libis_func_def_p(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 定義の付加データを参照。
 @param[in] f 式ノード f。
 @return 借用する func_def_t *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_def_t * result = libis_func_def_p(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
func_def_t *libis_func_def_p(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_DEF){ FUNC_ERROR_ARG1("libis_func_def_p",f); }
  return f->p.def;
}

/**
 @if en
 @brief Return the name of the definition.
 @param[in] f Expression node f.
 @return Borrowed char *. Do not free separately.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 char * result = libis_func_def_name(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 定義の名前を返す。
 @param[in] f 式ノード f。
 @return 借用する char *。単独では解放しない。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 char * result = libis_func_def_name(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
char *libis_func_def_name(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_DEF || f->p.def==NULL){ FUNC_ERROR_ARG1("libis_func_def_name",f); }
  return f->p.def->name;
}

/**
 @if en
 @brief Return the minimum argument count of the definition.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_def_amin(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 定義の引数の最小個数を返す。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_def_amin(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_def_amin(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_DEF || f->p.def==NULL){ FUNC_ERROR_ARG1("libis_func_def_amin",f); }
  return f->p.def->amin;
}

/**
 @if en
 @brief Return the maximum argument count of the definition.
 @param[in] f Expression node f.
 @return Maximum number of arguments or FUNC_NOLIMIT.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_def_amax(f);
 @endcode
 @see libis_func_ptype()
 @else
 @brief 定義の引数の最大個数を返す。
 @param[in] f 式ノード f。
 @return 引数の最大個数、または上限なしの FUNC_NOLIMIT。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_def_amax(f);
 @endcode
 @see libis_func_ptype()
 @endif
 */
int libis_func_def_amax(func_t *f)
{
  if(f==NULL || libis_func_ptype(f)!=FUNC_P_DEF || f->p.def==NULL){ FUNC_ERROR_ARG1("libis_func_def_amax",f); }
  return f->p.def->amax;
}

///////////////////////////////////////////////////

/**
 @if en
 @brief Create an unnamed definition descriptor initially accepting zero or more arguments.
 @return Release with libis_func_def_struct_del().
 @code{.c}
 func_def_t * result = libis_func_def_struct_new();
 @endcode
 @see func_def.c
 @else
 @brief 初期状態で 0 個以上の引数を許す無名の定義情報を作る。
 @return libis_func_def_struct_del() で解放する。
 @code{.c}
 func_def_t * result = libis_func_def_struct_new();
 @endcode
 @see func_def.c
 @endif
 */
func_def_t *libis_func_def_struct_new(void)
{
  func_def_t *def=NULL;
  def=(func_def_t*)malloc(sizeof(func_def_t)*1);
  if(!def) LIBIS_FAIL();
  def->name=NULL;
  def->amin=0;
  def->amax=FUNC_NOLIMIT;
  return def;
}

/**
 @if en
 @brief Release the definition structure.
 @param[in] def Owned descriptor to release with its name, or NULL.
 @return NULL.
 @code{.c}
 func_def_t * result = libis_func_def_struct_del(def);
 @endcode
 @see libis_char_del()
 @else
 @brief 定義の構造体を解放する。
 @param[in] def 名前とともに解放する定義情報、または NULL。
 @return NULL。
 @code{.c}
 func_def_t * result = libis_func_def_struct_del(def);
 @endcode
 @see libis_char_del()
 @endif
 */
func_def_t *libis_func_def_struct_del(func_def_t *def)
{
  if(def!=NULL){
    def->name=libis_char_del(def->name);
    free(def);
  }
  return NULL;
}

//EOF
