/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"GeneralHashFunctions.h"

#define FR(f) func_retain(f)

#define TABLE_SIZE_LIST_NUM 12
int __func_table_size[]={ 97,241,397,499,743,997,1499,1999,3989,4999,7499,9973 };

/////////////////////////////////////////////////////////////////////////

static char *__func_table="@T";

/**
 @if en
 @brief Test for table.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_table)`.
 @code{.c}
 int result = func_is_table(f);
 @endcode
 @see func_table.c
 @else
 @brief 記号表かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_table)`。
 @code{.c}
 int result = func_is_table(f);
 @endcode
 @see func_table.c
 @endif
 */
int func_is_table(func_t *f)
{
  return func_is(f,__func_table);
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: table find.
 @param[in] f Expression node f.
 @param[in] name Lookup or registration name.
 @return Borrowed node. Retain it before releasing its owner.
 @details Invalid arguments enter the expression error handler. Return expressions include `func_aget(f,i)`, `NULL`.
 @code{.c}
 func_t * result = func_table_find(f, name);
 @endcode
 @see func_is_table(), func_table_key_index(), func_asize()
 @else
 @brief 数式処理の記号表・検索。
 @param[in] f 式ノード f。
 @param[in] name 検索名または登録名。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `func_aget(f,i)`, `NULL`。
 @code{.c}
 func_t * result = func_table_find(f, name);
 @endcode
 @see func_is_table(), func_table_key_index(), func_asize()
 @endif
 */
func_t *func_table_find(func_t *f, char *name)
{
  int i;
  if(f==NULL || !func_is_table(f)){ FUNC_ERROR_ARG1("func_table_find",f); }
  i=func_table_key_index(f,name);
  if(i>=0 && i<func_asize(f)){ return func_aget(f,i); }
  return NULL;
}

/**
 @if en
 @brief Symbolic expressions: table set.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_table_set(f, g);
 @endcode
 @see func_is_table(), func_key_name(), func_table_key_index(), func_asize(), func_table_grow()
 @else
 @brief 数式処理の記号表・設定。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_table_set(f, g);
 @endcode
 @see func_is_table(), func_key_name(), func_table_key_index(), func_asize(), func_table_grow()
 @endif
 */
void func_table_set(func_t *f, func_t *g)
{
  int i;
  if(f==NULL || !func_is_table(f) || func_key_name(g)==NULL){ FUNC_ERROR_ARG2("func_table_set",f,g); }
  i=func_table_key_index(f,func_key_name(g));
  if(i<0 || i>=func_asize(f)){
    func_table_grow(f);
    i=func_table_key_index(f,func_key_name(g));
  }
  func_aset(f,i,g);
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: table grow.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_table_grow(f);
 @endcode
 @see func_is_table(), func_table_bigger(), func_asize(), func_aget(), func_key_name()
 @else
 @brief 数式処理の記号表・拡張。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_table_grow(f);
 @endcode
 @see func_is_table(), func_table_bigger(), func_asize(), func_aget(), func_key_name()
 @endif
 */
void func_table_grow(func_t *f)
{
  int i,k;
  func_t *g=NULL;
  if(f==NULL || !func_is_table(f)){ FUNC_ERROR_ARG1("func_table_grow",f); }
  g=func_table_bigger(f);
  for(i=0; i<func_asize(f); i++){
    if(func_aget(f,i)!=NULL && func_key_name(func_aget(f,i))!=NULL){
      k=func_table_key_index(g,func_key_name(func_aget(f,i)));
      if(k<0 || k>=func_asize(g)){ FUNC_ERROR_ARG1("func_table_grow",f); }
      func_aset(g,k,FR(func_aget(f,i)));
    }
  }
  func_a_swap(f,g);
  g=func_del(g);
}

/**
 @if en
 @brief Symbolic expressions: table bigger size.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `__func_table_size[i]`, `2*(func_asize(f))-1`.
 @code{.c}
 int result = func_table_bigger_size(f);
 @endcode
 @see func_is_table(), func_asize()
 @else
 @brief 数式処理の記号表・拡大後・要素数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `__func_table_size[i]`, `2*(func_asize(f))-1`。
 @code{.c}
 int result = func_table_bigger_size(f);
 @endcode
 @see func_is_table(), func_asize()
 @endif
 */
int func_table_bigger_size(func_t *f)
{
  int i;
  if(!func_is_table(f)){ FUNC_ERROR_ARG1("func_table_bigger_size",f); }
  for(i=0; i<TABLE_SIZE_LIST_NUM; i++){
    if(func_asize(f)<__func_table_size[i]){ return __func_table_size[i]; }
  }
  return 2*(func_asize(f))-1;
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: table key index.
 @param[in] f Expression node f.
 @param[in] name Lookup or registration name.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `i`, `-1`.
 @code{.c}
 int result = func_table_key_index(f, name);
 @endcode
 @see func_is_table(), func_asize(), PJWHash(), char_eq(), func_key_name()
 @else
 @brief 数式処理の記号表・キー・添字。
 @param[in] f 式ノード f。
 @param[in] name 検索名または登録名。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `i`, `-1`。
 @code{.c}
 int result = func_table_key_index(f, name);
 @endcode
 @see func_is_table(), func_asize(), PJWHash(), char_eq(), func_key_name()
 @endif
 */
int func_table_key_index(func_t *f, char *name)
{
  int i,k,n;
  if(f==NULL || !func_is_table(f) || func_asize(f)<=0 || name==NULL){ FUNC_ERROR_ARG1("func_table_key_index",f); }
  n=PJWHash(name);
  i=(n % func_asize(f));
  if(f->a[i]==NULL || char_eq(func_key_name(f->a[i]),name)){ return i; }
  k=i;
  do{
    if(++i>=func_asize(f)){ i=0; }
    if(f->a[i]==NULL || char_eq(func_key_name(f->a[i]),name)){ return i; }
  }while(k!=i);
  return -1;
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: key name.
 @param[in] f Expression node f.
 @return Borrowed char *. Do not free separately.
 @details Return expressions include `NULL`, `func_builtin_name(f)`, `func_def_name(f)`.
 @code{.c}
 char * result = func_key_name(f);
 @endcode
 @see func_is_builtin(), func_is_def()
 @else
 @brief 数式処理のキー・名前。
 @param[in] f 式ノード f。
 @return 借用する char *。単独では解放しない。
 @details 戻り式の例は `NULL`, `func_builtin_name(f)`, `func_def_name(f)`。
 @code{.c}
 char * result = func_key_name(f);
 @endcode
 @see func_is_builtin(), func_is_def()
 @endif
 */
char *func_key_name(func_t *f)
{
  if     (f==NULL)           { return NULL; }
  else if(func_is_builtin(f)){ return func_builtin_name(f); }
  else if(func_is_def(f))    { return func_def_name(f); }
  else                       { return NULL; }
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: table.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_table();
 @endcode
 @see func_new(), func_a_resize()
 @else
 @brief 数式処理の記号表。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_table();
 @endcode
 @see func_new(), func_a_resize()
 @endif
 */
func_t *func_table(void)
{
  func_t *f=NULL;
  f=func_new(__func_table);
  func_a_resize(f,__func_table_size[0]);
  return f;
}

/**
 @if en
 @brief Symbolic expressions: table bigger.
 @param[in] g Expression node g.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Return expressions include `f`.
 @code{.c}
 func_t * result = func_table_bigger(g);
 @endcode
 @see func_new(), func_a_resize(), func_table_bigger_size()
 @else
 @brief 数式処理の記号表・拡大後。
 @param[in] g 式ノード g。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_table_bigger(g);
 @endcode
 @see func_new(), func_a_resize(), func_table_bigger_size()
 @endif
 */
func_t *func_table_bigger(func_t *g)
{
  func_t *f=NULL;
  f=func_new(__func_table);
  func_a_resize(f,func_table_bigger_size(g));
  return f;
}


////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: print table.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_print_table(f);
 @endcode
 @see func_asize(), func_aget(), func_print()
 @else
 @brief 数式処理の表示・記号表。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_print_table(f);
 @endcode
 @see func_asize(), func_aget(), func_print()
 @endif
 */
void func_print_table(func_t *f)
{
  int i;
  printf("{\n");
  for(i=0; i<func_asize(f); i++){
    if(func_aget(f,i)!=NULL){      
      printf("[%d] ",i);
      //      if(func_key_name(func_aget(f,i))==NULL){ printf("NULL"); }
      //      else{ printf("%s",func_key_name(func_aget(f,i))); }
      //      printf(" => ");
      func_print(func_aget(f,i));
      printf("\n");
    }
  }
  printf("}");
}

////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for table.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_TABLE`, `amax = FUNC_NOLIMIT`, `print = func_print_table`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_table_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief table の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_TABLE`, `amax = FUNC_NOLIMIT`, `print = func_print_table`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_table_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_table_new(void)
{
  func_t *f=func_builtin_new(__func_table);
  func_builtin_p(f)->order=FUNC_ORDER_TABLE;
  func_builtin_p(f)->amax=FUNC_NOLIMIT;
  func_builtin_p(f)->print=func_print_table;
  return f;
}

//EOF
