/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<inttypes.h>
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_strings.h"
#include"is_print.h"
#include"is_func.h"
#include"is_strings.h"
#include"GeneralHashFunctions.h"

#define FR(f) func_retain(f)

///////////////////////////////////////////////

static func_t *__func_scope_current=NULL;

///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: scope find.
 @param[in] n Integer count, index or exponent for this operation.
 @param[in] name Lookup or registration name.
 @return Borrowed node. Retain it before releasing its owner.
 @details Failure path: LIBIS_FAIL. Return expressions include `f`.
 @code{.c}
 func_t * result = func_scope_find(n, name);
 @endcode
 @see func_init(), func_is_scope(), func_scope(), func_aget(), func_table_find()
 @else
 @brief 数式処理のスコープ・検索。
 @param[in] n 処理対象の個数、添字または指数。
 @param[in] name 検索名または登録名。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_scope_find(n, name);
 @endcode
 @see func_init(), func_is_scope(), func_scope(), func_aget(), func_table_find()
 @endif
 */
func_t *func_scope_find(int n, char *name)
{
  func_t *f=NULL,*scope=NULL,*table=NULL;
  func_init();
  if(!func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in func_scope_find.\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  scope=func_scope(n);
  do{
    if(!func_is_scope(scope)){ ERROR_EXIT("Error in func_scope_find.\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
    table=func_aget(scope,2);
    f=func_table_find(table,name);
    scope=func_aget(scope,0);
  }while(f==NULL && scope!=NULL);
  return f;
}

///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: scope set.
 @param[in] n Integer count, index or exponent for this operation.
 @param[in] f Expression node f.
 @details No return value. Invalid arguments enter the expression error handler. Failure path: LIBIS_FAIL.
 @code{.c}
 func_scope_set(n, f);
 @endcode
 @see func_init(), func_is_scope(), func_scope(), func_aget(), func_key_name()
 @else
 @brief 数式処理のスコープ・設定。
 @param[in] n 処理対象の個数、添字または指数。
 @param[in] f 式ノード f。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_scope_set(n, f);
 @endcode
 @see func_init(), func_is_scope(), func_scope(), func_aget(), func_key_name()
 @endif
 */
void func_scope_set(int n, func_t *f)
{
  int i;
  func_t *scope=NULL,*vlist=NULL,*table=NULL;
  func_init();
  if(!func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in func_scope_set.\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  scope=func_scope(n);
  if(!func_is_scope(scope)){ ERROR_EXIT("Error in func_scope_set.\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  vlist=func_aget(scope,1);
  table=func_aget(scope,2);
  if(func_key_name(f)==NULL){ FUNC_ERROR_ARG1("func_scope_set",f); }
  if((i=strings_index(func_strings_p(vlist),func_key_name(f)))>=0){
    printf("Error in func_scope_set(func_t *f) with f="); func_print(f); printf(".\n");
    printf("The f is already set as the independent variable '#%d'.\n",i);
    LIBIS_FAIL();
  }
  func_table_set(table,f);
}

///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: init.
 @details No return value.
 @code{.c}
 func_init();
 @endcode
 @see func_scope_new(), func_import_basic()
 @else
 @brief 数式処理の初期化。
 @details 戻り値なし。
 @code{.c}
 func_init();
 @endcode
 @see func_scope_new(), func_import_basic()
 @endif
 */
void func_init(void)
{
  if(__func_scope_current==NULL){
    __func_scope_current=func_scope_new(NULL,NULL);
    func_import_basic(0);
  }
}

/**
 @if en
 @brief Symbolic expressions: clear.
 @details No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 func_clear();
 @endcode
 @see func_is_scope(), func_a_del_not_op_op(), func_a_del_not_op(), func_aget(), func_del()
 @else
 @brief 数式処理の消去。
 @details 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_clear();
 @endcode
 @see func_is_scope(), func_a_del_not_op_op(), func_a_del_not_op(), func_aget(), func_del()
 @endif
 */
void func_clear(void)
{
  func_t *previous=NULL;
  while(__func_scope_current!=NULL){
    if(!func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in func_clear.\nThe global variable '__func_scope_end' is destroyed.\n%s",""); }
    // delete table except for bulit-in op
    func_a_del_not_op_op(__func_scope_current->a[2],func_is_builtin,func_is_def);
    func_a_del_not_op(__func_scope_current->a[2],func_is_builtin);
    // delete scope
    previous=func_aget(__func_scope_current,0);   
    __func_scope_current->a[0]=NULL;
    __func_scope_current=func_del(__func_scope_current);
    // go to previous
    __func_scope_current=previous;

  }
}

///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: scope init vlist to table.
 @param[in] n Integer count, index or exponent for this operation.
 @details No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 func_scope_init_vlist_to_table(n);
 @endcode
 @see func_init(), func_scope(), func_is_scope(), func_aget(), func_strings_size()
 @else
 @brief 数式処理のスコープ・初期化・変数リスト・to・記号表。
 @param[in] n 処理対象の個数、添字または指数。
 @details 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_scope_init_vlist_to_table(n);
 @endcode
 @see func_init(), func_scope(), func_is_scope(), func_aget(), func_strings_size()
 @endif
 */
void func_scope_init_vlist_to_table(int n)
{
  int i;
  func_t *scope=NULL,*table=NULL,*vlist=NULL;
  func_init();
  scope=func_scope(n);
  if(!func_is_scope(scope)){ ERROR_EXIT("Error in func_scope_init_vlist_to_table(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  vlist=func_aget(scope,1);
  table=func_aget(scope,2);
  for(i=0; i<func_strings_size(vlist); i++){
    func_table_set(table,func_def(func_strings_at(vlist,i),func_var1(i,1),0,0));
  }
}

///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: scope table.
 @param[in] n Integer count, index or exponent for this operation.
 @return Borrowed node. Retain it before releasing its owner.
 @details Failure path: LIBIS_FAIL. Return expressions include `func_aget(scope,2)`.
 @code{.c}
 func_t * result = func_scope_table(n);
 @endcode
 @see func_init(), func_is_scope(), func_scope()
 @else
 @brief 数式処理のスコープ・記号表。
 @param[in] n 処理対象の個数、添字または指数。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `func_aget(scope,2)`。
 @code{.c}
 func_t * result = func_scope_table(n);
 @endcode
 @see func_init(), func_is_scope(), func_scope()
 @endif
 */
func_t *func_scope_table(int n)
{
  func_t *scope=NULL;
  func_init();
  if(!func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in func_scope_table(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  scope=func_scope(n);
  if(!func_is_scope(scope)){ ERROR_EXIT("Error in func_scope_table(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  return func_aget(scope,2);
}

/**
 @if en
 @brief Symbolic expressions: scope vlist.
 @param[in] n Integer count, index or exponent for this operation.
 @return Borrowed node. Retain it before releasing its owner.
 @details Failure path: LIBIS_FAIL. Return expressions include `func_aget(scope,1)`.
 @code{.c}
 func_t * result = func_scope_vlist(n);
 @endcode
 @see func_init(), func_is_scope(), func_scope()
 @else
 @brief 数式処理のスコープ・変数リスト。
 @param[in] n 処理対象の個数、添字または指数。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `func_aget(scope,1)`。
 @code{.c}
 func_t * result = func_scope_vlist(n);
 @endcode
 @see func_init(), func_is_scope(), func_scope()
 @endif
 */
func_t *func_scope_vlist(int n)
{
  func_t *scope=NULL;
  func_init();
  if(!func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in func_scope_vlist(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  scope=func_scope(n);
  if(!func_is_scope(scope)){ ERROR_EXIT("Error in func_scope_vlist(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  return func_aget(scope,1);
}

/**
 @if en
 @brief Symbolic expressions: scope previous.
 @param[in] n Integer count, index or exponent for this operation.
 @return Borrowed node. Retain it before releasing its owner.
 @details Failure path: LIBIS_FAIL. Return expressions include `func_aget(scope,0)`.
 @code{.c}
 func_t * result = func_scope_previous(n);
 @endcode
 @see func_init(), func_is_scope(), func_scope()
 @else
 @brief 数式処理のスコープ・外側。
 @param[in] n 処理対象の個数、添字または指数。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `func_aget(scope,0)`。
 @code{.c}
 func_t * result = func_scope_previous(n);
 @endcode
 @see func_init(), func_is_scope(), func_scope()
 @endif
 */
func_t *func_scope_previous(int n)
{
  func_t *scope=NULL;
  func_init();
  if(!func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in func_scope_previous(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  scope=func_scope(n);
  if(!func_is_scope(scope)){ ERROR_EXIT("Error in func_scope_previous(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  return func_aget(scope,0);
}

/**
 @if en
 @brief Return the scope abs(n) levels outside the current scope.
 @param[in] n Integer count, index or exponent for this operation.
 @return Borrowed node. Retain it before releasing its owner.
 @details Failure path: LIBIS_FAIL. Return expressions include `f`.
 @code{.c}
 func_t * result = func_scope(n);
 @endcode
 @see func_init(), func_is_scope(), func_aget()
 @else
 @brief 現在位置から abs(n) 階層外側のスコープを取得。
 @param[in] n 処理対象の個数、添字または指数。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_scope(n);
 @endcode
 @see func_init(), func_is_scope(), func_aget()
 @endif
 */
func_t *func_scope(int n)
{
  int i;
  func_t *f=NULL;
  func_init();
  if(!func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in func_scope(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  n=abs(n);
  f=__func_scope_current;
  for(i=0; i<n; i++){
    f=func_aget(f,0);
    if(f==NULL || !func_is_scope(f)){ ERROR_EXIT("Error in func_scope(int n).\nNo scope with n=%d.\n",n); }
  }
  return f;
}

///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: scope end.
 @details No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 func_scope_end();
 @endcode
 @see func_init(), func_is_scope(), func_a_del_not_op_op(), func_a_del_not_op(), func_del()
 @else
 @brief 数式処理のスコープ・終了。
 @details 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_scope_end();
 @endcode
 @see func_init(), func_is_scope(), func_a_del_not_op_op(), func_a_del_not_op(), func_del()
 @endif
 */
void func_scope_end(void)
{
  func_t *previous=NULL;
  func_init();
  if(!func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in func_scope_end().\nThe global variable '__func_scope_end' is destroyed.\n%s",""); }
  previous=__func_scope_current->a[0];
  if(previous==NULL){ ERROR_EXIT("Error in func_scope_end().\nThe default scope cannot be cleared.\n%s",""); }
  // delete table except for bulit-in op
  func_a_del_not_op_op(__func_scope_current->a[2],func_is_builtin,func_is_def);
  func_a_del_not_op(__func_scope_current->a[2],func_is_builtin);
  // delete scope
  __func_scope_current->a[0]=NULL;
  __func_scope_current=func_del(__func_scope_current);
  // change current scope
  __func_scope_current=previous;
}

/**
 @if en
 @brief Symbolic expressions: scope begin.
 @param[in,out] vlist Expression to update.
 @details No return value. Invalid arguments enter the expression error handler. Failure path: LIBIS_FAIL.
 @code{.c}
 func_scope_begin(vlist);
 @endcode
 @see func_init(), func_is_scope(), func_is_strings(), func_scope_new(), func_scope_init_vlist_to_table()
 @else
 @brief 数式処理のスコープ・開始。
 @param[in,out] vlist 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_scope_begin(vlist);
 @endcode
 @see func_init(), func_is_scope(), func_is_strings(), func_scope_new(), func_scope_init_vlist_to_table()
 @endif
 */
void func_scope_begin(func_t *vlist)
{
  func_init();
  if(!func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in func_scope_begin(strings).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  if(!(vlist==NULL || func_is_strings(vlist))){ FUNC_ERROR_ARG1("func_scope_begin",vlist); }
  __func_scope_current=func_scope_new(__func_scope_current,vlist);
  func_scope_init_vlist_to_table(0);
}


///////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: print scope.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 func_print_scope(f);
 @endcode
 @see func_print(), func_aget()
 @else
 @brief 数式処理の表示・スコープ。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 func_print_scope(f);
 @endcode
 @see func_print(), func_aget()
 @endif
 */
void func_print_scope(func_t *f)
{
  printf("scope_vlist="); func_print(func_aget(f,1)); printf("\n"); 
  printf("scope_table="); func_print(func_aget(f,2)); printf("\n");
  if(func_aget(f,0)==NULL){ printf("scope_previous=NULL\n"); }
  else{ printf("scope_previous=0x%" PRIxPTR "\n", (uintptr_t)func_aget(f,0)); func_print(func_aget(f,0)); }
}

///////////////////////////////////////////////

static char *__func_scope="@s";

///////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for scope.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Registered fields: `order = FUNC_ORDER_SCOPE`, `amin = 3`, `amax = 3`, `print = func_print_scope`. Return expressions include `f`.
 @code{.c}
 func_t * result = func_op_scope_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @else
 @brief scope の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_SCOPE`, `amin = 3`, `amax = 3`, `print = func_print_scope`。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_op_scope_new();
 @endcode
 @see func_builtin_new(), func_builtin_p()
 @endif
 */
func_t *func_op_scope_new(void)
{
  func_t *f=func_builtin_new(__func_scope);
  func_builtin_p(f)->order=FUNC_ORDER_SCOPE;
  func_builtin_p(f)->amin=3;
  func_builtin_p(f)->amax=3;
  func_builtin_p(f)->print=func_print_scope;
  return f;
}

/**
 @if en
 @brief Construct scope.
 @param[in] previous Transfer one owned reference.
 @param[in] vlist Transfer one owned reference.
 @return Result reference. Check for NULL. Release an owned result with func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Return expressions include `f`.
 @code{.c}
 func_t * result = func_scope_new(previous, vlist);
 @endcode
 @see func_new(), func_is_scope(), func_is_strings(), func_aset(), func_strings()
 @else
 @brief スコープを生成。
 @param[in] previous 所有する参照を一つ渡す。
 @param[in] vlist 所有する参照を一つ渡す。
 @return 結果の参照。NULL を確認し、所有する結果は func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `f`。
 @code{.c}
 func_t * result = func_scope_new(previous, vlist);
 @endcode
 @see func_new(), func_is_scope(), func_is_strings(), func_aset(), func_strings()
 @endif
 */
func_t *func_scope_new(func_t *previous, func_t *vlist)
{
  func_t *f=NULL;
  f=func_new(__func_scope);
  if(!(previous==NULL || func_is_scope(previous)) || !(vlist==NULL || func_is_strings(vlist))){ FUNC_ERROR_ARG2("func_scope_new",previous,vlist); }
  func_aset(f,0,previous);
  if(vlist==NULL){ func_aset(f,1,func_strings(0)); }else{ func_aset(f,1,vlist); }
  func_aset(f,2,func_table());
  return f;
}

/**
 @if en
 @brief Test for scope.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @details Return expressions include `func_is(f,__func_scope)`.
 @code{.c}
 int result = func_is_scope(f);
 @endcode
 @see func_scope.c
 @else
 @brief スコープかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @details 戻り式の例は `func_is(f,__func_scope)`。
 @code{.c}
 int result = func_is_scope(f);
 @endcode
 @see func_scope.c
 @endif
 */
int func_is_scope(func_t *f)
{
  return func_is(f,__func_scope);
}


//EOF
