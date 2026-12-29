/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <limits.h>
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

#define FR(f) libis_func_retain(f)

///////////////////////////////////////////////

static func_t *__func_scope_current=NULL;

///////////////////////////////////////////////

/**
 @if en
 @brief Look up name starting at scope n and proceeding outwards.
 @param[in] n Scope distance. Zero selects the current scope. The absolute value must not exceed the nesting depth.
 @param[in] name Lookup or registration name.
 @return Borrowed matching entry or NULL if the name is not found.
 @details Failure path: LIBIS_FAIL.
 @code{.c}
 func_t * result = libis_func_scope_find(n, name);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_scope(), libis_func_aget(), libis_func_table_find()
 @else
 @brief スコープ n から外側へ順に name を検索する。
 @param[in] n スコープの距離。0 は現在位置。絶対値が入れ子の深さを超えない値を指定する。
 @param[in] name 検索名または登録名。
 @return 該当する項目を借用する。見つからなければ NULL。
 @details 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_t * result = libis_func_scope_find(n, name);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_scope(), libis_func_aget(), libis_func_table_find()
 @endif
 */
func_t *libis_func_scope_find(int n, char *name)
{
  func_t *f=NULL,*scope=NULL,*table=NULL;
  libis_func_init();
  if(!libis_func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in libis_func_scope_find.\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  scope=libis_func_scope(n);
  do{
    if(!libis_func_is_scope(scope)){ ERROR_EXIT("Error in libis_func_scope_find.\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
    table=libis_func_aget(scope,2);
    f=libis_func_table_find(table,name);
    scope=libis_func_aget(scope,0);
  }while(f==NULL && scope!=NULL);
  return f;
}

///////////////////////////////////////////////

/**
 @if en
 @brief Transfer f to the symbol table of scope n.
 @param[in] n Scope distance. Zero selects the current scope. The absolute value must not exceed the nesting depth.
 @param[in] f Transfer a named entry whose key is not an independent variable in this scope.
 @details No return value. Invalid arguments enter the expression error handler. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_func_scope_set(n, f);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_scope(), libis_func_aget(), libis_func_key_name()
 @else
 @brief f の所有権をスコープ n の記号表に移す。
 @param[in] n スコープの距離。0 は現在位置。絶対値が入れ子の深さを超えない値を指定する。
 @param[in] f このスコープの独立変数と名前が重複しない項目の所有権を渡す。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_func_scope_set(n, f);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_scope(), libis_func_aget(), libis_func_key_name()
 @endif
 */
void libis_func_scope_set(int n, func_t *f)
{
  int i;
  func_t *scope=NULL,*vlist=NULL,*table=NULL;
  libis_func_init();
  if(!libis_func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in libis_func_scope_set.\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  scope=libis_func_scope(n);
  if(!libis_func_is_scope(scope)){ ERROR_EXIT("Error in libis_func_scope_set.\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  vlist=libis_func_aget(scope,1);
  table=libis_func_aget(scope,2);
  if(libis_func_key_name(f)==NULL){ FUNC_ERROR_ARG1("libis_func_scope_set",f); }
  if((i=libis_strings_index(libis_func_strings_p(vlist),libis_func_key_name(f)))>=0){
    printf("Error in libis_func_scope_set(int n, func_t *f) with f="); libis_func_print(f); printf(".\n");
    printf("The f is already set as the independent variable '#%d'.\n",i);
    LIBIS_FAIL();
  }
  libis_func_table_set(table,f);
}

///////////////////////////////////////////////

/**
 @if en
 @brief Initialize the symbolic evaluation environment.
 @details No return value.
 @code{.c}
 libis_func_init();
 @endcode
 @see libis_func_scope_new(), libis_func_import_basic()
 @else
 @brief 数式評価の環境を初期化する。
 @details 戻り値なし。
 @code{.c}
 libis_func_init();
 @endcode
 @see libis_func_scope_new(), libis_func_import_basic()
 @endif
 */
void libis_func_init(void)
{
  if(__func_scope_current==NULL){
    __func_scope_current=libis_func_scope_new(NULL,NULL);
    libis_func_import_basic(0);
  }
}

/**
 @if en
 @brief Release the symbolic evaluation environment.
 @details No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_func_clear();
 @endcode
 @see libis_func_is_scope(), libis_func_a_del_not_op_op(), libis_func_a_del_not_op(), libis_func_aget(), libis_func_del()
 @else
 @brief 数式評価の環境を解放する。
 @details 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_func_clear();
 @endcode
 @see libis_func_is_scope(), libis_func_a_del_not_op_op(), libis_func_a_del_not_op(), libis_func_aget(), libis_func_del()
 @endif
 */
void libis_func_clear(void)
{
  func_t *previous=NULL;
  while(__func_scope_current!=NULL){
    if(!libis_func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in libis_func_clear.\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
    // delete table except for built-in op
    libis_func_a_del_not_op_op(__func_scope_current->a[2],libis_func_is_builtin,libis_func_is_def);
    libis_func_a_del_not_op(__func_scope_current->a[2],libis_func_is_builtin);
    // delete scope
    previous=libis_func_aget(__func_scope_current,0);
    __func_scope_current->a[0]=NULL;
    __func_scope_current=libis_func_del(__func_scope_current);
    // go to previous
    __func_scope_current=previous;

  }
}

///////////////////////////////////////////////

/**
 @if en
 @brief Register the variables of scope n in its symbol table.
 @param[in] n Scope distance. Zero selects the current scope. The absolute value must not exceed the nesting depth.
 @details No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_func_scope_init_vlist_to_table(n);
 @endcode
 @see libis_func_init(), libis_func_scope(), libis_func_is_scope(), libis_func_aget(), libis_func_strings_size()
 @else
 @brief スコープ n の変数リストをその記号表に登録する。
 @param[in] n スコープの距離。0 は現在位置。絶対値が入れ子の深さを超えない値を指定する。
 @details 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_func_scope_init_vlist_to_table(n);
 @endcode
 @see libis_func_init(), libis_func_scope(), libis_func_is_scope(), libis_func_aget(), libis_func_strings_size()
 @endif
 */
void libis_func_scope_init_vlist_to_table(int n)
{
  int i;
  func_t *scope=NULL,*table=NULL,*vlist=NULL;
  libis_func_init();
  scope=libis_func_scope(n);
  if(!libis_func_is_scope(scope)){ ERROR_EXIT("Error in libis_func_scope_init_vlist_to_table(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  vlist=libis_func_aget(scope,1);
  table=libis_func_aget(scope,2);
  for(i=0; i<libis_func_strings_size(vlist); i++){
    libis_func_table_set(table,libis_func_def(libis_func_strings_at(vlist,i),libis_func_var1(i,1),0,0));
  }
}

///////////////////////////////////////////////

/**
 @if en
 @brief Borrow the symbol table of scope n.
 @param[in] n Scope distance. Zero selects the current scope. The absolute value must not exceed the nesting depth.
 @return Borrowed node. Retain it before releasing its owner.
 @details Failure path: LIBIS_FAIL.
 @code{.c}
 func_t * result = libis_func_scope_table(n);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_scope()
 @else
 @brief スコープ n の記号表を借用する。
 @param[in] n スコープの距離。0 は現在位置。絶対値が入れ子の深さを超えない値を指定する。
 @return 借用ノード。所有元を解放した後も使う場合は事前に libis_func_retain() する。
 @details 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_t * result = libis_func_scope_table(n);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_scope()
 @endif
 */
func_t *libis_func_scope_table(int n)
{
  func_t *scope=NULL;
  libis_func_init();
  if(!libis_func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in libis_func_scope_table(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  scope=libis_func_scope(n);
  if(!libis_func_is_scope(scope)){ ERROR_EXIT("Error in libis_func_scope_table(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  return libis_func_aget(scope,2);
}

/**
 @if en
 @brief Borrow the variable list of scope n.
 @param[in] n Scope distance. Zero selects the current scope. The absolute value must not exceed the nesting depth.
 @return Borrowed node. Retain it before releasing its owner.
 @details Failure path: LIBIS_FAIL.
 @code{.c}
 func_t * result = libis_func_scope_vlist(n);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_scope()
 @else
 @brief スコープ n の変数リストを借用する。
 @param[in] n スコープの距離。0 は現在位置。絶対値が入れ子の深さを超えない値を指定する。
 @return 借用ノード。所有元を解放した後も使う場合は事前に libis_func_retain() する。
 @details 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_t * result = libis_func_scope_vlist(n);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_scope()
 @endif
 */
func_t *libis_func_scope_vlist(int n)
{
  func_t *scope=NULL;
  libis_func_init();
  if(!libis_func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in libis_func_scope_vlist(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  scope=libis_func_scope(n);
  if(!libis_func_is_scope(scope)){ ERROR_EXIT("Error in libis_func_scope_vlist(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  return libis_func_aget(scope,1);
}

/**
 @if en
 @brief Borrow the parent of scope n.
 @param[in] n Scope distance. Zero selects the current scope. The absolute value must not exceed the nesting depth.
 @return Borrowed parent node, or NULL for the outermost scope.
 @details Failure path: LIBIS_FAIL.
 @code{.c}
 func_t * result = libis_func_scope_previous(n);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_scope()
 @else
 @brief スコープ n の一つ外側のスコープを借用する。
 @param[in] n スコープの距離。0 は現在位置。絶対値が入れ子の深さを超えない値を指定する。
 @return 親ノードを借用する。最外スコープなら NULL。
 @details 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_t * result = libis_func_scope_previous(n);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_scope()
 @endif
 */
func_t *libis_func_scope_previous(int n)
{
  func_t *scope=NULL;
  libis_func_init();
  if(!libis_func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in libis_func_scope_previous(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  scope=libis_func_scope(n);
  if(!libis_func_is_scope(scope)){ ERROR_EXIT("Error in libis_func_scope_previous(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  return libis_func_aget(scope,0);
}

/**
 @if en
 @brief Return the scope abs(n) levels outside the current scope.
 @param[in] n Scope distance. Zero selects the current scope. The absolute value must not exceed the nesting depth.
 @return Borrowed node. Retain it before releasing its owner.
 @details Failure path: LIBIS_FAIL.
 @code{.c}
 func_t * result = libis_func_scope(n);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_aget()
 @else
 @brief 現在位置から abs(n) 階層外側のスコープを取得。
 @param[in] n スコープの距離。0 は現在位置。絶対値が入れ子の深さを超えない値を指定する。
 @return 借用ノード。所有元を解放した後も使う場合は事前に libis_func_retain() する。
 @details 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_t * result = libis_func_scope(n);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_aget()
 @endif
 */
func_t *libis_func_scope(int n)
{
  int i;
  func_t *f=NULL;
  libis_func_init();
  if(!libis_func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in libis_func_scope(int n).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  if(n==INT_MIN) LIBIS_FAIL();
  n=abs(n);
  f=__func_scope_current;
  for(i=0; i<n; i++){
    f=libis_func_aget(f,0);
    if(f==NULL || !libis_func_is_scope(f)){ ERROR_EXIT("Error in libis_func_scope(int n).\nNo scope with n=%d.\n",n); }
  }
  return f;
}

///////////////////////////////////////////////

/**
 @if en
 @brief Leave the current scope and restore its parent. The outermost scope cannot be ended this way.
 @details No return value. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_func_scope_end();
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_a_del_not_op_op(), libis_func_a_del_not_op(), libis_func_del()
 @else
 @brief 現在のスコープを終了して親に戻る。最外スコープには使えない。
 @details 戻り値なし。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_func_scope_end();
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_a_del_not_op_op(), libis_func_a_del_not_op(), libis_func_del()
 @endif
 */
void libis_func_scope_end(void)
{
  func_t *previous=NULL;
  libis_func_init();
  if(!libis_func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in libis_func_scope_end().\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  previous=__func_scope_current->a[0];
  if(previous==NULL){ ERROR_EXIT("Error in libis_func_scope_end().\nThe default scope cannot be cleared.\n%s",""); }
  // delete table except for built-in op
  libis_func_a_del_not_op_op(__func_scope_current->a[2],libis_func_is_builtin,libis_func_is_def);
  libis_func_a_del_not_op(__func_scope_current->a[2],libis_func_is_builtin);
  // delete scope
  __func_scope_current->a[0]=NULL;
  __func_scope_current=libis_func_del(__func_scope_current);
  // change current scope
  __func_scope_current=previous;
}

/**
 @if en
 @brief Enter a new scope and register the supplied variable names.
 @param[in] vlist Transfer a strings node containing variable names, or pass NULL for an empty list.
 @details No return value. Invalid arguments enter the expression error handler. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_func_scope_begin(vlist);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_is_strings(), libis_func_scope_new(), libis_func_scope_init_vlist_to_table()
 @else
 @brief 新しいスコープを開始し、指定した変数名を登録する。
 @param[in] vlist 変数名を格納した strings ノードの所有権を渡す。空のリストには NULL を指定できる。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_func_scope_begin(vlist);
 @endcode
 @see libis_func_init(), libis_func_is_scope(), libis_func_is_strings(), libis_func_scope_new(), libis_func_scope_init_vlist_to_table()
 @endif
 */
void libis_func_scope_begin(func_t *vlist)
{
  libis_func_init();
  if(!libis_func_is_scope(__func_scope_current)){ ERROR_EXIT("Error in libis_func_scope_begin(strings).\nThe global variable '__func_scope_current' is destroyed.\n%s",""); }
  if(!(vlist==NULL || libis_func_is_strings(vlist))){ FUNC_ERROR_ARG1("libis_func_scope_begin",vlist); }
  __func_scope_current=libis_func_scope_new(__func_scope_current,vlist);
  libis_func_scope_init_vlist_to_table(0);
}


///////////////////////////////////////////////

/**
 @if en
 @brief Print the scope and its entries.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_print_scope(f);
 @endcode
 @see libis_func_print(), libis_func_aget()
 @else
 @brief スコープとその項目を表示する。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_print_scope(f);
 @endcode
 @see libis_func_print(), libis_func_aget()
 @endif
 */
void libis_func_print_scope(func_t *f)
{
  printf("scope_vlist="); libis_func_print(libis_func_aget(f,1)); printf("\n");
  printf("scope_table="); libis_func_print(libis_func_aget(f,2)); printf("\n");
  if(libis_func_aget(f,0)==NULL){ printf("scope_previous=NULL\n"); }
  else{ printf("scope_previous=0x%" PRIxPTR "\n", (uintptr_t)libis_func_aget(f,0)); libis_func_print(libis_func_aget(f,0)); }
}

///////////////////////////////////////////////

static char *__func_scope="@s";

///////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for scope.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_SCOPE`, `amin = 3`, `amax = 3`, `print = libis_func_print_scope`.
 @code{.c}
 func_t * result = libis_func_op_scope_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief scope の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_SCOPE`, `amin = 3`, `amax = 3`, `print = libis_func_print_scope`。
 @code{.c}
 func_t * result = libis_func_op_scope_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_scope_new(void)
{
  func_t *f=libis_func_builtin_new(__func_scope);
  libis_func_builtin_p(f)->order=FUNC_ORDER_SCOPE;
  libis_func_builtin_p(f)->amin=3;
  libis_func_builtin_p(f)->amax=3;
  libis_func_builtin_p(f)->print=libis_func_print_scope;
  return f;
}

/**
 @if en
 @brief Create a scope with an empty symbol table without making it current.
 @param[in] previous Transfer the parent scope reference, or pass NULL for no parent.
 @param[in] vlist Transfer a strings node containing variable names, or pass NULL for an empty list.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_scope_new(previous, vlist);
 @endcode
 @see libis_func_new(), libis_func_is_scope(), libis_func_is_strings(), libis_func_aset(), libis_func_strings()
 @else
 @brief 記号表が空のスコープを作る。現在のスコープは変更しない。
 @param[in] previous 親スコープの参照を渡す。親がなければ NULL。
 @param[in] vlist 変数名を格納した strings ノードの所有権を渡す。空のリストには NULL を指定できる。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_scope_new(previous, vlist);
 @endcode
 @see libis_func_new(), libis_func_is_scope(), libis_func_is_strings(), libis_func_aset(), libis_func_strings()
 @endif
 */
func_t *libis_func_scope_new(func_t *previous, func_t *vlist)
{
  func_t *f=NULL;
  f=libis_func_new(__func_scope);
  if(!(previous==NULL || libis_func_is_scope(previous)) || !(vlist==NULL || libis_func_is_strings(vlist))){ FUNC_ERROR_ARG2("libis_func_scope_new",previous,vlist); }
  libis_func_aset(f,0,previous);
  if(vlist==NULL){ libis_func_aset(f,1,libis_func_strings(0)); }else{ libis_func_aset(f,1,vlist); }
  libis_func_aset(f,2,libis_func_table());
  return f;
}

/**
 @if en
 @brief Test for scope.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_scope(f);
 @endcode
 @see func_scope.c
 @else
 @brief スコープかどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_scope(f);
 @endcode
 @see func_scope.c
 @endif
 */
int libis_func_is_scope(func_t *f)
{
  return libis_func_is(f,__func_scope);
}


//EOF
