/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <limits.h>
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_func.h"
#include"GeneralHashFunctions.h"

#define FR(f) libis_func_retain(f)

#define TABLE_SIZE_LIST_NUM 12
int __func_table_size[]={ 97,241,397,499,743,997,1499,1999,3989,4999,7499,9973 };

/////////////////////////////////////////////////////////////////////////

static char *__func_table="@T";

/**
 @if en
 @brief Test for table.
 @param[in] f Expression node f.
 @return Nonzero when true, zero otherwise.
 @code{.c}
 int result = libis_func_is_table(f);
 @endcode
 @see func_table.c
 @else
 @brief 記号表かどうかを判定。
 @param[in] f 式ノード f。
 @return 真なら非ゼロ、偽なら 0。
 @code{.c}
 int result = libis_func_is_table(f);
 @endcode
 @see func_table.c
 @endif
 */
int libis_func_is_table(func_t *f)
{
  return libis_func_is(f,__func_table);
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Borrow the entry named by name, or return NULL if absent.
 @param[in] f Expression node f.
 @param[in] name Lookup or registration name.
 @return Borrowed node. Retain it before releasing its owner.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 func_t * result = libis_func_table_find(f, name);
 @endcode
 @see libis_func_is_table(), libis_func_table_key_index(), libis_func_asize()
 @else
 @brief name に対応する項目を借用する。見つからない場合は NULL を返す。
 @param[in] f 式ノード f。
 @param[in] name 検索名または登録名。
 @return 借用ノード。所有元を解放した後も使う場合は事前に libis_func_retain() する。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_t * result = libis_func_table_find(f, name);
 @endcode
 @see libis_func_is_table(), libis_func_table_key_index(), libis_func_asize()
 @endif
 */
func_t *libis_func_table_find(func_t *f, char *name)
{
  int i;
  if(f==NULL || !libis_func_is_table(f)){ FUNC_ERROR_ARG1("libis_func_table_find",f); }
  i=libis_func_table_key_index(f,name);
  if(i>=0 && i<libis_func_asize(f)){ return libis_func_aget(f,i); }
  return NULL;
}

/**
 @if en
 @brief Store g under its own key, replacing any entry with that key.
 @param[in,out] f Expression to update.
 @param[in] g Transfer an owned reference to a named built-in operator or definition. Retain a separate reference before reuse.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_table_set(f, g);
 @endcode
 @see libis_func_is_table(), libis_func_key_name(), libis_func_table_key_index(), libis_func_asize(), libis_func_table_grow()
 @else
 @brief g のキーで項目を登録し、同じキーの項目があれば置き換える。
 @param[in,out] f 更新対象の式。
 @param[in] g 名前を持つ組み込み演算子または定義の参照を一つ渡す。再利用する場合は別に参照を保持する。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_table_set(f, g);
 @endcode
 @see libis_func_is_table(), libis_func_key_name(), libis_func_table_key_index(), libis_func_asize(), libis_func_table_grow()
 @endif
 */
void libis_func_table_set(func_t *f, func_t *g)
{
  int i;
  if(f==NULL || !libis_func_is_table(f) || libis_func_key_name(g)==NULL){ FUNC_ERROR_ARG2("libis_func_table_set",f,g); }
  i=libis_func_table_key_index(f,libis_func_key_name(g));
  if(i<0 || i>=libis_func_asize(f)){
    libis_func_table_grow(f);
    i=libis_func_table_key_index(f,libis_func_key_name(g));
  }
  libis_func_aset(f,i,g);
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Enlarge the table and reinsert its entries.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_table_grow(f);
 @endcode
 @see libis_func_is_table(), libis_func_table_new_bigger(), libis_func_asize(), libis_func_aget(), libis_func_key_name()
 @else
 @brief 記号表を拡張し、各項目を再配置する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_table_grow(f);
 @endcode
 @see libis_func_is_table(), libis_func_table_new_bigger(), libis_func_asize(), libis_func_aget(), libis_func_key_name()
 @endif
 */
void libis_func_table_grow(func_t *f)
{
  int i,k;
  func_t *g=NULL;
  if(f==NULL || !libis_func_is_table(f)){ FUNC_ERROR_ARG1("libis_func_table_grow",f); }
  g=libis_func_table_new_bigger(f);
  for(i=0; i<libis_func_asize(f); i++){
    if(libis_func_aget(f,i)!=NULL && libis_func_key_name(libis_func_aget(f,i))!=NULL){
      k=libis_func_table_key_index(g,libis_func_key_name(libis_func_aget(f,i)));
      if(k<0 || k>=libis_func_asize(g)){ FUNC_ERROR_ARG1("libis_func_table_grow",f); }
      libis_func_aset(g,k,FR(libis_func_aget(f,i)));
    }
  }
  libis_func_a_swap(f,g);
  g=libis_func_del(g);
}

/**
 @if en
 @brief Return the next table capacity, using twice the size minus one beyond the preset sizes.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_table_bigger_size(f);
 @endcode
 @see libis_func_is_table(), libis_func_asize()
 @else
 @brief 次の記号表の容量を返す。用意された容量を超える場合は現在の容量の 2 倍から 1 を引く。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_table_bigger_size(f);
 @endcode
 @see libis_func_is_table(), libis_func_asize()
 @endif
 */
int libis_func_table_bigger_size(func_t *f)
{
  int i;
  if(!libis_func_is_table(f)){ FUNC_ERROR_ARG1("libis_func_table_bigger_size",f); }
  for(i=0; i<TABLE_SIZE_LIST_NUM; i++){
    if(libis_func_asize(f)<__func_table_size[i]){ return __func_table_size[i]; }
  }
  if(libis_func_asize(f)>INT_MAX/2) LIBIS_FAIL();
  return 2*libis_func_asize(f)-1;
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Find the key or an empty slot by linear probing, returning -1 if neither is available.
 @param[in] f Expression node f.
 @param[in] name Lookup or registration name.
 @return Zero-based index of the key or an available slot, or −1 when the table is full and the key is absent.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_table_key_index(f, name);
 @endcode
 @see libis_func_is_table(), libis_func_asize(), libis_pjw_hash(), libis_char_eq(), libis_func_key_name()
 @else
 @brief 線形探索でキーまたは空き位置の添字を返す。どちらもなければ -1。
 @param[in] f 式ノード f。
 @param[in] name 検索名または登録名。
 @return キーまたは空き位置の 0 始まりの添字。満杯でキーもなければ −1。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_table_key_index(f, name);
 @endcode
 @see libis_func_is_table(), libis_func_asize(), libis_pjw_hash(), libis_char_eq(), libis_func_key_name()
 @endif
 */
int libis_func_table_key_index(func_t *f, char *name)
{
  int i,k,n;
  if(f==NULL || !libis_func_is_table(f) || libis_func_asize(f)<=0 || name==NULL){ FUNC_ERROR_ARG1("libis_func_table_key_index",f); }
  n=libis_pjw_hash(name);
  i=(n % libis_func_asize(f));
  if(f->a[i]==NULL || libis_char_eq(libis_func_key_name(f->a[i]),name)){ return i; }
  k=i;
  do{
    if(++i>=libis_func_asize(f)){ i=0; }
    if(f->a[i]==NULL || libis_char_eq(libis_func_key_name(f->a[i]),name)){ return i; }
  }while(k!=i);
  return -1;
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Borrow the key name associated with an entry.
 @param[in] f Expression node f.
 @return Borrowed name of a built-in operator or definition, or NULL if unavailable.
 @code{.c}
 char * result = libis_func_key_name(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_def()
 @else
 @brief 項目のキー名を借用する。
 @param[in] f 式ノード f。
 @return 組み込み演算子または定義の名前を借用する。取得できなければ NULL。
 @code{.c}
 char * result = libis_func_key_name(f);
 @endcode
 @see libis_func_is_builtin(), libis_func_is_def()
 @endif
 */
char *libis_func_key_name(func_t *f)
{
  if     (f==NULL)           { return NULL; }
  else if(libis_func_is_builtin(f)){ return libis_func_builtin_name(f); }
  else if(libis_func_is_def(f))    { return libis_func_def_name(f); }
  else                       { return NULL; }
}

/////////////////////////////////////////////////////////////////////////

/**
 @if en
 @brief Create an empty symbol table.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_table();
 @endcode
 @see libis_func_new(), libis_func_a_resize()
 @else
 @brief 空の記号表を作る。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_table();
 @endcode
 @see libis_func_new(), libis_func_a_resize()
 @endif
 */
func_t *libis_func_table(void)
{
  func_t *f=NULL;
  f=libis_func_new(__func_table);
  libis_func_a_resize(f,__func_table_size[0]);
  return f;
}

/**
 @if en
 @brief Create a larger empty table without copying entries from g.
 @param[in] g Expression node g.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @code{.c}
 func_t * result = libis_func_table_new_bigger(g);
 @endcode
 @see libis_func_new(), libis_func_a_resize(), libis_func_table_bigger_size()
 @else
 @brief g より大きい空の表を作る。項目はコピーしない。
 @param[in] g 式ノード g。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @code{.c}
 func_t * result = libis_func_table_new_bigger(g);
 @endcode
 @see libis_func_new(), libis_func_a_resize(), libis_func_table_bigger_size()
 @endif
 */
func_t *libis_func_table_new_bigger(func_t *g)
{
  func_t *f=NULL;
  f=libis_func_new(__func_table);
  libis_func_a_resize(f,libis_func_table_bigger_size(g));
  return f;
}


////////////////////////////////////////////////

/**
 @if en
 @brief Print the entries of a symbol table.
 @param[in] f Expression node f.
 @details No return value.
 @code{.c}
 libis_func_print_table(f);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_print()
 @else
 @brief 記号表の項目を表示する。
 @param[in] f 式ノード f。
 @details 戻り値なし。
 @code{.c}
 libis_func_print_table(f);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_print()
 @endif
 */
void libis_func_print_table(func_t *f)
{
  int i;
  printf("{\n");
  for(i=0; i<libis_func_asize(f); i++){
    if(libis_func_aget(f,i)!=NULL){
      printf("[%d] ",i);
      //      if(libis_func_key_name(libis_func_aget(f,i))==NULL){ printf("NULL"); }
      //      else{ printf("%s",libis_func_key_name(libis_func_aget(f,i))); }
      //      printf(" => ");
      libis_func_print(libis_func_aget(f,i));
      printf("\n");
    }
  }
  printf("}");
}

////////////////////////////////////////////////

/**
 @if en
 @brief Build the operator descriptor for table.
 @return Result reference. Check for NULL. Release an owned result with libis_func_del().
 @details Registered fields: `order = FUNC_ORDER_TABLE`, `amax = FUNC_NOLIMIT`, `print = libis_func_print_table`.
 @code{.c}
 func_t * result = libis_func_op_table_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @else
 @brief table の演算子情報を生成。
 @return 結果の参照。NULL を確認し、所有する結果は libis_func_del() で解放する。
 @details 登録する属性は `order = FUNC_ORDER_TABLE`, `amax = FUNC_NOLIMIT`, `print = libis_func_print_table`。
 @code{.c}
 func_t * result = libis_func_op_table_new();
 @endcode
 @see libis_func_builtin_new(), libis_func_builtin_p()
 @endif
 */
func_t *libis_func_op_table_new(void)
{
  func_t *f=libis_func_builtin_new(__func_table);
  libis_func_builtin_p(f)->order=FUNC_ORDER_TABLE;
  libis_func_builtin_p(f)->amax=FUNC_NOLIMIT;
  libis_func_builtin_p(f)->print=libis_func_print_table;
  return f;
}

//EOF
