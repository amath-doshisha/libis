/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_strings.h"
#include"is_print.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"

#define FR(F)      (func_retain(F))
#define FGET_SP(f) (func_get_split_part(f))
#define FGET_NB(f) (func_get_number_part(f))

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: a rm op.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @details No return value.
 @code{.c}
 func_a_rm_op(f, fis);
 @endcode
 @see func_asize(), func_aget(), func_adel(), func_a_rm_null()
 @else
 @brief 数式処理の引数列・除去・演算子。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @details 戻り値なし。
 @code{.c}
 func_a_rm_op(f, fis);
 @endcode
 @see func_asize(), func_aget(), func_adel(), func_a_rm_null()
 @endif
 */
void func_a_rm_op(func_t *f, func_is_t *fis)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<func_asize(f); i++){ if(fis(func_aget(f,i))){ func_adel(f,i); } }
  func_a_rm_null(f);
}

/**
 @if en
 @brief Symbolic expressions: a del op.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @details No return value.
 @code{.c}
 func_a_del_op(f, fis);
 @endcode
 @see func_asize(), func_aget(), func_adel()
 @else
 @brief 数式処理の引数列・解放・演算子。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @details 戻り値なし。
 @code{.c}
 func_a_del_op(f, fis);
 @endcode
 @see func_asize(), func_aget(), func_adel()
 @endif
 */
void func_a_del_op(func_t *f, func_is_t *fis)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<func_asize(f); i++){ if(fis(func_aget(f,i))){ func_adel(f,i); } }
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: a rm not op.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @details No return value.
 @code{.c}
 func_a_rm_not_op(f, fis);
 @endcode
 @see func_asize(), func_aget(), func_adel(), func_a_rm_null()
 @else
 @brief 数式処理の引数列・除去・以外・演算子。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @details 戻り値なし。
 @code{.c}
 func_a_rm_not_op(f, fis);
 @endcode
 @see func_asize(), func_aget(), func_adel(), func_a_rm_null()
 @endif
 */
void func_a_rm_not_op(func_t *f, func_is_t *fis)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<func_asize(f); i++){ if(!fis(func_aget(f,i))){ func_adel(f,i); } }
  func_a_rm_null(f);
}

/**
 @if en
 @brief Symbolic expressions: a del not op.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @details No return value.
 @code{.c}
 func_a_del_not_op(f, fis);
 @endcode
 @see func_asize(), func_aget(), func_adel()
 @else
 @brief 数式処理の引数列・解放・以外・演算子。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @details 戻り値なし。
 @code{.c}
 func_a_del_not_op(f, fis);
 @endcode
 @see func_asize(), func_aget(), func_adel()
 @endif
 */
void func_a_del_not_op(func_t *f, func_is_t *fis)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<func_asize(f); i++){ if(!fis(func_aget(f,i))){ func_adel(f,i); } }
}

/**
 @if en
 @brief Symbolic expressions: a del not op op.
 @param[in,out] f Expression to update.
 @param[in] fis1 Predicate callback.
 @param[in] fis2 Predicate callback.
 @details No return value.
 @code{.c}
 func_a_del_not_op_op(f, fis1, fis2);
 @endcode
 @see func_asize(), func_aget(), func_adel()
 @else
 @brief 数式処理の引数列・解放・以外・演算子・演算子。
 @param[in,out] f 更新対象の式。
 @param[in] fis1 判定用関数。
 @param[in] fis2 判定用関数。
 @details 戻り値なし。
 @code{.c}
 func_a_del_not_op_op(f, fis1, fis2);
 @endcode
 @see func_asize(), func_aget(), func_adel()
 @endif
 */
void func_a_del_not_op_op(func_t *f, func_is_t *fis1, func_is_t *fis2)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<func_asize(f); i++){
    if(!fis1(func_aget(f,i)) && !fis2(func_aget(f,i))){ func_adel(f,i); }
  }
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: a has op pow1.
 @param[in] f Expression node f.
 @param[in] fis Predicate callback.
 @return Result of type int.
 @details Return expressions include `value`.
 @code{.c}
 int result = func_a_has_op_pow1(f, fis);
 @endcode
 @see func_asize(), func_aget(), func_has_power(), func_power()
 @else
 @brief 数式処理の引数列・有無・演算子・指数1。
 @param[in] f 式ノード f。
 @param[in] fis 判定用関数。
 @return int 型の結果。
 @details 戻り式の例は `value`。
 @code{.c}
 int result = func_a_has_op_pow1(f, fis);
 @endcode
 @see func_asize(), func_aget(), func_has_power(), func_power()
 @endif
 */
int func_a_has_op_pow1(func_t *f, func_is_t *fis)
{
  int value=0,i;
  for(i=0; i<func_asize(f); i++){
    if(fis(func_aget(f,i)) && func_has_power(func_aget(f,i)) && func_power(func_aget(f,i))==1){ value=1; }
  }
  return value;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: a has op.
 @param[in] f Expression node f.
 @param[in] fis Predicate callback.
 @return Result of type int.
 @details Return expressions include `1`, `0`.
 @code{.c}
 int result = func_a_has_op(f, fis);
 @endcode
 @see func_asize(), func_aget()
 @else
 @brief 数式処理の引数列・有無・演算子。
 @param[in] f 式ノード f。
 @param[in] fis 判定用関数。
 @return int 型の結果。
 @details 戻り式の例は `1`, `0`。
 @code{.c}
 int result = func_a_has_op(f, fis);
 @endcode
 @see func_asize(), func_aget()
 @endif
 */
int func_a_has_op(func_t *f, func_is_t *fis)
{
  int i;
  for(i=0; i<func_asize(f); i++){
    if(fis(func_aget(f,i))){ return 1; }
  }
  return 0;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: a append.
 @param[in,out] f Expression to update.
 @param[in] g Transfer one owned reference.
 @details No return value. Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 func_a_append(f, g);
 @endcode
 @see func_a_resize(), func_asize(), func_aset()
 @else
 @brief 数式処理の引数列・末尾追加。
 @param[in,out] f 更新対象の式。
 @param[in] g 所有する参照を一つ渡す。
 @details 戻り値なし。 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 func_a_append(f, g);
 @endcode
 @see func_a_resize(), func_asize(), func_aset()
 @endif
 */
void func_a_append(func_t *f, func_t *g)
{
  func_a_resize(f,func_asize(f)+1);  
  func_aset(f,func_asize(f)-1,g);
}

/**
 @if en
 @brief Symbolic expressions: a rm end.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_a_rm_end(f);
 @endcode
 @see func_a_resize(), func_asize()
 @else
 @brief 数式処理の引数列・除去・終了。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_a_rm_end(f);
 @endcode
 @see func_a_resize(), func_asize()
 @endif
 */
void func_a_rm_end(func_t *f)
{
  func_a_resize(f,func_asize(f)-1);
}

/**
 @if en
 @brief Symbolic expressions: a insert.
 @param[in,out] f Expression to update.
 @param[in] n Integer count, index or exponent for this operation.
 @param[in] g Transfer one owned reference.
 @details No return value. Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_a_insert(f, n, g);
 @endcode
 @see func_asize(), func_a_replace()
 @else
 @brief 数式処理の引数列・挿入。
 @param[in,out] f 更新対象の式。
 @param[in] n 処理対象の個数、添字または指数。
 @param[in] g 所有する参照を一つ渡す。
 @details 戻り値なし。 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_a_insert(f, n, g);
 @endcode
 @see func_asize(), func_a_replace()
 @endif
 */
void func_a_insert(func_t *f, int n, func_t *g)
{
  int i,k;
  func_t **a;
  if(f==NULL){ FUNC_ERROR_ARG1("func_a_insert",f); }
  a=(func_t**)malloc(sizeof(func_t*)*(func_asize(f)+1));
  for(k=0,i=0; k<func_asize(f)+1; ){
    if(i==n){ a[k++]=g; a[k++]=FR(f->a[i++]); }
    else    { a[k++]=FR(f->a[i++]); }
  }
  func_a_replace(f,func_asize(f)+1,a);
}

/**
 @if en
 @brief Delete argument i and compact the remaining arguments.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_a_rm(f, i);
 @endcode
 @see func_asize(), func_del(), func_a_rm_null()
 @else
 @brief 引数 i を削除して空きを詰める。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_a_rm(f, i);
 @endcode
 @see func_asize(), func_del(), func_a_rm_null()
 @endif
 */
void func_a_rm(func_t *f, int i)
{
  if(f==NULL || i<0 || i>=func_asize(f)){ FUNC_ERROR_ARG1("func_a_rm",f); }
  f->a[i]=func_del(f->a[i]);
  func_a_rm_null(f);
}

/**
 @if en
 @brief Symbolic expressions: a rm null.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_a_rm_null(f);
 @endcode
 @see func_args_count_non_null(), func_asize(), func_a_replace()
 @else
 @brief 数式処理の引数列・除去・空値。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_a_rm_null(f);
 @endcode
 @see func_args_count_non_null(), func_asize(), func_a_replace()
 @endif
 */
void func_a_rm_null(func_t *f)
{
  int i,k,n;
  func_t **a;
  if(f==NULL){ FUNC_ERROR_ARG1("func_a_rm_null",f); }
  n=func_args_count_non_null(f);
  if(n<=0){ n=0; a=NULL; }
  else{
    a=(func_t**)malloc(sizeof(func_t*)*n);
    for(k=0,i=0; i<func_asize(f); i++){
      if((f->a[i])!=NULL){ a[k++]=FR(f->a[i]); }
    }
  }
  func_a_replace(f,n,a);
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Borrow argument i without incrementing its count.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return Borrowed node. Retain it before releasing its owner.
 @details Invalid arguments enter the expression error handler. Failure path: LIBIS_FAIL. Return expressions include `f->a[i]`.
 @code{.c}
 func_t * result = func_aget(f, i);
 @endcode
 @see func_asize(), func_op()
 @else
 @brief 参照数を増やさず第 i 引数を参照。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return 借用ノード。所有元を解放した後も使う場合は事前に func_retain() する。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 異常経路では LIBIS_FAIL を呼ぶ。 戻り式の例は `f->a[i]`。
 @code{.c}
 func_t * result = func_aget(f, i);
 @endcode
 @see func_asize(), func_op()
 @endif
 */
func_t *func_aget(func_t *f, int i)
{
  if(f==NULL || f->a==NULL){ FUNC_ERROR_ARG1("func_aget",f); }
  if(i<0 || i>=func_asize(f)){ printf("Error in func_aget(%s,%d)\n",func_op(f),i); LIBIS_FAIL(); }
  return f->a[i];
}

/**
 @if en
 @brief Drop the previous argument at i and install g without retaining it.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @param[in] g Transfer one owned reference.
 @details No return value. Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler. Failure path: LIBIS_FAIL.
 @code{.c}
 func_aset(f, i, g);
 @endcode
 @see func_asize(), func_op(), func_del()
 @else
 @brief 位置 i の旧引数を解放して g を参照数の加算なしで格納。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @param[in] g 所有する参照を一つ渡す。
 @details 戻り値なし。 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_aset(f, i, g);
 @endcode
 @see func_asize(), func_op(), func_del()
 @endif
 */
void func_aset(func_t *f, int i, func_t *g)
{
  if(f==NULL){ FUNC_ERROR_ARG2("func_aset",f,g); }
  if(i<0 || i>=func_asize(f)){ printf("Error in func_aset(%s,%d,%s)\n",func_op(f),i,func_op(g)); LIBIS_FAIL(); }
  f->a[i]=func_del(f->a[i]);
  f->a[i]=g;
}

/**
 @if en
 @brief Release argument i and leave its slot empty.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @details No return value. Invalid arguments enter the expression error handler. Failure path: LIBIS_FAIL.
 @code{.c}
 func_adel(f, i);
 @endcode
 @see func_asize(), func_op(), func_del()
 @else
 @brief 引数 i を解放し空きスロットを残す。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_adel(f, i);
 @endcode
 @see func_asize(), func_op(), func_del()
 @endif
 */
void func_adel(func_t *f, int i)
{
  if(f==NULL){ FUNC_ERROR_ARG1("func_adel",f); }
  if(i<0 || i>=func_asize(f)){ printf("Error in func_adel(%s,%d)\n",func_op(f),i); LIBIS_FAIL(); }
  f->a[i]=func_del(f->a[i]);
}



/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: a resize.
 @param[in,out] f Expression to update.
 @param[in] n Integer count, index or exponent for this operation.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_a_resize(f, n);
 @endcode
 @see func_find_amin(), func_find_amax(), func_asize(), func_a_replace()
 @else
 @brief 数式処理の引数列・サイズ変更。
 @param[in,out] f 更新対象の式。
 @param[in] n 処理対象の個数、添字または指数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_a_resize(f, n);
 @endcode
 @see func_find_amin(), func_find_amax(), func_asize(), func_a_replace()
 @endif
 */
void func_a_resize(func_t *f, int n)
{
  int i;
  func_t **arg=NULL;
  if(f==NULL || n<func_find_amin(f) || (func_find_amax(f)!=FUNC_NOLIMIT && n>func_find_amax(f))){ FUNC_ERROR_ARG1("func_a_resize",f); }
  arg=(func_t**)malloc(sizeof(func_t*)*n);
  for(i=0; i<n; i++){
    if(i<func_asize(f)){ arg[i]=FR(f->a[i]); }
    else               { arg[i]=NULL; }
  }
  func_a_replace(f,n,arg);
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: a swap.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_a_swap(f, g);
 @endcode
 @see func_asize(), func_find_amin(), func_find_amax()
 @else
 @brief 数式処理の引数列・交換。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_a_swap(f, g);
 @endcode
 @see func_asize(), func_find_amin(), func_find_amax()
 @endif
 */
void func_a_swap(func_t *f, func_t *g)
{
  int n;
  func_t **a;
  if(f==NULL || g==NULL || func_asize(g)<func_find_amin(f) || func_asize(f)<func_find_amin(g) || (func_find_amax(f)!=FUNC_NOLIMIT && func_asize(g)>func_find_amax(f)) || (func_find_amax(g)!=FUNC_NOLIMIT && func_asize(f)>func_find_amax(g))){ FUNC_ERROR_ARG2("func_a_swap",f,g); }
  n=f->n;  f->n=g->n;  g->n=n;
  a=f->a;  f->a=g->a;  g->a=a;
}

/**
 @if en
 @brief Release the old argument list and adopt arg.
 @param[in,out] f Expression to update.
 @param[in] n Integer count, index or exponent for this operation.
 @param[in] arg Transfer one owned reference.
 @details No return value. Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 func_a_replace(f, n, arg);
 @endcode
 @see func_a_del()
 @else
 @brief 旧引数列を解放して arg の所有権を取得。
 @param[in,out] f 更新対象の式。
 @param[in] n 処理対象の個数、添字または指数。
 @param[in] arg 所有する参照を一つ渡す。
 @details 戻り値なし。 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_a_replace(f, n, arg);
 @endcode
 @see func_a_del()
 @endif
 */
void func_a_replace(func_t *f, int n, func_t **arg)
{
  func_a_del(f);
  if(f->n!=0 || f->a!=NULL){ FUNC_ERROR_ARG1("func_a_replace",f); }
  f->n=n;
  f->a=arg;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: asize.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `0`, `f->n`.
 @code{.c}
 int result = func_asize(f);
 @endcode
 @see func_args.c
 @else
 @brief 数式処理の引数数。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `0`, `f->n`。
 @code{.c}
 int result = func_asize(f);
 @endcode
 @see func_args.c
 @endif
 */
int func_asize(func_t *f)
{
  if(f==NULL){ return 0; }
  return f->n;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Construct a.
 @param[in,out] f Expression to update.
 @param[in] n Integer count, index or exponent for this operation.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 func_a_new(f, n);
 @endcode
 @see func_find_amin(), func_find_amax(), func_a_del()
 @else
 @brief 引数列を生成。
 @param[in,out] f 更新対象の式。
 @param[in] n 処理対象の個数、添字または指数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 func_a_new(f, n);
 @endcode
 @see func_find_amin(), func_find_amax(), func_a_del()
 @endif
 */
void func_a_new(func_t *f, int n)
{
  int i;
  if(f==NULL) return;
  if(n<func_find_amin(f) || (func_find_amax(f)!=FUNC_NOLIMIT && n>func_find_amax(f))){ FUNC_ERROR_ARG1("func_a_new",f); }
  if(f->a!=NULL){ func_a_del(f); }
  if(n>0){
    f->n=n;
    f->a=(func_t**)malloc(sizeof(func_t*)*n);
    for(i=0; i<n; i++){ f->a[i]=NULL; }
  }else{
    f->n=0;
    f->a=NULL;
  }
}

/**
 @if en
 @brief Symbolic expressions: a del.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_a_del(f);
 @endcode
 @see func_del()
 @else
 @brief 数式処理の引数列・解放。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_a_del(f);
 @endcode
 @see func_del()
 @endif
 */
void func_a_del(func_t *f)
{
  int i;
  if(f==NULL) return;
  if(f->a==NULL) return;
  for(i=0; i<f->n; i++){ f->a[i]=func_del(f->a[i]); }
  free(f->a);
  f->a=NULL;
  f->n=0;
}

/**
 @if en
 @brief Symbolic expressions: a clone.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value.
 @code{.c}
 func_a_clone(f, g);
 @endcode
 @see func_a_del(), func_asize()
 @else
 @brief 数式処理の引数列・複製。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。
 @code{.c}
 func_a_clone(f, g);
 @endcode
 @see func_a_del(), func_asize()
 @endif
 */
void func_a_clone(func_t *f, func_t *g)
{
  int n,i;
  if(f==NULL || g==NULL) return;
  if(f->a!=NULL){ func_a_del(f); }
  n=func_asize(g);
  if(n>0){
    f->n=n;
    f->a=(func_t**)malloc(sizeof(func_t*)*n);
    for(i=0; i<n; i++){
      f->a[i]=FR(g->a[i]);
    }
  }
}

/////////////////////////////////////////////////////////////


///private//////////////////////////////////////////////////


// g in f ?
/**
 @if en
 @brief Symbolic expressions: args have.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return Result of type int.
 @details Return expressions include `1`, `0`.
 @code{.c}
 int result = func_args_have(f, g);
 @endcode
 @see func_asize(), func_cmp()
 @else
 @brief 数式処理の引数列・包含。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return int 型の結果。
 @details 戻り式の例は `1`, `0`。
 @code{.c}
 int result = func_args_have(f, g);
 @endcode
 @see func_asize(), func_cmp()
 @endif
 */
int func_args_have(func_t *f, func_t *g)
{
  int i;
  for(i=0; i<func_asize(f); i++){
    if(func_cmp(f->a[i],g)==0){ return 1; }
  }
  return 0;
}

/////private////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: args count op.
 @param[in] f Expression node f.
 @param[in] op Operator name.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler. Return expressions include `k`.
 @code{.c}
 int result = func_args_count_op(f, op);
 @endcode
 @see func_find_amax(), func_asize(), func_has_power(), func_is(), func_power()
 @else
 @brief 数式処理の引数列・個数・演算子。
 @param[in] f 式ノード f。
 @param[in] op 演算子名。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 戻り式の例は `k`。
 @code{.c}
 int result = func_args_count_op(f, op);
 @endcode
 @see func_find_amax(), func_asize(), func_has_power(), func_is(), func_power()
 @endif
 */
int func_args_count_op(func_t *f, char *op)
{
  int k,i;
  if(func_find_amax(f)<0){
    for(k=0, i=0; i<func_asize(f); i++){
      if(func_has_power(f)){ if(func_is(f->a[i],op) && func_power(f->a[i])==1){ k+=func_asize(f->a[i]); } else{ k++; } }
      else                 { if(func_is(f->a[i],op))      { k+=func_asize(f->a[i]); } else{ k++; } }
    }
  }else{ FUNC_ERROR_ARG1("func_args_count_op",f); }
  return k;
}

/////private////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: args arrange.
 @param[in,out] f Expression to update.
 @param[in] I Argument `int *I`.
 @details No return value.
 @code{.c}
 func_args_arrange(f, I);
 @endcode
 @see func_asize(), func_a_replace()
 @else
 @brief 数式処理の引数列・整理。
 @param[in,out] f 更新対象の式。
 @param[in] I 引数 I（宣言の型を使用）。
 @details 戻り値なし。
 @code{.c}
 func_args_arrange(f, I);
 @endcode
 @see func_asize(), func_a_replace()
 @endif
 */
void func_args_arrange(func_t *f, int *I)
{
  int i,n;
  func_t **arg=NULL;
  n=func_asize(f);
  arg=(func_t**)malloc(sizeof(func_t*)*n);
  for(i=0; i<n; i++){ arg[i]=FR(f->a[I[i]]); }
  func_a_replace(f,n,arg);
}

/**
 @if en
 @brief Symbolic expressions: args rm op.
 @param[in,out] f Expression to update.
 @param[in] op Operator name.
 @details No return value.
 @code{.c}
 func_args_rm_op(f, op);
 @endcode
 @see func_asize(), func_is(), func_del(), func_a_rm_null()
 @else
 @brief 数式処理の引数列・除去・演算子。
 @param[in,out] f 更新対象の式。
 @param[in] op 演算子名。
 @details 戻り値なし。
 @code{.c}
 func_args_rm_op(f, op);
 @endcode
 @see func_asize(), func_is(), func_del(), func_a_rm_null()
 @endif
 */
void func_args_rm_op(func_t *f, char *op)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<func_asize(f); i++){
    if(func_is(f->a[i],op)){
      f->a[i]=func_del(f->a[i]);
    }
  }
  func_a_rm_null(f);
}

/**
 @if en
 @brief Symbolic expressions: args rm add pow1.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_args_rm_add_pow1(f);
 @endcode
 @see func_asize(), func_is_add(), func_power(), func_del()
 @else
 @brief 数式処理の引数列・除去・和・指数1。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_args_rm_add_pow1(f);
 @endcode
 @see func_asize(), func_is_add(), func_power(), func_del()
 @endif
 */
void func_args_rm_add_pow1(func_t *f)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<func_asize(f); i++){
    if(func_is_add(f->a[i]) && func_power(f->a[i])==1){
      f->a[i]=func_del(f->a[i]);
    }
  }
}

/**
 @if en
 @brief Symbolic expressions: args count non null.
 @param[in] f Expression node f.
 @return Result of type int.
 @details Return expressions include `0`, `count`.
 @code{.c}
 int result = func_args_count_non_null(f);
 @endcode
 @see func_asize()
 @else
 @brief 数式処理の引数列・個数・非・空値。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @details 戻り式の例は `0`, `count`。
 @code{.c}
 int result = func_args_count_non_null(f);
 @endcode
 @see func_asize()
 @endif
 */
int func_args_count_non_null(func_t *f)
{
  int i,count=0;
  if(f==NULL) return 0;
  for(i=0; i<func_asize(f); i++){
    if((f->a[i])!=NULL) count++;
  }
  return count;
}

///private//////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: args swap.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @param[in] j Second zero-based index.
 @details No return value.
 @code{.c}
 func_args_swap(f, i, j);
 @endcode
 @see func_args.c
 @else
 @brief 数式処理の引数列・交換。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @details 戻り値なし。
 @code{.c}
 func_args_swap(f, i, j);
 @endcode
 @see func_args.c
 @endif
 */
void func_args_swap(func_t *f, int i, int j)
{
  func_t *foo;
  foo=f->a[i];
  f->a[i]=f->a[j];
  f->a[j]=foo;
}

///private//////////////////////////////////////////////////


/**
 @if en
 @brief Symbolic expressions: args quick sort.
 @param[in,out] f Expression to update.
 @param[in] I Argument `int *I`.
 @param[in] left Left limit.
 @param[in] right Right limit.
 @details No return value.
 @code{.c}
 func_args_quick_sort(f, I, left, right);
 @endcode
 @see func_args_swap(), ivec_swap_at(), func_lt()
 @else
 @brief 数式処理の引数列・クイック・整列。
 @param[in,out] f 更新対象の式。
 @param[in] I 引数 I（宣言の型を使用）。
 @param[in] left 左端。
 @param[in] right 右端。
 @details 戻り値なし。
 @code{.c}
 func_args_quick_sort(f, I, left, right);
 @endcode
 @see func_args_swap(), ivec_swap_at(), func_lt()
 @endif
 */
void func_args_quick_sort(func_t *f, int *I, int left, int right)
{
  int i,last;
  if(f==NULL) return;
  if(left>=right) return;
  func_args_swap(f,left,(left+right)/2);
  if(I!=NULL) ivec_swap_at(I,left,(left+right)/2);
  last=left;
  for(i=left+1; i<=right; i++){
    if(func_lt(f->a[i],f->a[left])){
      ++last;
      func_args_swap(f,last,i);
      if(I!=NULL) ivec_swap_at(I,last,i);
    }
  }
  func_args_swap(f,left,last);
  if(I!=NULL) ivec_swap_at(I,left,last);
  func_args_quick_sort(f,I,left,last-1);
  func_args_quick_sort(f,I,last+1,right);
}

/**
 @if en
 @brief Symbolic expressions: args sort.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_args_sort(f);
 @endcode
 @see func_args_quick_sort(), func_asize()
 @else
 @brief 数式処理の引数列・整列。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_args_sort(f);
 @endcode
 @see func_args_quick_sort(), func_asize()
 @endif
 */
void func_args_sort(func_t *f)
{
  if(f==NULL) return;
  func_args_quick_sort(f,NULL,0,(func_asize(f))-1);
}

/**
 @if en
 @brief Symbolic expressions: args sort index.
 @param[in,out] f Expression to update.
 @param[in] I Argument `int *I`.
 @details No return value.
 @code{.c}
 func_args_sort_index(f, I);
 @endcode
 @see ivec_set_grid(), func_asize(), func_args_quick_sort()
 @else
 @brief 数式処理の引数列・整列・添字。
 @param[in,out] f 更新対象の式。
 @param[in] I 引数 I（宣言の型を使用）。
 @details 戻り値なし。
 @code{.c}
 func_args_sort_index(f, I);
 @endcode
 @see ivec_set_grid(), func_asize(), func_args_quick_sort()
 @endif
 */
void func_args_sort_index(func_t *f, int *I)
{
  if(f==NULL) return;
  ivec_set_grid(func_asize(f),I);
  func_args_quick_sort(f,I,0,(func_asize(f))-1);
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Symbolic expressions: args reverse.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 func_args_reverse(f);
 @endcode
 @see func_asize()
 @else
 @brief 数式処理の引数列・順序反転。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 func_args_reverse(f);
 @endcode
 @see func_asize()
 @endif
 */
void func_args_reverse(func_t *f)
{
  int i,n;
  func_t *g;
  if(f==NULL) return;
  n=func_asize(f);
  for(i=0; i<n/2; i++){
    g=f->a[i];
    f->a[i]=f->a[n-i-1];
    f->a[n-i-1]=g;
  }
}


//EOF
