/* Copyright (c) 2015-2026 Koichi Kondo */
/* SPDX-License-Identifier: MIT */
#include <limits.h>
#include<stdio.h>
#include<stdlib.h>
#include"is_macros.h"
#include"is_ivec.h"
#include"is_strings.h"
#include"is_print.h"
#include"is_func.h"
#include"is_rmulti.h"
#include"is_cmulti.h"

#define FR(F)      (libis_func_retain(F))
#define FGET_SP(f) (libis_func_get_split_part(f))
#define FGET_NB(f) (libis_func_get_number_part(f))

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Release arguments matching fis and compact the list.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @details No return value.
 @code{.c}
 libis_func_a_rm_op(f, fis);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_adel(), libis_func_a_rm_null()
 @else
 @brief fis に該当する引数を解放し、空きを詰める。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @details 戻り値なし。
 @code{.c}
 libis_func_a_rm_op(f, fis);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_adel(), libis_func_a_rm_null()
 @endif
 */
void libis_func_a_rm_op(func_t *f, func_is_t *fis)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<libis_func_asize(f); i++){ if(fis(libis_func_aget(f,i))){ libis_func_adel(f,i); } }
  libis_func_a_rm_null(f);
}

/**
 @if en
 @brief Release arguments matching fis without shifting the remaining arguments.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @details No return value.
 @code{.c}
 libis_func_a_del_op(f, fis);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_adel()
 @else
 @brief fis に該当する引数を解放し、ほかの引数の位置を保つ。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @details 戻り値なし。
 @code{.c}
 libis_func_a_del_op(f, fis);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_adel()
 @endif
 */
void libis_func_a_del_op(func_t *f, func_is_t *fis)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<libis_func_asize(f); i++){ if(fis(libis_func_aget(f,i))){ libis_func_adel(f,i); } }
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Keep arguments matching fis and compact the list.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @details No return value.
 @code{.c}
 libis_func_a_rm_not_op(f, fis);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_adel(), libis_func_a_rm_null()
 @else
 @brief fis に該当する引数だけを残し、空きを詰める。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @details 戻り値なし。
 @code{.c}
 libis_func_a_rm_not_op(f, fis);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_adel(), libis_func_a_rm_null()
 @endif
 */
void libis_func_a_rm_not_op(func_t *f, func_is_t *fis)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<libis_func_asize(f); i++){ if(!fis(libis_func_aget(f,i))){ libis_func_adel(f,i); } }
  libis_func_a_rm_null(f);
}

/**
 @if en
 @brief Release arguments rejected by fis and leave their slots empty.
 @param[in,out] f Expression to update.
 @param[in] fis Predicate callback.
 @details No return value.
 @code{.c}
 libis_func_a_del_not_op(f, fis);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_adel()
 @else
 @brief fis が偽となる引数を解放し、該当位置を空にする。
 @param[in,out] f 更新対象の式。
 @param[in] fis 判定用関数。
 @details 戻り値なし。
 @code{.c}
 libis_func_a_del_not_op(f, fis);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_adel()
 @endif
 */
void libis_func_a_del_not_op(func_t *f, func_is_t *fis)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<libis_func_asize(f); i++){ if(!fis(libis_func_aget(f,i))){ libis_func_adel(f,i); } }
}

/**
 @if en
 @brief Clear slots matching neither predicate.
 @param[in,out] f Expression to update.
 @param[in] fis1 Predicate callback.
 @param[in] fis2 Predicate callback.
 @details No return value.
 @code{.c}
 libis_func_a_del_not_op_op(f, fis1, fis2);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_adel()
 @else
 @brief どちらの条件にも該当しない引数を解放し、該当位置を空にする。
 @param[in,out] f 更新対象の式。
 @param[in] fis1 判定用関数。
 @param[in] fis2 判定用関数。
 @details 戻り値なし。
 @code{.c}
 libis_func_a_del_not_op_op(f, fis1, fis2);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_adel()
 @endif
 */
void libis_func_a_del_not_op_op(func_t *f, func_is_t *fis1, func_is_t *fis2)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<libis_func_asize(f); i++){
    if(!fis1(libis_func_aget(f,i)) && !fis2(libis_func_aget(f,i))){ libis_func_adel(f,i); }
  }
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test for an argument matching fis with an explicit power of one.
 @param[in] f Expression node f.
 @param[in] fis Predicate callback.
 @return 1 if a match exists, 0 otherwise.
 @code{.c}
 int result = libis_func_a_has_op_pow1(f, fis);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_has_power(), libis_func_power()
 @else
 @brief fis に該当し指数が 1 の引数があるかを判定する。
 @param[in] f 式ノード f。
 @param[in] fis 判定用関数。
 @return 該当する引数があれば 1、それ以外は 0。
 @code{.c}
 int result = libis_func_a_has_op_pow1(f, fis);
 @endcode
 @see libis_func_asize(), libis_func_aget(), libis_func_has_power(), libis_func_power()
 @endif
 */
int libis_func_a_has_op_pow1(func_t *f, func_is_t *fis)
{
  int value=0,i;
  for(i=0; i<libis_func_asize(f); i++){
    if(fis(libis_func_aget(f,i)) && libis_func_has_power(libis_func_aget(f,i)) && libis_func_power(libis_func_aget(f,i))==1){ value=1; }
  }
  return value;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Test whether any argument matches fis.
 @param[in] f Expression node f.
 @param[in] fis Predicate callback.
 @return 1 if a match exists, 0 otherwise.
 @code{.c}
 int result = libis_func_a_has_op(f, fis);
 @endcode
 @see libis_func_asize(), libis_func_aget()
 @else
 @brief fis に該当する引数があるかを判定する。
 @param[in] f 式ノード f。
 @param[in] fis 判定用関数。
 @return 該当する引数があれば 1、それ以外は 0。
 @code{.c}
 int result = libis_func_a_has_op(f, fis);
 @endcode
 @see libis_func_asize(), libis_func_aget()
 @endif
 */
int libis_func_a_has_op(func_t *f, func_is_t *fis)
{
  int i;
  for(i=0; i<libis_func_asize(f); i++){
    if(fis(libis_func_aget(f,i))){ return 1; }
  }
  return 0;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Append g to the argument list of f.
 @param[in,out] f Expression to update.
 @param[in] g Transfer one owned reference.
 @details No return value. Retain a separate reference before reuse, including repeated operands.
 @code{.c}
 libis_func_a_append(f, g);
 @endcode
 @see libis_func_a_resize(), libis_func_asize(), libis_func_aset()
 @else
 @brief f の引数列の末尾に g を追加する。
 @param[in,out] f 更新対象の式。
 @param[in] g 所有する参照を一つ渡す。
 @details 戻り値なし。 同一の式を複数回渡す場合や再利用時は参照を別途保持する。
 @code{.c}
 libis_func_a_append(f, g);
 @endcode
 @see libis_func_a_resize(), libis_func_asize(), libis_func_aset()
 @endif
 */
void libis_func_a_append(func_t *f, func_t *g)
{
  if(libis_func_asize(f)==INT_MAX) LIBIS_FAIL();
  libis_func_a_resize(f,libis_func_asize(f)+1);
  libis_func_aset(f,libis_func_asize(f)-1,g);
}

/**
 @if en
 @brief Remove the last argument of a nonempty list.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_a_rm_end(f);
 @endcode
 @see libis_func_a_resize(), libis_func_asize()
 @else
 @brief 空でない引数列から末尾の引数を削除する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_a_rm_end(f);
 @endcode
 @see libis_func_a_resize(), libis_func_asize()
 @endif
 */
void libis_func_a_rm_end(func_t *f)
{
  libis_func_a_resize(f,libis_func_asize(f)-1);
}

/**
 @if en
 @brief Insert g at position n, allowing insertion at the end.
 @param[in,out] f Expression to update.
 @param[in] n Zero-based insertion position.
 @param[in] g Transfer one owned reference.
 @details No return value. Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_a_insert(f, n, g);
 @endcode
 @see libis_func_asize(), libis_func_a_resize()
 @else
 @brief 位置 n に g を挿入する。末尾にも挿入できる。
 @param[in,out] f 更新対象の式。
 @param[in] n 0 始まりの挿入位置。
 @param[in] g 所有する参照を一つ渡す。
 @details 戻り値なし。 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_a_insert(f, n, g);
 @endcode
 @see libis_func_asize(), libis_func_a_resize()
 @endif
 */
void libis_func_a_insert(func_t *f, int n, func_t *g)
{
  int size=libis_func_asize(f);
  if(!f || n<0 || n>size || size==INT_MAX){ FUNC_ERROR_ARG1("libis_func_a_insert",f); }
  libis_func_a_resize(f,size+1);
  for(int i=size;i>n;i--) f->a[i]=f->a[i-1];
  f->a[n]=g;
}

/**
 @if en
 @brief Delete argument i and compact the remaining arguments.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_a_rm(f, i);
 @endcode
 @see libis_func_asize(), libis_func_del(), libis_func_a_rm_null()
 @else
 @brief 引数 i を削除して空きを詰める。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_a_rm(f, i);
 @endcode
 @see libis_func_asize(), libis_func_del(), libis_func_a_rm_null()
 @endif
 */
void libis_func_a_rm(func_t *f, int i)
{
  if(f==NULL || i<0 || i>=libis_func_asize(f)){ FUNC_ERROR_ARG1("libis_func_a_rm",f); }
  f->a[i]=libis_func_del(f->a[i]);
  libis_func_a_rm_null(f);
}

/**
 @if en
 @brief Remove empty slots while retaining the order of the other arguments.
 @param[in,out] f Expression to update.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_a_rm_null(f);
 @endcode
 @see libis_func_args_count_non_null(), libis_func_asize(), libis_func_a_replace()
 @else
 @brief 空き位置を詰め、引数の順序を保つ。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_a_rm_null(f);
 @endcode
 @see libis_func_args_count_non_null(), libis_func_asize(), libis_func_a_replace()
 @endif
 */
void libis_func_a_rm_null(func_t *f)
{
  int i,k,n;
  func_t **a;
  if(f==NULL){ FUNC_ERROR_ARG1("libis_func_a_rm_null",f); }
  n=libis_func_args_count_non_null(f);
  if(n<=0){ n=0; a=NULL; }
  else{
    a=n ? calloc((size_t)n,sizeof(func_t*)) : NULL;
    if(n && !a) LIBIS_FAIL();
    for(k=0,i=0; i<libis_func_asize(f); i++){
      if((f->a[i])!=NULL){ a[k++]=FR(f->a[i]); }
    }
  }
  libis_func_a_replace(f,n,a);
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Borrow argument i without incrementing its count.
 @param[in] f Expression node f.
 @param[in] i Zero-based index.
 @return NULL for an empty slot. Otherwise retain the borrowed argument before releasing its owner.
 @details Invalid arguments enter the expression error handler. Failure path: LIBIS_FAIL.
 @code{.c}
 func_t * result = libis_func_aget(f, i);
 @endcode
 @see libis_func_asize(), libis_func_op()
 @else
 @brief 参照数を増やさず第 i 引数を参照。
 @param[in] f 式ノード f。
 @param[in] i 0 始まりの添字。
 @return 空き位置なら NULL。それ以外は借用した引数。所有元の解放後も使う場合は事前に libis_func_retain() する。
 @details 不正な引数は数式処理のエラーハンドラに渡す。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 func_t * result = libis_func_aget(f, i);
 @endcode
 @see libis_func_asize(), libis_func_op()
 @endif
 */
func_t *libis_func_aget(func_t *f, int i)
{
  if(f==NULL || f->a==NULL){ FUNC_ERROR_ARG1("libis_func_aget",f); }
  if(i<0 || i>=libis_func_asize(f)){ printf("Error in libis_func_aget(%s,%d)\n",libis_func_op(f),i); LIBIS_FAIL(); }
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
 libis_func_aset(f, i, g);
 @endcode
 @see libis_func_asize(), libis_func_op(), libis_func_del()
 @else
 @brief 位置 i の旧引数を解放して g を参照数の加算なしで格納。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @param[in] g 所有する参照を一つ渡す。
 @details 戻り値なし。 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_func_aset(f, i, g);
 @endcode
 @see libis_func_asize(), libis_func_op(), libis_func_del()
 @endif
 */
void libis_func_aset(func_t *f, int i, func_t *g)
{
  if(f==NULL){ FUNC_ERROR_ARG2("libis_func_aset",f,g); }
  if(i<0 || i>=libis_func_asize(f)){ printf("Error in libis_func_aset(%s,%d,%s)\n",libis_func_op(f),i,libis_func_op(g)); LIBIS_FAIL(); }
  f->a[i]=libis_func_del(f->a[i]);
  f->a[i]=g;
}

/**
 @if en
 @brief Release argument i and leave its slot empty.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @details No return value. Invalid arguments enter the expression error handler. Failure path: LIBIS_FAIL.
 @code{.c}
 libis_func_adel(f, i);
 @endcode
 @see libis_func_asize(), libis_func_op(), libis_func_del()
 @else
 @brief 引数 i を解放し空きスロットを残す。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。 異常経路では LIBIS_FAIL を呼ぶ。
 @code{.c}
 libis_func_adel(f, i);
 @endcode
 @see libis_func_asize(), libis_func_op(), libis_func_del()
 @endif
 */
void libis_func_adel(func_t *f, int i)
{
  if(f==NULL){ FUNC_ERROR_ARG1("libis_func_adel",f); }
  if(i<0 || i>=libis_func_asize(f)){ printf("Error in libis_func_adel(%s,%d)\n",libis_func_op(f),i); LIBIS_FAIL(); }
  f->a[i]=libis_func_del(f->a[i]);
}



/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Resize to n slots, retaining the common prefix and filling new slots with NULL.
 @param[in,out] f Expression to update.
 @param[in] n Number of slots allowed by the operator.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_a_resize(f, n);
 @endcode
 @see libis_func_find_amin(), libis_func_find_amax(), libis_func_asize(), libis_func_a_replace()
 @else
 @brief 先頭から残せる引数を保持して長さを n に変更し、追加位置に NULL を入れる。
 @param[in,out] f 更新対象の式。
 @param[in] n 演算子が許容する引数の個数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_a_resize(f, n);
 @endcode
 @see libis_func_find_amin(), libis_func_find_amax(), libis_func_asize(), libis_func_a_replace()
 @endif
 */
void libis_func_a_resize(func_t *f, int n)
{
  int i;
  func_t **arg=NULL;
  if(f==NULL || n<libis_func_find_amin(f) || (libis_func_find_amax(f)!=FUNC_NOLIMIT && n>libis_func_find_amax(f))){ FUNC_ERROR_ARG1("libis_func_a_resize",f); }
  arg=n ? calloc((size_t)n,sizeof(func_t*)) : NULL;
  if(n && !arg) LIBIS_FAIL();
  for(i=0; i<n; i++){
    if(i<libis_func_asize(f)){ arg[i]=FR(f->a[i]); }
    else               { arg[i]=NULL; }
  }
  libis_func_a_replace(f,n,arg);
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Exchange the argument arrays of f and g after checking both arities.
 @param[in,out] f Expression to update.
 @param[in,out] g Swap argument arrays and counts with f when arities permit.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_a_swap(f, g);
 @endcode
 @see libis_func_asize(), libis_func_find_amin(), libis_func_find_amax()
 @else
 @brief 引数の個数が双方で許容されることを確認して引数列を交換する。
 @param[in,out] f 更新対象の式。
 @param[in,out] g 条件を満たせば f と引数列と個数を交換する。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_a_swap(f, g);
 @endcode
 @see libis_func_asize(), libis_func_find_amin(), libis_func_find_amax()
 @endif
 */
void libis_func_a_swap(func_t *f, func_t *g)
{
  int n;
  func_t **a;
  if(f==NULL || g==NULL || libis_func_asize(g)<libis_func_find_amin(f) || libis_func_asize(f)<libis_func_find_amin(g) || (libis_func_find_amax(f)!=FUNC_NOLIMIT && libis_func_asize(g)>libis_func_find_amax(f)) || (libis_func_find_amax(g)!=FUNC_NOLIMIT && libis_func_asize(f)>libis_func_find_amax(g))){ FUNC_ERROR_ARG2("libis_func_a_swap",f,g); }
  n=f->n;  f->n=g->n;  g->n=n;
  a=f->a;  f->a=g->a;  g->a=a;
}

/**
 @if en
 @brief Transfer arg and its n entries to f, releasing the original list.
 @param[in,out] f Non-null expression receiving the array.
 @param[in] n Number of argument slots.
 @param[in] arg Separate heap-allocated array of n slots, or NULL for zero slots. Transfer the array and one reference per nonempty slot.
 @details No return value. Retain a separate reference before reuse, including repeated operands. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_a_replace(f, n, arg);
 @endcode
 @see libis_func_a_del()
 @else
 @brief 元の引数列を解放し、n 要素の配列 arg の所有権を f に移す。
 @param[in,out] f 配列の移譲先となる NULL でない式。
 @param[in] n 引数の格納位置の数。
 @param[in] arg 元の配列とは別に動的確保した n 要素の配列。長さ 0 なら NULL。配列と空でない各位置の参照を一つずつ渡す。
 @details 戻り値なし。 同一の式を複数回渡す場合や再利用時は参照を別途保持する。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_a_replace(f, n, arg);
 @endcode
 @see libis_func_a_del()
 @endif
 */
void libis_func_a_replace(func_t *f, int n, func_t **arg)
{
  libis_func_a_del(f);
  if(f->n!=0 || f->a!=NULL){ FUNC_ERROR_ARG1("libis_func_a_replace",f); }
  f->n=n;
  f->a=arg;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Return the number of slots including empty ones, or zero for NULL.
 @param[in] f Expression node f.
 @return Result of type int.
 @code{.c}
 int result = libis_func_asize(f);
 @endcode
 @see func_args.c
 @else
 @brief 空き位置を含む引数の個数を返す。f が NULL なら 0。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_asize(f);
 @endcode
 @see func_args.c
 @endif
 */
int libis_func_asize(func_t *f)
{
  if(f==NULL){ return 0; }
  return f->n;
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Discard the argument list and allocate n empty slots.
 @param[in,out] f Expression to update.
 @param[in] n Number of argument slots.
 @details No return value. Invalid arguments enter the expression error handler.
 @code{.c}
 libis_func_a_new(f, n);
 @endcode
 @see libis_func_find_amin(), libis_func_find_amax(), libis_func_a_del()
 @else
 @brief 既存の引数列を解放し、空の格納位置を n 個用意する。
 @param[in,out] f 更新対象の式。
 @param[in] n 引数の格納位置の数。
 @details 戻り値なし。 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 libis_func_a_new(f, n);
 @endcode
 @see libis_func_find_amin(), libis_func_find_amax(), libis_func_a_del()
 @endif
 */
void libis_func_a_new(func_t *f, int n)
{
  int i;
  if(f==NULL) return;
  if(n<libis_func_find_amin(f) || (libis_func_find_amax(f)!=FUNC_NOLIMIT && n>libis_func_find_amax(f))){ FUNC_ERROR_ARG1("libis_func_a_new",f); }
  if(f->a!=NULL){ libis_func_a_del(f); }
  if(n>0){
    f->n=n;
    f->a=n ? calloc((size_t)n,sizeof(func_t*)) : NULL;
    if(n && !f->a) LIBIS_FAIL();
    for(i=0; i<n; i++){ f->a[i]=NULL; }
  }else{
    f->n=0;
    f->a=NULL;
  }
}

/**
 @if en
 @brief Release all arguments and their array, resetting the count to zero.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_a_del(f);
 @endcode
 @see libis_func_del()
 @else
 @brief 全引数と配列を解放し、引数の個数を 0 にする。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_a_del(f);
 @endcode
 @see libis_func_del()
 @endif
 */
void libis_func_a_del(func_t *f)
{
  int i;
  if(f==NULL) return;
  if(f->a==NULL) return;
  for(i=0; i<f->n; i++){ f->a[i]=libis_func_del(f->a[i]); }
  free(f->a);
  f->a=NULL;
  f->n=0;
}

/**
 @if en
 @brief Replace the argument array of f with retained references to the arguments of a distinct g.
 @param[in,out] f Expression to update.
 @param[in] g Expression node g.
 @details No return value.
 @code{.c}
 libis_func_a_clone(f, g);
 @endcode
 @see libis_func_a_del(), libis_func_asize()
 @else
 @brief f と異なる g の各引数の参照数を増やし、f の引数列を置き換える。
 @param[in,out] f 更新対象の式。
 @param[in] g 式ノード g。
 @details 戻り値なし。
 @code{.c}
 libis_func_a_clone(f, g);
 @endcode
 @see libis_func_a_del(), libis_func_asize()
 @endif
 */
void libis_func_a_clone(func_t *f, func_t *g)
{
  int n,i;
  if(f==NULL || g==NULL) return;
  if(f->a!=NULL){ libis_func_a_del(f); }
  n=libis_func_asize(g);
  if(n>0){
    f->n=n;
    f->a=n ? calloc((size_t)n,sizeof(func_t*)) : NULL;
    if(n && !f->a) LIBIS_FAIL();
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
 @brief Test whether an argument compares equal to g.
 @param[in] f Expression node f.
 @param[in] g Expression node g.
 @return 1 if a match exists, 0 otherwise.
 @code{.c}
 int result = libis_func_args_have(f, g);
 @endcode
 @see libis_func_asize(), libis_func_cmp()
 @else
 @brief g と等しい引数があるかを判定する。
 @param[in] f 式ノード f。
 @param[in] g 式ノード g。
 @return 該当する引数があれば 1、それ以外は 0。
 @code{.c}
 int result = libis_func_args_have(f, g);
 @endcode
 @see libis_func_asize(), libis_func_cmp()
 @endif
 */
int libis_func_args_have(func_t *f, func_t *g)
{
  int i;
  for(i=0; i<libis_func_asize(f); i++){
    if(libis_func_cmp(f->a[i],g)==0){ return 1; }
  }
  return 0;
}

/////private////////////////////////////////////////

/**
 @if en
 @brief Count arguments after one level of flattening op in a variadic expression.
 @param[in] f Expression node f.
 @param[in] op Operator name.
 @return Result of type int.
 @details Invalid arguments enter the expression error handler.
 @code{.c}
 int result = libis_func_args_count_op(f, op);
 @endcode
 @see libis_func_find_amax(), libis_func_asize(), libis_func_has_power(), libis_func_is(), libis_func_power()
 @else
 @brief 可変長引数の式で演算子 op を一段展開した後の引数の個数を求める。
 @param[in] f 式ノード f。
 @param[in] op 演算子名。
 @return int 型の結果。
 @details 不正な引数は数式処理のエラーハンドラに渡す。
 @code{.c}
 int result = libis_func_args_count_op(f, op);
 @endcode
 @see libis_func_find_amax(), libis_func_asize(), libis_func_has_power(), libis_func_is(), libis_func_power()
 @endif
 */
int libis_func_args_count_op(func_t *f, char *op)
{
  int k,i;
  if(libis_func_find_amax(f)<0){
    for(k=0, i=0; i<libis_func_asize(f); i++){
      if(libis_func_has_power(f)){ if(libis_func_is(f->a[i],op) && libis_func_power(f->a[i])==1){ k+=libis_func_asize(f->a[i]); } else{ k++; } }
      else                 { if(libis_func_is(f->a[i],op))      { k+=libis_func_asize(f->a[i]); } else{ k++; } }
    }
  }else{ FUNC_ERROR_ARG1("libis_func_args_count_op",f); }
  return k;
}

/////private////////////////////////////////////////

/**
 @if en
 @brief Replace argument i by the original argument at I[i] for every i.
 @param[in,out] f Expression to update.
 @param[in] I One valid source index per destination, starting at zero.
 @details No return value.
 @code{.c}
 libis_func_args_arrange(f, I);
 @endcode
 @see libis_func_asize(), libis_func_a_replace()
 @else
 @brief 各位置 i に並べ替え前の位置 I[i] の引数を格納する。
 @param[in,out] f 更新対象の式。
 @param[in] I 各出力位置に対応する 0 始まりの入力添字列。
 @details 戻り値なし。
 @code{.c}
 libis_func_args_arrange(f, I);
 @endcode
 @see libis_func_asize(), libis_func_a_replace()
 @endif
 */
void libis_func_args_arrange(func_t *f, int *I)
{
  int i,n;
  func_t **arg=NULL;
  n=libis_func_asize(f);
  arg=n ? calloc((size_t)n,sizeof(func_t*)) : NULL;
  if(n && !arg) LIBIS_FAIL();
  for(i=0; i<n; i++){ arg[i]=FR(f->a[I[i]]); }
  libis_func_a_replace(f,n,arg);
}

/**
 @if en
 @brief Remove arguments with operator op and compact the list.
 @param[in,out] f Expression to update.
 @param[in] op Operator name.
 @details No return value.
 @code{.c}
 libis_func_args_rm_op(f, op);
 @endcode
 @see libis_func_asize(), libis_func_is(), libis_func_del(), libis_func_a_rm_null()
 @else
 @brief 演算子が op の引数を削除し、空きを詰める。
 @param[in,out] f 更新対象の式。
 @param[in] op 演算子名。
 @details 戻り値なし。
 @code{.c}
 libis_func_args_rm_op(f, op);
 @endcode
 @see libis_func_asize(), libis_func_is(), libis_func_del(), libis_func_a_rm_null()
 @endif
 */
void libis_func_args_rm_op(func_t *f, char *op)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<libis_func_asize(f); i++){
    if(libis_func_is(f->a[i],op)){
      f->a[i]=libis_func_del(f->a[i]);
    }
  }
  libis_func_a_rm_null(f);
}

/**
 @if en
 @brief Delete sums of power one and leave null slots.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_args_del_add_pow1(f);
 @endcode
 @see libis_func_asize(), libis_func_is_add(), libis_func_power(), libis_func_del()
 @else
 @brief 指数1の加算式を解放し、空き位置を詰めずに残す。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_args_del_add_pow1(f);
 @endcode
 @see libis_func_asize(), libis_func_is_add(), libis_func_power(), libis_func_del()
 @endif
 */
void libis_func_args_del_add_pow1(func_t *f)
{
  int i;
  if(f==NULL) return;
  for(i=0; i<libis_func_asize(f); i++){
    if(libis_func_is_add(f->a[i]) && libis_func_power(f->a[i])==1){
      f->a[i]=libis_func_del(f->a[i]);
    }
  }
}

/**
 @if en
 @brief Count nonempty argument slots.
 @param[in] f Expression node f.
 @return Result of type int.
 @code{.c}
 int result = libis_func_args_count_non_null(f);
 @endcode
 @see libis_func_asize()
 @else
 @brief NULL 以外の引数を数える。
 @param[in] f 式ノード f。
 @return int 型の結果。
 @code{.c}
 int result = libis_func_args_count_non_null(f);
 @endcode
 @see libis_func_asize()
 @endif
 */
int libis_func_args_count_non_null(func_t *f)
{
  int i,count=0;
  if(f==NULL) return 0;
  for(i=0; i<libis_func_asize(f); i++){
    if((f->a[i])!=NULL) count++;
  }
  return count;
}

///private//////////////////////////////////////////////////

/**
 @if en
 @brief Exchange the arguments at i and j.
 @param[in,out] f Expression to update.
 @param[in] i Zero-based index.
 @param[in] j Second zero-based index.
 @details No return value.
 @code{.c}
 libis_func_args_swap(f, i, j);
 @endcode
 @see func_args.c
 @else
 @brief 位置 i と j の引数を交換する。
 @param[in,out] f 更新対象の式。
 @param[in] i 0 始まりの添字。
 @param[in] j 第2添字（0 始まり）。
 @details 戻り値なし。
 @code{.c}
 libis_func_args_swap(f, i, j);
 @endcode
 @see func_args.c
 @endif
 */
void libis_func_args_swap(func_t *f, int i, int j)
{
  func_t *foo;
  foo=f->a[i];
  f->a[i]=f->a[j];
  f->a[j]=foo;
}

///private//////////////////////////////////////////////////


/**
 @if en
 @brief Sort the inclusive range from left to right in ascending order.
 @param[in,out] f Expression to update.
 @param[in,out] I If non-null, permute the indices along with the arguments.
 @param[in] left Left limit.
 @param[in] right Right limit.
 @details No return value.
 @code{.c}
 libis_func_args_quick_sort(f, I, left, right);
 @endcode
 @see libis_func_args_swap(), libis_ivec_swap_at(), libis_func_lt()
 @else
 @brief left から right までの両端を含む引数列を昇順に整列する。
 @param[in,out] f 更新対象の式。
 @param[in,out] I NULL 以外なら引数の交換と同じ順に添字を交換する。
 @param[in] left 左端。
 @param[in] right 右端。
 @details 戻り値なし。
 @code{.c}
 libis_func_args_quick_sort(f, I, left, right);
 @endcode
 @see libis_func_args_swap(), libis_ivec_swap_at(), libis_func_lt()
 @endif
 */
void libis_func_args_quick_sort(func_t *f, int *I, int left, int right)
{
  int i,last;
  if(f==NULL) return;
  if(left>=right) return;
  libis_func_args_swap(f,left,left+(right-left)/2);
  if(I!=NULL) libis_ivec_swap_at(I,left,left+(right-left)/2);
  last=left;
  for(i=left+1; i<=right; i++){
    if(libis_func_lt(f->a[i],f->a[left])){
      ++last;
      libis_func_args_swap(f,last,i);
      if(I!=NULL) libis_ivec_swap_at(I,last,i);
    }
  }
  libis_func_args_swap(f,left,last);
  if(I!=NULL) libis_ivec_swap_at(I,left,last);
  libis_func_args_quick_sort(f,I,left,last-1);
  libis_func_args_quick_sort(f,I,last+1,right);
}

/**
 @if en
 @brief Sort the arguments of f in ascending order.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_args_sort(f);
 @endcode
 @see libis_func_args_quick_sort(), libis_func_asize()
 @else
 @brief f の引数列を昇順に整列する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_args_sort(f);
 @endcode
 @see libis_func_args_quick_sort(), libis_func_asize()
 @endif
 */
void libis_func_args_sort(func_t *f)
{
  if(f==NULL) return;
  libis_func_args_quick_sort(f,NULL,0,(libis_func_asize(f))-1);
}

/**
 @if en
 @brief Sort arguments in ascending order and record their original indices in I.
 @param[in,out] f Expression to update.
 @param[out] I Original indices. The argument list of f is sorted in place.
 @details No return value.
 @code{.c}
 libis_func_args_sort_with_index(f, I);
 @endcode
 @see libis_ivec_set_grid(), libis_func_asize(), libis_func_args_quick_sort()
 @else
 @brief 引数列を昇順に整列し、各要素の元の添字を I に格納する。
 @param[in,out] f 更新対象の式。
 @param[out] I 元の位置を返す。f の引数列も整列する。
 @details 戻り値なし。
 @code{.c}
 libis_func_args_sort_with_index(f, I);
 @endcode
 @see libis_ivec_set_grid(), libis_func_asize(), libis_func_args_quick_sort()
 @endif
 */
void libis_func_args_sort_with_index(func_t *f, int *I)
{
  if(f==NULL) return;
  libis_ivec_set_grid(libis_func_asize(f),I);
  libis_func_args_quick_sort(f,I,0,(libis_func_asize(f))-1);
}

/////////////////////////////////////////////////////////////

/**
 @if en
 @brief Reverse the argument order in place.
 @param[in,out] f Expression to update.
 @details No return value.
 @code{.c}
 libis_func_args_reverse(f);
 @endcode
 @see libis_func_asize()
 @else
 @brief 引数列の順序をその場で反転する。
 @param[in,out] f 更新対象の式。
 @details 戻り値なし。
 @code{.c}
 libis_func_args_reverse(f);
 @endcode
 @see libis_func_asize()
 @endif
 */
void libis_func_args_reverse(func_t *f)
{
  int i,n;
  func_t *g;
  if(f==NULL) return;
  n=libis_func_asize(f);
  for(i=0; i<n/2; i++){
    g=f->a[i];
    f->a[i]=f->a[n-i-1];
    f->a[n-i-1]=g;
  }
}


//EOF
